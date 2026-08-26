#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <optional>

#include <vector>
#include <ruckig/brake.hpp>
#include <ruckig/calculator_target.hpp>
#include <ruckig/error.hpp>
#include <ruckig/input_parameter.hpp>
#include <ruckig/output_parameter.hpp>
#include <ruckig/result.hpp>


namespace ruckig {

//! Kinematic state of the signal to follow (position, velocity, acceleration per DoF)
template<size_t DOFs = 0, template<class, size_t> class CustomVector = StandardVector>
class TargetState {
    template<class T> using Vector = CustomVector<T, DOFs>;

    void resize(size_t dofs) {
        position.resize(dofs);
        velocity.resize(dofs);
        acceleration.resize(dofs);
    }

public:
    size_t degrees_of_freedom;

    Vector<double> position, velocity, acceleration;

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    TargetState(): degrees_of_freedom(DOFs) {
        std::fill(position.begin(), position.end(), 0.0);
        std::fill(velocity.begin(), velocity.end(), 0.0);
        std::fill(acceleration.begin(), acceleration.end(), 0.0);
    }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    TargetState(size_t dofs): degrees_of_freedom(dofs) {
        resize(dofs);
        std::fill(position.begin(), position.end(), 0.0);
        std::fill(velocity.begin(), velocity.end(), 0.0);
        std::fill(acceleration.begin(), acceleration.end(), 0.0);
    }
};


//! Online trajectory generator for following a moving target signal
//!
//! While Ruckig generates a trajectory to a fixed target state, Trackig
//! follows a *moving* target signal as closely as the kinematic limits
//! allow. Each control cycle it (1) optionally low-passes the target signal,
//! (2) optionally extrapolates it ahead (look-ahead), (3) clamps the target
//! into the reachable set -- kinematic limits and workspace bounds alike,
//! using the solver's own stop-distance criterion -- (4) re-solves the
//! time-optimal state-to-state problem from the current state toward that
//! target and steps one delta_time along it. If a cycle fails numerically,
//! the last successfully calculated trajectory is ridden; never extrapolated
//! past its end.
//!
//! Position limits compose: targets are projected such that their stop
//! distance fits into the remaining workspace, and the underlying solver's
//! limit enforcement applies to every generated plan.
//!
//! Notes:
//! - With multiple DoFs, the default Time synchronization stretches every
//!   DoF to the slowest one's duration, so all DoFs lag as much as the
//!   worst. For independent per-DoF following, set
//!   `input.synchronization = Synchronization::None`.
//! - Not thread-safe: use one instance per control loop; update is not
//!   reentrant.
template<size_t DOFs = 0, template<class, size_t> class CustomVector = StandardVector, bool throw_error = false>
class Trackig {
    template<class T> using Vector = CustomVector<T, DOFs>;

    InputParameter<DOFs, CustomVector> scratch_input;
    Trajectory<DOFs, CustomVector> fallback_trajectory;
    bool have_fallback {false};
    double time_along_trajectory {0.0};

    TargetState<DOFs, CustomVector> filtered_target;
    bool filter_initialized {false};
    TargetState<DOFs, CustomVector> predicted_target;

    Result last_result_ {Result::Working};
    size_t cycles_since_new_calculation_ {0};

    //! Copy the user input into the internal scratch input. Note: the
    //! InputParameter's own target_position/target_velocity/target_acceleration
    //! fields are deliberately ignored -- the tracked signal comes from the
    //! TargetState argument alone.
    void copy_input(const InputParameter<DOFs, CustomVector>& input) {
        scratch_input.degrees_of_freedom = input.degrees_of_freedom;
        scratch_input.control_interface = input.control_interface;
        scratch_input.synchronization = input.synchronization;
        scratch_input.duration_discretization = input.duration_discretization;
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            scratch_input.current_position[dof] = input.current_position[dof];
            scratch_input.current_velocity[dof] = input.current_velocity[dof];
            scratch_input.current_acceleration[dof] = input.current_acceleration[dof];
            scratch_input.max_velocity[dof] = input.max_velocity[dof];
            scratch_input.max_acceleration[dof] = input.max_acceleration[dof];
            scratch_input.max_jerk[dof] = input.max_jerk[dof];
            scratch_input.min_position[dof] = input.min_position[dof];
            scratch_input.max_position[dof] = input.max_position[dof];
            scratch_input.enabled[dof] = input.enabled[dof];
        }
        scratch_input.min_velocity = input.min_velocity;
        scratch_input.min_acceleration = input.min_acceleration;
        scratch_input.minimum_duration = input.minimum_duration;
        scratch_input.interrupt_calculation_duration = input.interrupt_calculation_duration;
        scratch_input.per_dof_control_interface = input.per_dof_control_interface;
        scratch_input.per_dof_synchronization = input.per_dof_synchronization;
        // Intermediate waypoints are not supported by the tracking interface,
        // so the scratch input always stays single-section.
        scratch_input.intermediate_positions.clear();
    }

    //! Optionally low-pass filter the raw target signal. Returns whether the
    //! filtered state (true) or the raw target (false) should be used.
    bool filter_target(const TargetState<DOFs, CustomVector>& target) {
        if (!target_filter_time_constant) {
            filter_initialized = false;
            return false;
        }

        const double alpha = delta_time / (target_filter_time_constant.value() + delta_time);
        if (!filter_initialized) {
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                filtered_target.position[dof] = target.position[dof];
                filtered_target.velocity[dof] = target.velocity[dof];
                filtered_target.acceleration[dof] = target.acceleration[dof];
            }
            filter_initialized = true;
            return true;
        }

        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            filtered_target.position[dof] += alpha * (target.position[dof] - filtered_target.position[dof]);
            filtered_target.velocity[dof] += alpha * (target.velocity[dof] - filtered_target.velocity[dof]);
            filtered_target.acceleration[dof] += alpha * (target.acceleration[dof] - filtered_target.acceleration[dof]);
        }
        return true;
    }

    //! Exact stop travel (forward, backward) of state (v, a) under this DoF's limits
    std::pair<double, double> stop_travel(size_t dof, double v, double a) const {
        const double j_max = scratch_input.max_jerk[dof];
        const double a_max = scratch_input.max_acceleration[dof];
        const double a_min = scratch_input.min_acceleration ? scratch_input.min_acceleration.value()[dof] : -a_max;
        if (!std::isinf(j_max)) {
            return {stop_distance_third_order(v, a, a_min, j_max), stop_distance_third_order(-v, -a, a_max, j_max)};
        }
        return {stop_distance_second_order(v, a_min), stop_distance_second_order(-v, a_max)};
    }

    //! Project the current state's velocity into the stop-safe region of the
    //! workspace bounds. Riding cap-exact targets along a wall accumulates
    //! dt-discretization dust: the sampled state's stopping distance can
    //! exceed the remaining budget by a hair, which the solver's closed-form
    //! certificate -- rightly -- refuses. Shrinking the offending velocity
    //! component resolves that dust without touching ordinary motion. States
    //! outside the bounds are left alone: they may come back in, never
    //! deeper out.
    void sanitize_current_state() {
        constexpr int MAX_HALVINGS {4};

        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            const double p0 = scratch_input.current_position[dof];
            const double p_max = scratch_input.max_position[dof];
            const double p_min = scratch_input.min_position[dof];
            if (!std::isfinite(p_max) && !std::isfinite(p_min)) {
                continue;
            }
            if (p0 < p_min || p0 > p_max) {
                continue;
            }

            double v = scratch_input.current_velocity[dof];
            const double a = scratch_input.current_acceleration[dof];

            auto fits = [&](double vv) {
                const auto [up, down] = stop_travel(dof, vv, a);
                return up <= p_max - p0 && down <= p0 - p_min;
            };

            if (!fits(v)) {
                // Halving converges for dust-scale excesses; at the wall
                // itself the budget is numerically zero and nothing but a
                // full park satisfies it -- prefer parking over feeding the
                // certificate a guaranteed refusal.
                double candidate = v;
                for (int i = 0; i < MAX_HALVINGS; ++i) {
                    candidate *= 0.5;
                    if (fits(candidate)) {
                        break;
                    }
                }
                v = fits(candidate) ? candidate : 0.0;
            }
            scratch_input.current_velocity[dof] = v;
        }
    }

    //! Clamp the target state per DoF into the reachable set of the kinematic
    //! limits (and position limits, if set), so that the state-to-state
    //! calculation cannot be asked for an impossible target. Near workspace
    //! bounds the projection uses the solver's own stop-distance criterion,
    //! so a clamped target always satisfies the solver's certificate.
    void clamp_target_into_scratch(const TargetState<DOFs, CustomVector>& target) {
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            const double raw_p = target.position[dof];
            const double raw_v = target.velocity[dof];
            const double raw_a = target.acceleration[dof];

            const double v_max = scratch_input.max_velocity[dof];
            const double v_min = scratch_input.min_velocity ? scratch_input.min_velocity.value()[dof] : -v_max;
            const double a_max = scratch_input.max_acceleration[dof];
            const double a_min = scratch_input.min_acceleration ? scratch_input.min_acceleration.value()[dof] : -a_max;
            const double j_max = scratch_input.max_jerk[dof];

            double af = std::clamp(raw_a, a_min, a_max);
            if (!std::isfinite(af)) {
                af = 0.0;
            }

            double vf = std::clamp(raw_v, v_min, v_max);
            if (j_max > 0.0 && std::isfinite(j_max)) {
                // Avoid targets from which the velocity limit would inevitably
                // be exceeded while the acceleration returns to zero. For
                // large |af| the formulas below themselves demand an
                // out-of-box vf (|af| beyond sqrt(2 * j_max * (v_max - v_min)));
                // shrink af to the largest value whose floor stays inside
                // the velocity box, mirroring how the wall branch shrinks
                // af before vf.
                const double a_reach = std::sqrt(std::max(0.0, 2.0 * j_max * (v_max - v_min)));
                if (std::abs(af) > a_reach) {
                    af = std::copysign(a_reach, af);
                }
                if (af < 0.0) {
                    vf = std::min(vf, v_max - af * af / (2.0 * j_max));
                }
                if (af > 0.0) {
                    vf = std::max(vf, v_min + af * af / (2.0 * j_max));
                }
            }

            double pf = raw_p;
            const double p_max = scratch_input.max_position[dof];
            const double p_min = scratch_input.min_position[dof];

            const ControlInterface interface = scratch_input.per_dof_control_interface
                ? scratch_input.per_dof_control_interface.value()[dof]
                : scratch_input.control_interface;

            if ((std::isfinite(p_max) || std::isfinite(p_min)) && interface == ControlInterface::Position) {
                pf = std::clamp(pf, p_min, p_max);

                // Reachability: an end state AT a wall with velocity
                // pointing back into the workspace cannot be approached
                // from inside the bounds (arriving at p_max with v < 0
                // requires passing above p_max). Zero the inbound
                // component so a compliant end state exists at all.
                if (pf >= p_max && vf < 0.0) {
                    vf = 0.0;
                }
                if (pf <= p_min && vf > 0.0) {
                    vf = 0.0;
                }

                // Directional wall caps: bound the velocity by the stop
                // budget of the wall the motion is heading toward. A
                // two-sided minimum here would also cap motion *away* from a
                // wall, forcing a full stop-and-restart on every wall touch.
                const double cap_up = !std::isinf(j_max)
                    ? velocity_cap_third_order(p_max - pf, a_min, j_max)
                    : (!std::isinf(a_max) ? velocity_cap_second_order(p_max - pf, a_min) : std::numeric_limits<double>::infinity());
                const double cap_down = !std::isinf(j_max)
                    ? velocity_cap_third_order(pf - p_min, a_max, j_max)
                    : (!std::isinf(a_max) ? velocity_cap_second_order(pf - p_min, a_max) : std::numeric_limits<double>::infinity());
                if (vf > 0.0) {
                    vf = std::min(vf, cap_up);
                }
                if (vf < 0.0) {
                    vf = std::max(vf, -cap_down);
                }

                // Projection onto the solver's certificate accept set: the
                // end state of the planned trajectory must be able to come to
                // rest inside the bounds. The velocity caps above are the
                // a = 0 section of that set; with nonzero target acceleration
                // the stop travel is longer, so shrink af and then vf
                // (bisection on the exact certificate quantity) until it
                // fits. Away from walls the checks pass untouched.
                const double d_up = p_max - pf;
                const double d_down = pf - p_min;
                const auto stop_up = [&](double v) {
                    return !std::isinf(j_max) ? stop_distance_third_order(v, af, a_min, j_max) : stop_distance_second_order(v, a_min);
                };
                const auto stop_down = [&](double v) {
                    return !std::isinf(j_max) ? stop_distance_third_order(-v, -af, a_max, j_max) : stop_distance_second_order(-v, a_max);
                };

                // Shrink a wall-facing acceleration first: it sets a floor
                // under the stop travel that no velocity choice can remove.
                if (af > 0.0 && stop_up(0.0) > d_up) {
                    double lo = 0.0, hi = af;
                    for (int iter = 0; iter < 40; ++iter) {
                        const double mid = 0.5 * (lo + hi);
                        if (stop_distance_third_order(0.0, mid, a_min, j_max) <= d_up) { hi = mid; } else { lo = mid; }
                    }
                    af = hi;
                } else if (af < 0.0 && stop_down(0.0) > d_down) {
                    double hi = 0.0, lo = af;
                    for (int iter = 0; iter < 40; ++iter) {
                        const double mid = 0.5 * (lo + hi);
                        if (stop_distance_third_order(0.0, -mid, a_max, j_max) <= d_down) { lo = mid; } else { hi = mid; }
                    }
                    af = lo;
                }

                if (stop_up(vf) > d_up) {
                    double lo = std::min(vf, 0.0), hi = vf;
                    for (int iter = 0; iter < 40; ++iter) {
                        const double mid = 0.5 * (lo + hi);
                        if (stop_up(mid) <= d_up) { lo = mid; } else { hi = mid; }
                    }
                    vf = lo;
                }
                if (stop_down(vf) > d_down) {
                    double hi = std::max(vf, 0.0), lo = vf;
                    for (int iter = 0; iter < 40; ++iter) {
                        const double mid = 0.5 * (lo + hi);
                        if (stop_down(mid) <= d_down) { hi = mid; } else { lo = mid; }
                    }
                    vf = hi;
                }

                // Park fallback (mirrors sanitize_current_state): the
                // bisections above converge for every positive budget,
                // but when a wall leaves a numerically zero one they
                // degenerate and return the infeasible input value.
                // Nothing but a full park satisfies the certificate
                // there -- prefer parking over feeding the solver a
                // guaranteed refusal.
                if (stop_up(vf) > d_up || stop_down(vf) > d_down) {
                    vf = 0.0;
                    af = 0.0;
                }

                // Velocity-inevitability coupling (the certificate the
                // solver validates up front): an end acceleration pointing
                // out of the velocity box demands headroom in vf itself,
                // since the jerk bound limits how fast that acceleration
                // can be undone (af < 0 needs vf + af^2/(2j) <= v_max;
                // af > 0 needs vf - af^2/(2j) >= v_min). The kinematic
                // clamp pairs vf/af accordingly, but the wall projection
                // above moves vf afterwards -- zeroing an inbound velocity
                // at a wall, capping it by the stop budget -- which can
                // break the pairing. Shrink af until it holds again;
                // smaller |af| only shortens the stop travel, so the
                // position checks above keep passing.
                if (j_max > 0.0 && std::isfinite(j_max)) {
                    const double j2 = 2.0 * j_max;
                    if (af < 0.0 && vf + af * af / j2 > v_max) {
                        af = -std::sqrt(std::max(0.0, j2 * std::max(0.0, v_max - vf)));
                    }
                    if (af > 0.0 && vf - af * af / j2 < v_min) {
                        af = std::sqrt(std::max(0.0, j2 * std::max(0.0, vf - v_min)));
                    }
                }
            }

            scratch_input.target_position[dof] = pf;
            scratch_input.target_velocity[dof] = vf;
            scratch_input.target_acceleration[dof] = af;
        }
    }

    //! Is the delivered kinematic state indistinguishable from the clamped
    //! target? Tolerances match the solver's dust conventions.
    bool at_clamped_target(const OutputParameter<DOFs, CustomVector>& output) const {
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!scratch_input.enabled[dof]) {
                continue;
            }
            const double tol_p = 1e-8 * std::max(std::abs(scratch_input.target_position[dof]), 1.0);
            const double tol_v = 1e-9 * std::max(1.0, std::abs(scratch_input.max_velocity[dof]));
            const double tol_a = 1e-9 * std::max(1.0, std::abs(scratch_input.max_acceleration[dof]));
            if (std::abs(output.new_position[dof] - scratch_input.target_position[dof]) > tol_p
                || std::abs(output.new_velocity[dof] - scratch_input.target_velocity[dof]) > tol_v
                || std::abs(output.new_acceleration[dof] - scratch_input.target_acceleration[dof]) > tol_a) {
                return false;
            }
        }
        return true;
    }

public:
    size_t degrees_of_freedom;

    //! Time step between updates (cycle time) in [s]
    double delta_time;

    //! Time constant of an optional first-order low-pass filter on the target
    //! signal, in [s]. Unset by default; useful for noisy target signals.
    //! Must be positive. Filtering position, velocity, and acceleration with
    //! the same filter keeps the triple kinematically consistent provided the
    //! caller's signal was consistent.
    std::optional<double> target_filter_time_constant;

    //! Look-ahead horizon in control cycles (off by default). Extrapolates
    //! the (filtered) target ahead by T = look_ahead_cycles * delta_time with
    //! constant acceleration before clamping, compensating the reactive lag.
    //! Pair it with the filter: T ~= target_filter_time_constant gives roughly
    //! zero net phase lag at low frequency. Bounded to [0, 100].
    size_t look_ahead_cycles {0};

    //! Underlying state-to-state calculator (exposed for its scaling parameters)
    TargetCalculator<DOFs, CustomVector> calculator;

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit Trackig(double delta_time):
        degrees_of_freedom(DOFs),
        scratch_input(),
        fallback_trajectory(Trajectory<DOFs, CustomVector>()),
        filtered_target(),
        predicted_target(),
        delta_time(delta_time)
    { }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    Trackig(size_t dofs, double delta_time):
        degrees_of_freedom(dofs),
        scratch_input(InputParameter<0, CustomVector>(dofs)),
        fallback_trajectory(Trajectory<0, CustomVector>(dofs)),
        filtered_target(TargetState<0, CustomVector>(dofs)),
        predicted_target(TargetState<0, CustomVector>(dofs)),
        calculator(TargetCalculator<DOFs, CustomVector>(dofs)),
        delta_time(delta_time)
    { }

    //! Reset the tracking state (fallback trajectory, target filter)
    void reset() {
        have_fallback = false;
        time_along_trajectory = 0.0;
        filter_initialized = false;
        cycles_since_new_calculation_ = 0;
    }

    //! The input (with clamped target and effective limits) of the most
    //! recent calculation. On a failing cycle this allows replaying the
    //! refused problem verbatim.
    const InputParameter<DOFs, CustomVector>& last_solved_input() const {
        return scratch_input;
    }

    //! Result of the most recent underlying calculation, whether or not the
    //! cycle reported it. Stays clean while parked-at-target cycles hide
    //! repeated solver refusals behind Finished.
    Result last_calculation_result() const {
        return last_result_;
    }

    //! Number of consecutive cycles served without a fresh calculation
    size_t cycles_since_new_calculation() const {
        return cycles_since_new_calculation_;
    }

    //! Follow the target signal for one control cycle
    //!
    //! Recalculates the trajectory from the input's current state toward the
    //! (clamped) target and steps delta_time along it into output. As with
    //! Ruckig::update, pass the new state back with output.pass_to_input in
    //! each cycle.
    //!
    //! Returns Working while the output still moves toward the current
    //! target, and Finished when the target state has been reached (until
    //! the target moves again). A numerically failing cycle rides the last
    //! good trajectory (Working) or reports the underlying error once that
    //! ride runs out mid-motion.
    Result update(const TargetState<DOFs, CustomVector>& target, const InputParameter<DOFs, CustomVector>& input, OutputParameter<DOFs, CustomVector>& output) {
        const auto start = std::chrono::steady_clock::now();

        if constexpr (DOFs == 0) {
            if (degrees_of_freedom != input.degrees_of_freedom || degrees_of_freedom != output.degrees_of_freedom
                || degrees_of_freedom != target.degrees_of_freedom) {
                if constexpr (throw_error) {
                    throw RuckigError("mismatch in degrees of freedom (vector size).");
                }
                return Result::Error;
            }
        }

        if (!input.intermediate_positions.empty()) {
            if constexpr (throw_error) {
                throw RuckigError("intermediate positions are not supported by the tracking interface.");
            }
            return Result::ErrorInvalidInput;
        }

        if (target_filter_time_constant && target_filter_time_constant.value() <= 0.0) {
            if constexpr (throw_error) {
                throw RuckigError("the target filter time constant must be positive.");
            }
            return Result::ErrorInvalidInput;
        }
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!input.enabled[dof]) {
                continue;
            }
            if (!std::isfinite(target.position[dof]) || !std::isfinite(target.velocity[dof]) || !std::isfinite(target.acceleration[dof])) {
                if constexpr (throw_error) {
                    throw RuckigError("tracked target state of DoF " + std::to_string(dof) + " should consist of valid numbers.");
                }
                return Result::ErrorInvalidInput;
            }
        }

        copy_input(input);
        sanitize_current_state();
        const bool use_filtered = filter_target(target);

        // Look-ahead: extrapolate the filtered (or raw) signal ahead by T
        // with constant acceleration, on a private copy so the prediction
        // never feeds back into the filter state.
        const double horizon = std::min(static_cast<double>(look_ahead_cycles), 100.0) * delta_time;
        if (horizon > 0.0) {
            const TargetState<DOFs, CustomVector>& src = use_filtered ? filtered_target : target;
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                predicted_target.position[dof] = src.position[dof] + src.velocity[dof] * horizon + 0.5 * src.acceleration[dof] * horizon * horizon;
                predicted_target.velocity[dof] = src.velocity[dof] + src.acceleration[dof] * horizon;
                predicted_target.acceleration[dof] = src.acceleration[dof];
            }
            clamp_target_into_scratch(predicted_target);
        } else {
            clamp_target_into_scratch(use_filtered ? filtered_target : target);
        }

        // Fixed-point short-circuit: when every enabled DoF sits at a
        // wall/at-rest clamped target, re-solving is churn -- emit the
        // clamped target exactly (snapping away accumulated dust) instead.
        // output.trajectory is not refreshed on such cycles.
        {
            bool all_parked = true;
            for (size_t dof = 0; dof < degrees_of_freedom && all_parked; ++dof) {
                if (!scratch_input.enabled[dof]) {
                    continue;
                }
                const double tol_v = 1e-7 * std::max(1.0, scratch_input.max_velocity[dof]);
                const double tol_a = 1e-7 * std::max(1.0, scratch_input.max_acceleration[dof]);
                all_parked &= std::abs(input.current_velocity[dof]) <= tol_v
                    && std::abs(input.current_acceleration[dof]) <= tol_a
                    && std::abs(scratch_input.target_velocity[dof]) <= tol_v
                    && std::abs(scratch_input.target_acceleration[dof]) <= tol_a
                    && std::abs(input.current_position[dof] - scratch_input.target_position[dof]) <= 1e-7 * std::max(std::abs(scratch_input.target_position[dof]), 1.0);
            }
            if (all_parked) {
                for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                    output.new_position[dof] = scratch_input.target_position[dof];
                    output.new_velocity[dof] = scratch_input.target_velocity[dof];
                    output.new_acceleration[dof] = scratch_input.target_acceleration[dof];
                    output.new_jerk[dof] = 0.0;
                }
                output.new_calculation = false;
                output.calculation_duration = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - start).count() / 1000.0;
                return Result::Finished;
            }
        }


        bool was_interrupted {false};
        const Result result = calculator.template calculate<throw_error>(scratch_input, output.trajectory, delta_time, was_interrupted);

        output.new_calculation = false;
        bool fallback_exhausted {false};
        if (result == Result::Working) {
            fallback_trajectory = output.trajectory;
            have_fallback = true;
            // Never integrate past a plan's end: micro-trajectories shorter
            // than one cycle would otherwise be sampled with constant-
            // acceleration extrapolation -- straight through a workspace wall.
            time_along_trajectory = std::min(delta_time, fallback_trajectory.get_duration());
            output.new_calculation = true;
            cycles_since_new_calculation_ = 0;
        } else {
            if (!have_fallback) {
                output.calculation_duration = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - start).count() / 1000.0;
                return result;
            }

            // Keep following the last successfully calculated trajectory.
            // Never step past its end: hold the final state instead of
            // extrapolating.
            output.trajectory = fallback_trajectory;
            time_along_trajectory = std::min(time_along_trajectory + delta_time, fallback_trajectory.get_duration());
            fallback_exhausted = time_along_trajectory >= fallback_trajectory.get_duration();
        }

        output.time = time_along_trajectory;
        output.trajectory.at_time(output.time, output.new_position, output.new_velocity, output.new_acceleration, output.new_jerk, output.new_section);

        output.calculation_duration = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - start).count() / 1000.0;

        // Report from the delivered state, not from the bookkeeping: the
        // endpoint of any stored plan is a clamped target, so parking there
        // classifies as Finished even when later re-solves keep refusing --
        // while running out of ride mid-motion (endpoint of an *old* target)
        // surfaces the underlying error.
        if (at_clamped_target(output)) {
            return Result::Finished;
        }

        if (result != Result::Working) {
            if (!fallback_exhausted) {
                return Result::Working;
            }
            if (was_interrupted) {
                // An interrupted calculation is a budget event, not a
                // refusal: hold the delivered state rather than escalating.
                return Result::Working;
            }
            return result;
        }

        return Result::Working;
    }

    //! Offline variant: follow a fully known target signal sampled at
    //! delta_time and return the delivered kinematic state of every cycle.
    //! Resets the tracking state first. With throw_error = false, a failing
    //! cycle stops the batch; the returned vector then holds only the states
    //! computed so far (check its size against target_states.size()).
    std::vector<OutputParameter<DOFs, CustomVector>> calculate_trajectory(const std::vector<TargetState<DOFs, CustomVector>>& target_states, const InputParameter<DOFs, CustomVector>& input) {
        reset();
        std::vector<OutputParameter<DOFs, CustomVector>> output_states;
        output_states.reserve(target_states.size());

        // The batch simulates the closed loop internally: each cycle's
        // delivered state becomes the next cycle's current state, exactly
        // like an online caller chaining pass_to_input.
        InputParameter<DOFs, CustomVector> sim_input = input;
        auto output = make_output();
        for (const auto& target_state : target_states) {
            const Result res = update(target_state, sim_input, output);
            if (res != Result::Working && res != Result::Finished) {
                if constexpr (throw_error) {
                    throw RuckigError("tracking calculation failed with result " + std::to_string(static_cast<int>(res)) + " after " + std::to_string(output_states.size()) + " of " + std::to_string(target_states.size()) + " cycles.");
                }
                break;
            }
            output_states.push_back(output);
            output.pass_to_input(sim_input);
        }
        return output_states;
    }

private:
    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    OutputParameter<DOFs, CustomVector> make_output() {
        return OutputParameter<DOFs, CustomVector>();
    }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    OutputParameter<DOFs, CustomVector> make_output() {
        return OutputParameter<DOFs, CustomVector>(degrees_of_freedom);
    }

};

template<size_t DOFs, template<class, size_t> class CustomVector = StandardVector>
using TrackigThrow = Trackig<DOFs, CustomVector, true>;

} // namespace ruckig
