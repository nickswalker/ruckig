#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <iostream>
#include <limits>
#include <math.h>
#include <numeric>
#include <optional>
#include <tuple>

#include <ruckig/calculator.hpp>
#include <ruckig/error.hpp>
#include <ruckig/input_parameter.hpp>
#include <ruckig/output_parameter.hpp>
#include <ruckig/trajectory.hpp>


namespace ruckig {

//! Main interface for the Ruckig algorithm
template<size_t DOFs = 0, template<class, size_t> class CustomVector = StandardVector, bool throw_error = false>
class Ruckig {
    //! Current input, only for comparison for recalculation
    InputParameter<DOFs, CustomVector> current_input;

    //! Flag that indicates if the current_input was properly initialized
    bool current_input_initialized {false};

    //! Whether every enabled DoF of `trajectory` ends on the state `input` asked
    //! for, to the same tolerances `Profile::check` applies while solving.
    //!
    //! A solve validates its own candidates as it builds them, so this is only
    //! needed where a trajectory arrives from somewhere else -- currently the
    //! normalized retry below, whose solution was judged in other coordinates.
    bool reaches_target(const InputParameter<DOFs, CustomVector>& input, const Trajectory<DOFs, CustomVector>& trajectory) const {
        const auto profiles = trajectory.get_profiles();
        if (profiles.empty()) {
            return false;
        }

        // The last section ends on the target; earlier ones are waypoints.
        const auto& last_section = profiles.back();
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!input.enabled[dof]) {
                continue;
            }

            const Profile& profile = last_section[dof];
            if (input.control_interface == ControlInterface::Position
                && std::abs(profile.p.back() - input.target_position[dof])
                   > Profile::reached_position_eps(input.target_position[dof], input.current_position[dof])) {
                return false;
            }
            if (std::abs(profile.v.back() - input.target_velocity[dof])
                > Profile::reached_velocity_eps(input.target_velocity[dof], input.max_velocity[dof])) {
                return false;
            }
            if (std::abs(profile.a.back() - input.target_acceleration[dof])
                > Profile::reached_acceleration_eps(input.target_acceleration[dof], input.max_acceleration[dof])) {
                return false;
            }
        }
        return true;
    }

public:
    //! Calculator for new trajectories
    Calculator<DOFs, CustomVector> calculator;

    //! Max number of intermediate waypoints
    const size_t max_number_of_waypoints;

    //! Degrees of freedom
    const size_t degrees_of_freedom;

    //! Time step between updates (cycle time) in [s]
    double delta_time {0.0};

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit Ruckig():
        max_number_of_waypoints(0),
        degrees_of_freedom(DOFs),
        delta_time(-1.0)
    {
    }

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit Ruckig(double delta_time):
        max_number_of_waypoints(0),
        degrees_of_freedom(DOFs),
        delta_time(delta_time)
    {
    }

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit Ruckig(double delta_time, size_t max_number_of_waypoints):
        current_input(InputParameter<DOFs, CustomVector>(max_number_of_waypoints)),
        calculator(Calculator<DOFs, CustomVector>(max_number_of_waypoints)),
        max_number_of_waypoints(max_number_of_waypoints),
        degrees_of_freedom(DOFs),
        delta_time(delta_time)
    {
    }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit Ruckig(size_t dofs):
        current_input(InputParameter<DOFs, CustomVector>(dofs)),
        calculator(Calculator<DOFs, CustomVector>(dofs)),
        max_number_of_waypoints(0),
        degrees_of_freedom(dofs),
        delta_time(-1.0)
    {
    }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit Ruckig(size_t dofs, double delta_time):
        current_input(InputParameter<DOFs, CustomVector>(dofs)),
        calculator(Calculator<DOFs, CustomVector>(dofs)),
        max_number_of_waypoints(0),
        degrees_of_freedom(dofs),
        delta_time(delta_time)
    {
    }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit Ruckig(size_t dofs, double delta_time, size_t max_number_of_waypoints):
        current_input(InputParameter<DOFs, CustomVector>(dofs, max_number_of_waypoints)),
        calculator(Calculator<DOFs, CustomVector>(dofs, max_number_of_waypoints)),
        max_number_of_waypoints(max_number_of_waypoints),
        degrees_of_freedom(dofs),
        delta_time(delta_time)
    {
    }

    //! Reset the instance (e.g. to force a new calculation in the next update)
    void reset() {
        current_input_initialized = false;
    }

    //! Filter intermediate positions based on a threshold distance for each DoF
    template<class T> using Vector = CustomVector<T, DOFs>;
    std::vector<Vector<double>> filter_intermediate_positions(const InputParameter<DOFs, CustomVector>& input, const Vector<double>& threshold_distance) const {
        if (input.intermediate_positions.empty()) {
            return input.intermediate_positions;
        }

        const size_t n_waypoints = input.intermediate_positions.size();
        std::vector<bool> is_active;
        is_active.resize(n_waypoints);
        for (size_t i = 0; i < n_waypoints; ++i) {
            is_active[i] = true;
        }

        size_t start = 0;
        size_t end = start + 2;
        for (; end < n_waypoints + 2; ++end) {
            const auto pos_start = (start == 0) ? input.current_position : input.intermediate_positions[start - 1];
            const auto pos_end = (end == n_waypoints + 1) ? input.target_position : input.intermediate_positions[end - 1];

            // Check for all intermediate positions
            bool are_all_below {true};
            for (size_t current = start + 1; current < end; ++current) {
                const auto pos_current = input.intermediate_positions[current - 1];

                // Is there a point t on the line that holds the threshold?
                double t_start_max = 0.0;
                double t_end_min = 1.0;
                for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                    const double delta_start_end = pos_end[dof] - pos_start[dof];
                    const double offset = pos_current[dof] - pos_start[dof];

                    if (delta_start_end == 0.0) {
                        // Degenerate axis: the anchor line holds this DoF
                        // constant, so either every point on it satisfies the
                        // threshold (no restriction on the projection
                        // parameter), or none does.
                        if (std::abs(offset) > threshold_distance[dof]) {
                            are_all_below = false;
                            break;
                        }
                        continue;
                    }

                    // Is there a point t on the line that holds the threshold?
                    const double h0 = offset / delta_start_end;
                    const double t_start = h0 - threshold_distance[dof] / std::abs(delta_start_end);
                    const double t_end = h0 + threshold_distance[dof] / std::abs(delta_start_end);

                    t_start_max = std::max(t_start, t_start_max);
                    t_end_min = std::min(t_end, t_end_min);

                    if (t_start_max > t_end_min) {
                        are_all_below = false;
                        break;
                    }
                }
                if (!are_all_below) {
                    break;
                }
            }

            is_active[end - 2] = !are_all_below;
            if (!are_all_below) {
                start = end - 1;
            }
        }

        std::vector<Vector<double>> filtered_positions;
        filtered_positions.reserve(n_waypoints);
        for (size_t i = 0; i < n_waypoints; ++i) {
            if (is_active[i]) {
                filtered_positions.push_back(input.intermediate_positions[i]);
            }
        }

        return filtered_positions;
    }

    //! Validate the input as well as the Ruckig instance for trajectory calculation
    template<bool throw_validation_error = true>
    bool validate_input(const InputParameter<DOFs, CustomVector>& input, bool check_current_state_within_limits = false, bool check_target_state_within_limits = true) const {
        if (degrees_of_freedom == 0) {
            if constexpr (throw_validation_error) {
                throw RuckigError("the ruckig instance was constructed with zero degrees of freedom.");
            }
            return false;
        }

        if (!input.template validate<throw_validation_error>(check_current_state_within_limits, check_target_state_within_limits)) {
            return false;
        }

        if (!input.intermediate_positions.empty() && input.control_interface == ControlInterface::Position) {
            if (input.intermediate_positions.size() > max_number_of_waypoints) {
                if constexpr (throw_validation_error) {
                    throw RuckigError("The number of intermediate positions " + std::to_string(input.intermediate_positions.size()) + " exceeds the maximum number of waypoints " + std::to_string(max_number_of_waypoints) + ".");
                }
                return false;
            }
        }

        if (delta_time <= 0.0 && input.duration_discretization != DurationDiscretization::Continuous) {
            if constexpr (throw_validation_error) {
                throw RuckigError("delta time (control rate) parameter " + std::to_string(delta_time) + " should be larger than zero.");
            }
            return false;
        }

        return true;
    }

    //! Calculate a new trajectory for the given input
    Result calculate(const InputParameter<DOFs, CustomVector>& input, Trajectory<DOFs, CustomVector>& trajectory) {
        bool was_interrupted {false};
        return calculate(input, trajectory, was_interrupted);
    }

    //! Calculate a new trajectory for the given input and check for interruption
    Result calculate(const InputParameter<DOFs, CustomVector>& input, Trajectory<DOFs, CustomVector>& trajectory, bool& was_interrupted) {
        if (!validate_input<throw_error>(input, false, true)) {
            return Result::ErrorInvalidInput;
        }

        // The waypoint path is served by the cloud calculator; its numerics
        // are not affected by local unit magnitudes.
        const bool waypoints_path = !input.intermediate_positions.empty() && input.control_interface == ControlInterface::Position;

        Result result = calculator.template calculate<throw_error>(input, trajectory, delta_time, was_interrupted);
        if (waypoints_path || was_interrupted || result == Result::Working || result == Result::Finished || input.duration_discretization != DurationDiscretization::Continuous) {
            return result;
        }

        // Failure-triggered normalized retry (scaling theorem): a problem
        // whose coordinates live far from O(1) magnitudes can fail purely
        // from floating-point range effects. Re-solve in a unit box with
        // length scale L and time scale theta = sqrt(L / A); durations map
        // back as t_real = t_normalized * theta. Healthy solves never pay
        // for this; failed ones get one extra attempt.
        double length_scale = 0.0;
        double accel_scale = 0.0;
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!input.enabled[dof]) {
                continue;
            }
            length_scale = std::max(length_scale, std::max(std::abs(input.current_position[dof]), std::abs(input.target_position[dof])));
            accel_scale = std::max(accel_scale, input.max_acceleration[dof]);
        }

        if (!(length_scale > 0.0 && accel_scale > 0.0)) {
            return result;
        }

        // Uniform physical scaling keeps theta constant, so the trigger is
        // the absolute magnitude of the coordinates (documented failure band
        // around 1e6..1e8), not theta itself.
        double vel_scale = 0.0;
        double jerk_scale = 0.0;
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!input.enabled[dof]) {
                continue;
            }
            vel_scale = std::max(vel_scale, input.max_velocity[dof]);
            jerk_scale = std::max(jerk_scale, input.max_jerk[dof]);
        }
        const double magnitude = std::max({length_scale, vel_scale, accel_scale, jerk_scale});
        const double theta = std::sqrt(length_scale / accel_scale);
        if (!(magnitude > 1e4 || (magnitude > 0.0 && magnitude < 1e-4))) {
            return result;
        }

        const double inv_l = 1.0 / length_scale;

        std::optional<Trajectory<DOFs, CustomVector>> scaled_trajectory;
        auto make_scaled_trajectory = [&]() {
            if constexpr (DOFs == 0) {
                scaled_trajectory.emplace(degrees_of_freedom);
            } else {
                scaled_trajectory.emplace();
            }
        };

        auto scale_position = [&](double v) { return v * inv_l; };
        auto scale_velocity = [&](double v) { return v * theta * inv_l; };
        auto scale_acceleration = [&](double v) { return v * theta * theta * inv_l; };
        auto scale_jerk = [&](double v) { return v * theta * theta * theta * inv_l; };

        auto scaled = input;
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (!input.enabled[dof]) {
                continue;
            }
            scaled.current_position[dof] = scale_position(input.current_position[dof]);
            scaled.current_velocity[dof] = scale_velocity(input.current_velocity[dof]);
            scaled.current_acceleration[dof] = scale_acceleration(input.current_acceleration[dof]);
            scaled.target_position[dof] = scale_position(input.target_position[dof]);
            scaled.target_velocity[dof] = scale_velocity(input.target_velocity[dof]);
            scaled.target_acceleration[dof] = scale_acceleration(input.target_acceleration[dof]);
            scaled.max_velocity[dof] = scale_velocity(input.max_velocity[dof]);
            scaled.max_acceleration[dof] = scale_acceleration(input.max_acceleration[dof]);
            scaled.max_jerk[dof] = scale_jerk(input.max_jerk[dof]);
            if (input.min_velocity) {
                scaled.min_velocity.value()[dof] = scale_velocity(input.min_velocity.value()[dof]);
            }
            if (input.min_acceleration) {
                scaled.min_acceleration.value()[dof] = scale_acceleration(input.min_acceleration.value()[dof]);
            }
            if constexpr (DOFs == 0) { } else {
                scaled.enabled[dof] = input.enabled[dof];
            }
        }
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            scaled.max_position[dof] = scale_position(scaled.max_position[dof]);
            scaled.min_position[dof] = scale_position(scaled.min_position[dof]);
        }
        if (input.minimum_duration) {
            scaled.minimum_duration = input.minimum_duration.value() / theta;
        }

        make_scaled_trajectory();
        Result scaled_result = calculator.template calculate<throw_error>(scaled, scaled_trajectory.value(), delta_time, was_interrupted);
        if (scaled_result != Result::Working || was_interrupted) {
            return result;
        }

        // Unscale the solution back to physical units.
        scaled_trajectory.value().rescale(length_scale, theta);

        // The unit box is normalized by one global length scale, so a DoF whose
        // motion is orders of magnitude below the largest coordinate occupies a
        // correspondingly tiny share of that box. Round-off that is negligible
        // against the box is enormous once scaled back, and the normalized solve
        // cannot see it: it judges each DoF against a target it has itself
        // shrunk. Hold the rescaled trajectory to the solver's own target
        // tolerances in the caller's units, and keep the original refusal when
        // it misses -- a wrong answer is worse than the error it replaces.
        if (!reaches_target(input, scaled_trajectory.value())) {
            return result;
        }

        // Replace the failed attempt's output only once the retry has earned it.
        trajectory = scaled_trajectory.value();

        return Result::Working;
    }

    //! Get the next output state (with step delta_time) along the calculated trajectory for the given input
    Result update(const InputParameter<DOFs, CustomVector>& input, OutputParameter<DOFs, CustomVector>& output) {
        if (delta_time <= 0.0) {
            // Stepping requires a control cycle; the offline default of -1
            // would integrate backwards and emit diverging states.
            if constexpr (throw_error) {
                throw RuckigError("update requires a valid control cycle: construct the ruckig instance with a positive delta_time.");
            }
            return Result::ErrorInvalidInput;
        }

        if constexpr (DOFs == 0 && throw_error) {
            if (degrees_of_freedom != input.degrees_of_freedom || degrees_of_freedom != output.degrees_of_freedom) {
                throw RuckigError("mismatch in degrees of freedom (vector size).");
            }
        }

        output.new_calculation = false;

        Result result {Result::Working};
        if (!current_input_initialized || input != current_input) {
            // Only the calculation itself is timed. A cycle that finds the input
            // unchanged performs no calculation, it just samples the trajectory
            // it already has, and in a control loop that is every cycle of a
            // motion but the first: reading the clock twice there used to cost
            // more than the rest of the call put together. `new_calculation`
            // says whether the figure below refers to anything.
            const auto start = std::chrono::steady_clock::now();
            result = calculate(input, output.trajectory, output.was_calculation_interrupted);
            const auto stop = std::chrono::steady_clock::now();
            output.calculation_duration = std::chrono::duration_cast<std::chrono::nanoseconds>(stop - start).count() / 1000.0;

            // ErrorPositionalLimits is terminal: no trajectory is delivered.
            // A plan that leaves the workspace must not be sampled into the
            // plant -- a controller driving into a wall cannot rely on a
            // later call succeeding the way an out-of-box velocity state
            // can -- and on the Step-1 path the stored trajectory is not
            // even fully computed. The caller owns recovery.
            if (result != Result::Working) {
                return result;
            }

            current_input = input;
            current_input_initialized = true;
            output.time = 0.0;
            output.new_calculation = true;
        } else {
            output.calculation_duration = 0.0;
        }

        const size_t old_section = output.new_section;
        output.time += delta_time;
        output.trajectory.at_time(output.time, output.new_position, output.new_velocity, output.new_acceleration, output.new_jerk, output.new_section);
        output.did_section_change = (output.new_section > old_section);  // Report only forward section changes

        output.pass_to_input(current_input);

        if (output.time > output.trajectory.get_duration()) {
            return Result::Finished;
        }

        return result;
    }
};


template<size_t DOFs, template<class, size_t> class CustomVector = StandardVector>
using RuckigThrow = Ruckig<DOFs, CustomVector, true>;


} // namespace ruckig
