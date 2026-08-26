#pragma once

#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
#include <optional>
#include <tuple>
#include <type_traits>

#include <ruckig/block.hpp>
#include <ruckig/brake.hpp>
#include <ruckig/error.hpp>
#include <ruckig/infeasibility.hpp>
#include <ruckig/input_parameter.hpp>
#include <ruckig/profile.hpp>
#include <ruckig/position.hpp>
#include <ruckig/trajectory.hpp>
#include <ruckig/velocity.hpp>


namespace ruckig {

//! Calculation class for a state-to-state trajectory.
template<size_t DOFs, template<class, size_t> class CustomVector = StandardVector>
class TargetCalculator {
private:
    template<class T> using Vector = CustomVector<T, DOFs>;
    template<class T> using StandardVectorIntervals = StandardSizeVector<T, DOFs, 3*DOFs+1>;

    constexpr static double eps {std::numeric_limits<double>::epsilon()};
    constexpr static bool return_error_at_maximal_duration {true};

    //! Must this DoF leave its own box, whatever plan is chosen?
    //!
    //! Either a boundary state is already outside the box -- the plan does not
    //! get to pick its endpoints -- or the acceleration there cannot reach zero
    //! before the velocity has left it. Reducing `|a|` to zero at the jerk
    //! limit costs at least `a^2 / (2 jMax)` of velocity, so a state well
    //! inside the box is still past saving when the jerk limit is tight
    //! relative to the acceleration it starts with.
    //!
    //! Same predicate as the position sweep's classifier in
    //! test/validation_oracle.cpp.
    template<class Inp>
    static inline bool excursion_is_inevitable(const Inp& inp, size_t dof) {
        const double j_max = inp.max_jerk[dof];
        const double v_max = inp.max_velocity[dof];
        const double v_min = inp.min_velocity ? inp.min_velocity.value()[dof] : -v_max;
        const double a_max = inp.max_acceleration[dof];
        const double a_min = inp.min_acceleration ? inp.min_acceleration.value()[dof] : -a_max;

        const auto past_saving = [&](double v, double a) {
            if (!(j_max > 0.0)) {
                return false;
            }
            if (a > 0.0 && v + a * a / (2 * j_max) > v_max) {
                return true;
            }
            return a < 0.0 && v - a * a / (2 * j_max) < v_min;
        };

        const auto outside = [&](double v, double a) {
            return v > v_max || v < v_min || a > a_max || a < a_min;
        };

        return outside(inp.current_velocity[dof], inp.current_acceleration[dof])
            || outside(inp.target_velocity[dof], inp.target_acceleration[dof])
            || past_saving(inp.current_velocity[dof], inp.current_acceleration[dof])
            || past_saving(inp.target_velocity[dof], inp.target_acceleration[dof]);
    }

    //! Is a synchronization time the duration of a profile Step 1 already built?
    //!
    //! The tolerance has to be relative. `2*eps` alone is half a ULP of 1.0, so
    //! for a trajectory lasting 100 s it is thirty times finer than one ULP of
    //! the duration itself and the test can never fire: Step 2 was then asked
    //! for a duration a couple of ULP away from the only one that has a
    //! solution, which is the worst-conditioned request that can be made of it,
    //! and it declined problems whose answer Step 1 was already holding. The
    //! relative term is the tolerance `Block` uses to merge profiles by duration.
    //!
    //! Scaling by the synchronization time alone is enough, and it is never
    //! negative: where the test can pass the two durations agree to within the
    //! tolerance and so share a scale, and where they do not the test fails
    //! whichever of the two it is scaled by.
    static inline bool is_extremal_duration(double t_profile, double t_extremal) {
        constexpr double rel_tolerance {256 * std::numeric_limits<double>::epsilon()};
        return std::abs(t_profile - t_extremal) <= 2*eps + rel_tolerance * t_profile;
    }

    Vector<double> new_phase_control, pd; // For phase synchronization
    StandardVectorIntervals<double> possible_t_syncs;
    StandardVectorIntervals<size_t> idx;

    StandardVector<Block, DOFs> blocks;
    StandardVector<double, DOFs> inp_min_velocity, inp_min_acceleration;

    StandardVector<double, DOFs> inp_min_position, inp_max_position;
    StandardVector<double, DOFs> eff_max_velocity, eff_min_velocity;
    bool position_limits_active {false};

    StandardVector<ControlInterface, DOFs> inp_per_dof_control_interface;
    StandardVector<Synchronization, DOFs> inp_per_dof_synchronization;
    StandardVector<bool, DOFs> inp_enabled;

    //! Is the trajectory (in principle) phase synchronizable?
    bool is_input_collinear(const InputParameter<DOFs, CustomVector>& inp, Profile::Direction limiting_direction, size_t limiting_dof) {
        // Check that vectors pd, v0, a0, vf, af are collinear
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            pd[dof] = inp.target_position[dof] - inp.current_position[dof];
        }

        const Vector<double>* scale_vector = nullptr;
        std::optional<size_t> scale_dof; // Need to find a scale DOF because limiting DOF might not be phase synchronized
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (inp_per_dof_synchronization[dof] != Synchronization::Phase) {
                continue;
            }

            if (inp_per_dof_control_interface[dof] == ControlInterface::Position && std::abs(pd[dof]) > eps) {
                scale_vector = &pd;
                scale_dof = dof;
                break;

            } else if (std::abs(inp.current_velocity[dof]) > eps) {
                scale_vector = &inp.current_velocity;
                scale_dof = dof;
                break;

            } else if (std::abs(inp.current_acceleration[dof]) > eps) {
                scale_vector = &inp.current_acceleration;
                scale_dof = dof;
                break;

            } else if (std::abs(inp.target_velocity[dof]) > eps) {
                scale_vector = &inp.target_velocity;
                scale_dof = dof;
                break;

            } else if (std::abs(inp.target_acceleration[dof]) > eps) {
                scale_vector = &inp.target_acceleration;
                scale_dof = dof;
                break;
            }
        }

        if (!scale_dof) {
            return false; // Zero everywhere is in theory collinear, but that trivial case is better handled elsewhere
        }

        const double scale = scale_vector->operator[](*scale_dof);
        const double pd_scale = pd[*scale_dof] / scale;
        const double v0_scale = inp.current_velocity[*scale_dof] / scale;
        const double vf_scale = inp.target_velocity[*scale_dof] / scale;
        const double a0_scale = inp.current_acceleration[*scale_dof] / scale;
        const double af_scale = inp.target_acceleration[*scale_dof] / scale;

        const double scale_limiting = scale_vector->operator[](limiting_dof);
        double control_limiting = (limiting_direction == Profile::Direction::UP) ? inp.max_jerk[limiting_dof] : -inp.max_jerk[limiting_dof];
        if (std::isinf(inp.max_jerk[limiting_dof])) {
            control_limiting = (limiting_direction == Profile::Direction::UP) ? inp.max_acceleration[limiting_dof] : inp_min_acceleration[limiting_dof];
        }

        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (inp_per_dof_synchronization[dof] != Synchronization::Phase) {
                continue;
            }

            const double current_scale = scale_vector->operator[](dof);
            if (
                (inp_per_dof_control_interface[dof] == ControlInterface::Position && std::abs(pd[dof] - pd_scale * current_scale) > eps)
                || std::abs(inp.current_velocity[dof] - v0_scale * current_scale) > eps
                || std::abs(inp.current_acceleration[dof] - a0_scale * current_scale) > eps
                || std::abs(inp.target_velocity[dof] - vf_scale * current_scale) > eps
                || std::abs(inp.target_acceleration[dof] - af_scale * current_scale) > eps
            ) {
                return false;
            }

            new_phase_control[dof] = control_limiting * current_scale / scale_limiting;
        }

        return true;
    }

    bool synchronize(std::optional<double> t_min, double& t_sync, std::optional<size_t>& limiting_dof, Vector<Profile>& profiles, bool discrete_duration, double delta_time) {
        // Check for (degrees_of_freedom == 1 && !t_min && !discrete_duration) is now outside

        // Possible t_syncs are the start times of the intervals and optional t_min
        bool any_interval {false};
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            // Ignore DoFs without synchronization here
            if (inp_per_dof_synchronization[dof] == Synchronization::None) {
                possible_t_syncs[dof] = 0.0;
                possible_t_syncs[degrees_of_freedom + dof] = std::numeric_limits<double>::infinity();
                possible_t_syncs[2 * degrees_of_freedom + dof] = std::numeric_limits<double>::infinity();
                continue;
            }

            if (!inp_enabled[dof]) {
                // A disabled DoF must never become the limiting DoF (its
                // block holds no profile). Zero candidates sort first and
                // the scan starts at the largest t_min, so they are only
                // reached in the trivial all-zero case; the limiting write
                // below keeps their held profile intact.
                possible_t_syncs[dof] = 0.0;
                possible_t_syncs[degrees_of_freedom + dof] = std::numeric_limits<double>::infinity();
                possible_t_syncs[2 * degrees_of_freedom + dof] = std::numeric_limits<double>::infinity();
                continue;
            }

            possible_t_syncs[dof] = blocks[dof].t_min;
            possible_t_syncs[degrees_of_freedom + dof] = blocks[dof].a ? blocks[dof].a->right : std::numeric_limits<double>::infinity();
            possible_t_syncs[2 * degrees_of_freedom + dof] = blocks[dof].b ? blocks[dof].b->right : std::numeric_limits<double>::infinity();
            any_interval |= blocks[dof].a || blocks[dof].b;
        }
        possible_t_syncs[3 * degrees_of_freedom] = t_min.value_or(std::numeric_limits<double>::infinity());
        any_interval |= t_min.has_value();

        if (discrete_duration) {
            for (auto& possible_t_sync: possible_t_syncs) {
                if (std::isinf(possible_t_sync)) {
                    continue;
                }

                const double remainder = std::fmod(possible_t_sync, delta_time); // in [0, delta_time)
                if (remainder > eps) {
                    possible_t_sync += delta_time - remainder;
                }
            }
        }

        // Test them in sorted order
        auto idx_end = any_interval ? idx.end() : idx.begin() + degrees_of_freedom;
        std::iota(idx.begin(), idx_end, 0);
        std::sort(idx.begin(), idx_end, [&](size_t i, size_t j) { return possible_t_syncs[i] < possible_t_syncs[j]; });

        // Start at last tmin (or worse)
        for (auto i = idx.begin() + degrees_of_freedom - 1; i != idx_end; ++i) {
            const double possible_t_sync = possible_t_syncs[*i];
            bool is_blocked {false};
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (inp_per_dof_synchronization[dof] == Synchronization::None) {
                    continue; // inner dof loop
                }
                if (blocks[dof].is_blocked(possible_t_sync)) {
                    is_blocked = true;
                    break; // inner dof loop
                }
            }
            if (is_blocked || possible_t_sync < t_min.value_or(0.0) || std::isinf(possible_t_sync)) {
                continue;
            }

            t_sync = possible_t_sync;
            if (*i == 3*degrees_of_freedom) { // Optional t_min
                limiting_dof = std::nullopt;
                return true;
            }

            const auto div = std::div(static_cast<long>(*i), static_cast<long>(degrees_of_freedom));
            limiting_dof = div.rem;
            if (inp_enabled[limiting_dof.value()]) {
                switch (div.quot) {
                    case 0: {
                        profiles[limiting_dof.value()] = blocks[limiting_dof.value()].p_min;
                    } break;
                    case 1: {
                        profiles[limiting_dof.value()] = blocks[limiting_dof.value()].a->profile;
                    } break;
                    case 2: {
                        profiles[limiting_dof.value()] = blocks[limiting_dof.value()].b->profile;
                    } break;
                }
            }
            return true;
        }

        return false;
    }

    //! ---- Position limit (min_position / max_position) enforcement ----

    static double position_limit_tolerance(double limit) {
        return 1e-8 * std::max(std::abs(limit), 1.0);
    }

    //! Start position of a profile, including a possible brake pre-trajectory
    static double profile_start_position(const Profile& profile) {
        return profile.brake.duration > 0.0 ? profile.brake.p[0] : profile.p[0];
    }

    //! Exact forward travel until a full stop (v = 0, a = 0) from (v, a)
    std::pair<double, double> stop_distances(size_t dof, const InputParameter<DOFs, CustomVector>& inp, double v, double a) const {
        const double j_max = inp.max_jerk[dof];
        const double a_max = inp.max_acceleration[dof];
        const double a_min = inp_min_acceleration[dof];
        if (!std::isinf(j_max)) {
            return {stop_distance_third_order(v, a, a_min, j_max), stop_distance_third_order(-v, -a, a_max, j_max)};
        } else if (!std::isinf(a_max) || !std::isinf(a_min)) {
            return {stop_distance_second_order(v, a_min), stop_distance_second_order(-v, a_max)};
        }
        return {0.0, 0.0};
    }

    //! Check a single profile against the position limits of `dof`.
    //! Returns (upper_limit_violated, lower_limit_violated). Besides the extrema
    //! of the profile itself, the end state must leave enough margin for a full
    //! stop inside the limits, so that the system can always stay in the workspace.
    std::pair<bool, bool> profile_position_violations(size_t dof, const InputParameter<DOFs, CustomVector>& inp, const Profile& profile) const {
        // If the current position already lies outside the limits, the
        // trajectory back inside is still allowed - it must only never move
        // further outside than its start
        const double p_start = profile_start_position(profile);
        const double max_pos = std::max(inp_max_position[dof], p_start);
        const double min_pos = std::min(inp_min_position[dof], p_start);
        const double tol_up = position_limit_tolerance(max_pos);
        const double tol_down = position_limit_tolerance(min_pos);

        const Bound ext = profile.get_position_extrema();
        bool up = ext.max > max_pos + tol_up;
        bool down = ext.min < min_pos - tol_down;

        const auto [stop_up, stop_down] = stop_distances(dof, inp, profile.v.back(), profile.a.back());
        up |= profile.p.back() + stop_up > max_pos + tol_up;
        down |= profile.p.back() - stop_down < min_pos - tol_down;

        return {up, down};
    }

    //! Check all candidate profiles of the step-1 block of `dof` against the
    //! position limits. Returns (upper_violated, lower_violated) over all of them,
    //! as the synchronization may select any of the block profiles later on.
    std::pair<bool, bool> block_position_violations(size_t dof) const {
        // All block profiles share the same start state (see
        // profile_position_violations for the rationale of relaxing by it)
        const double p_start = profile_start_position(blocks[dof].p_min);
        const double max_pos = std::max(inp_max_position[dof], p_start);
        const double min_pos = std::min(inp_min_position[dof], p_start);
        const double tol_up = position_limit_tolerance(max_pos);
        const double tol_down = position_limit_tolerance(min_pos);

        bool up = false;
        bool down = false;
        const auto check = [&](const Profile& profile) {
            const Bound ext = profile.get_position_extrema();
            up |= ext.max > max_pos + tol_up;
            down |= ext.min < min_pos - tol_down;
        };

        check(blocks[dof].p_min);
        if (blocks[dof].a) {
            check(blocks[dof].a->profile);
        }
        if (blocks[dof].b) {
            check(blocks[dof].b->profile);
        }
        return {up, down};
    }

    //! Run step 1 for a position-interface DoF with the current effective velocity limits
    bool run_position_step1(size_t dof, const InputParameter<DOFs, CustomVector>& inp, Profile& p) {
        if (!std::isinf(inp.max_jerk[dof])) {
            PositionThirdOrderStep1 step1 {p.p[0], p.v[0], p.a[0], p.pf, p.vf, p.af, eff_max_velocity[dof], eff_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]};
            return step1.get_profile(p, blocks[dof]);
        } else if (!std::isinf(inp.max_acceleration[dof])) {
            PositionSecondOrderStep1 step1 {p.p[0], p.v[0], p.pf, p.vf, eff_max_velocity[dof], eff_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof]};
            return step1.get_profile(p, blocks[dof]);
        } else {
            PositionFirstOrderStep1 step1 {p.p[0], p.pf, eff_max_velocity[dof], eff_min_velocity[dof]};
            return step1.get_profile(p, blocks[dof]);
        }
    }

    //! Active position-limit enforcement after step 1: if any block profile of
    //! `dof` would leave the position limits, shrink the effective velocity
    //! limits by a bounded search and re-run step 1.
    //!
    //! Honest scope: this checks the block's extremal profiles (the left
    //! endpoints of its feasible duration intervals), not every interior
    //! duration -- Step 2 can still hand back an interior profile that leaves
    //! the limits, which the final gate after synchronization catches. What
    //! this pass buys is an honest `t_min`: `synchronize` then picks a
    //! duration the tightened DoF can actually serve. Returns false if no
    //! compliant profile was found within the iteration budget.
    bool enforce_position_limits_step1(size_t dof, const InputParameter<DOFs, CustomVector>& inp, Profile& p) {
        constexpr size_t MAX_ITERS {24};

        const auto [up_viol, down_viol] = block_position_violations(dof);
        if (!up_viol && !down_viol) {
            return true;
        }

        bool search_up = up_viol;
        bool search_down = down_viol;
        // The search floor is not just vf: below the post-brake start
        // velocity no profile exists at all (Step 1 has no in-box start),
        // and probing there only burns iterations conflating "structurally
        // infeasible" with "too restrictive".
        double lo_up = std::max(std::max(p.vf, p.v[0]), 0.0);
        double hi_up = eff_max_velocity[dof];
        double lo_down = std::max(std::max(-p.vf, -p.v[0]), 0.0);
        double hi_down = -eff_min_velocity[dof];
        std::optional<std::pair<double, double>> best;

        for (size_t iter = 0; iter < MAX_ITERS; ++iter) {
            if (search_up) {
                eff_max_velocity[dof] = 0.5 * (lo_up + hi_up);
            }
            if (search_down) {
                eff_min_velocity[dof] = -0.5 * (lo_down + hi_down);
            }

            if (!run_position_step1(dof, inp, p)) {
                // Too restrictive for any feasible profile: enlarge again
                if (search_up) {
                    lo_up = eff_max_velocity[dof];
                }
                if (search_down) {
                    lo_down = -eff_min_velocity[dof];
                }
                continue;
            }

            const auto [up, down] = block_position_violations(dof);
            if (up) {
                search_up = true;
                hi_up = eff_max_velocity[dof];
            } else if (search_up) {
                lo_up = eff_max_velocity[dof];
            }
            if (down) {
                search_down = true;
                hi_down = -eff_min_velocity[dof];
            } else if (search_down) {
                lo_down = -eff_min_velocity[dof];
            }

            if (!up && !down) {
                best = {eff_max_velocity[dof], eff_min_velocity[dof]};
                const bool converged_up = !search_up || (hi_up - lo_up) <= 1e-4 * std::max(hi_up, 1.0);
                const bool converged_down = !search_down || (hi_down - lo_down) <= 1e-4 * std::max(hi_down, 1.0);
                if (converged_up && converged_down) {
                    break;
                }
            }
        }

        if (!best) {
            return false;
        }
        eff_max_velocity[dof] = best->first;
        eff_min_velocity[dof] = best->second;
        // Leave the block in the compliant state
        return run_position_step1(dof, inp, p);
    }

    //! Last-resort repair when a synchronized (step 2 / phase-sync) profile
    //! leaves the position limits: shrink the effective velocity limits (or the
    //! clamped target velocity for the velocity interface) by bisection and
    //! re-run step 2 for this DoF only, keeping the trajectory duration fixed.
    bool repair_profile_step2(size_t dof, const InputParameter<DOFs, CustomVector>& inp, double duration, Profile& profile) {
        constexpr size_t MAX_ITERS {16};

        const Profile original = profile;
        const double t_profile = duration - profile.brake.duration - profile.accel.duration;

        switch (inp_per_dof_control_interface[dof]) {
            case ControlInterface::Position: {
                double lo_up = std::max(std::max(profile.vf, profile.v[0]), 0.0);
                double hi_up = eff_max_velocity[dof];
                double lo_down = std::max(-profile.vf, -profile.v[0]);
                double hi_down = -eff_min_velocity[dof];
                bool search_up = false;
                bool search_down = false;
                double v_up = eff_max_velocity[dof];
                double v_down = eff_min_velocity[dof];
                std::optional<Profile> best;

                {
                    const auto [up, down] = profile_position_violations(dof, inp, profile);
                    search_up |= up;
                    search_down |= down;
                    if (!up && !down) {
                        return true;
                    }
                }

                for (size_t iter = 0; iter < MAX_ITERS; ++iter) {
                    if (search_up) {
                        v_up = 0.5 * (lo_up + hi_up);
                    }
                    if (search_down) {
                        v_down = -0.5 * (lo_down + hi_down);
                    }

                    profile = original;
                    bool found;
                    if (!std::isinf(inp.max_jerk[dof])) {
                        PositionThirdOrderStep2 step2 {t_profile, profile.p[0], profile.v[0], profile.a[0], profile.pf, profile.vf, profile.af, v_up, v_down, inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]};
                        found = step2.get_profile(profile);
                    } else if (!std::isinf(inp.max_acceleration[dof])) {
                        PositionSecondOrderStep2 step2 {t_profile, profile.p[0], profile.v[0], profile.pf, profile.vf, v_up, v_down, inp.max_acceleration[dof], inp_min_acceleration[dof]};
                        found = step2.get_profile(profile);
                    } else {
                        PositionFirstOrderStep2 step2 {t_profile, profile.p[0], profile.pf, v_up, v_down};
                        found = step2.get_profile(profile);
                    }

                    if (!found) {
                        // Too restrictive for this fixed duration: enlarge again
                        if (search_up) {
                            lo_up = v_up;
                        }
                        if (search_down) {
                            lo_down = -v_down;
                        }
                        continue;
                    }

                    const auto [up, down] = profile_position_violations(dof, inp, profile);
                    if (up) {
                        search_up = true;
                        hi_up = v_up;
                    } else if (search_up) {
                        lo_up = v_up;
                    }
                    if (down) {
                        search_down = true;
                        hi_down = -v_down;
                    } else if (search_down) {
                        lo_down = -v_down;
                    }

                    if (!up && !down) {
                        best = profile;
                        break;
                    }
                }

                if (best) {
                    profile = *best;
                    return true;
                }
                profile = original;
                return false;
            }
            case ControlInterface::Velocity: {
                double lo = 0.0;
                double hi = std::abs(profile.vf);
                const double sign = profile.vf < 0.0 ? -1.0 : 1.0;
                std::optional<Profile> best;

                for (size_t iter = 0; iter < MAX_ITERS; ++iter) {
                    const double vf = sign * 0.5 * (lo + hi);
                    profile = original;
                    profile.vf = vf;

                    bool found;
                    if (!std::isinf(inp.max_jerk[dof])) {
                        VelocityThirdOrderStep2 step2 {t_profile, profile.v[0], profile.a[0], vf, profile.af, eff_max_velocity[dof], eff_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]};
                        found = step2.get_profile(profile);
                    } else {
                        VelocitySecondOrderStep2 step2 {t_profile, profile.v[0], vf, inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_velocity[dof], inp_min_velocity[dof]};
                        found = step2.get_profile(profile);
                    }

                    if (!found) {
                        lo = 0.5 * (lo + hi);
                        continue;
                    }

                    const auto [up, down] = profile_position_violations(dof, inp, profile);
                    if (up || down) {
                        hi = std::abs(vf);
                    } else {
                        best = profile;
                        lo = std::abs(vf);
                        if (hi - lo <= 1e-4 * std::max(hi, 1.0)) {
                            break;
                        }
                    }
                }

                if (best) {
                    profile = *best;
                    // Keep the endpoint pin consistent after the rewrite.
                    profile.pf = profile.p.back();
                    return true;
                }
                profile = original;
                return false;
            }
            default:
                return false;
        }
    }

public:
    size_t degrees_of_freedom;

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit TargetCalculator(): degrees_of_freedom(DOFs) { }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit TargetCalculator(size_t dofs): degrees_of_freedom(dofs) {
        blocks.resize(dofs);
        inp_min_velocity.resize(dofs);
        inp_min_position.resize(dofs);
        inp_max_position.resize(dofs);
        eff_max_velocity.resize(dofs);
        eff_min_velocity.resize(dofs);
        inp_min_acceleration.resize(dofs);
        inp_per_dof_control_interface.resize(dofs);
        inp_per_dof_synchronization.resize(dofs);
        inp_enabled.resize(dofs);
        new_phase_control.resize(dofs);
        pd.resize(dofs);
        possible_t_syncs.resize(3*dofs+1);
        idx.resize(3*dofs+1);
    }

    //! Single solve attempt (see calculate for the degeneracy retry)
    template<bool throw_error>
    Result calculate_attempt(const InputParameter<DOFs, CustomVector>& inp, Trajectory<DOFs, CustomVector>& traj, double delta_time, bool& was_interrupted) {
        was_interrupted = false;
        traj.resize(0);

        position_limits_active = false;
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            inp_max_position[dof] = inp.max_position[dof];
            inp_min_position[dof] = inp.min_position[dof];
            position_limits_active |= std::isfinite(inp_max_position[dof]) || std::isfinite(inp_min_position[dof]);
        }

        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            auto& p = traj.profiles[0][dof];
            inp_min_velocity[dof] = inp.min_velocity ? inp.min_velocity.value()[dof] : -inp.max_velocity[dof];
            inp_min_acceleration[dof] = inp.min_acceleration ? inp.min_acceleration.value()[dof] : -inp.max_acceleration[dof];
            inp_per_dof_control_interface[dof] = inp.per_dof_control_interface ? inp.per_dof_control_interface.value()[dof] : inp.control_interface;
            inp_per_dof_synchronization[dof] = inp.per_dof_synchronization ? inp.per_dof_synchronization.value()[dof] : inp.synchronization;
            inp_enabled[dof] = inp.enabled[dof];
            if (!inp.enabled[dof]) {
                p.p.back() = inp.current_position[dof];
                p.v.back() = inp.current_velocity[dof];
                p.a.back() = inp.current_acceleration[dof];
                p.t_sum.back() = 0.0;
                blocks[dof].t_min = 0.0;
                blocks[dof].a = std::nullopt;
                blocks[dof].b = std::nullopt;
                // A disabled DoF contributes nothing, so its independent
                // minimum duration must be zero -- not whatever an earlier
                // solve on this trajectory left behind.
                traj.independent_min_durations[dof] = 0.0;
                continue;
            }

            eff_max_velocity[dof] = inp.max_velocity[dof];
            eff_min_velocity[dof] = inp_min_velocity[dof];
            // The evaluator's own polynomial noise can place a sampled state
            // a few ULP outside the box it was generated in (e.g. v = vmax +
            // 2e-15 on a cruise plateau). Treat such dust as being on the
            // bound -- the profile checkers tolerate the same slack -- so
            // replanning from the solver's own output never trips the solver.
            double cur_v = inp.current_velocity[dof];
            double cur_a = inp.current_acceleration[dof];
            {
                const double dust_v = 1e-9 * std::max(1.0, std::abs(inp.max_velocity[dof]));
                const double dust_a = 1e-9 * std::max(1.0, std::abs(inp.max_acceleration[dof]));
                if (cur_v > inp.max_velocity[dof] && cur_v - inp.max_velocity[dof] <= dust_v) {
                    cur_v = inp.max_velocity[dof];
                } else if (cur_v < inp_min_velocity[dof] && inp_min_velocity[dof] - cur_v <= dust_v) {
                    cur_v = inp_min_velocity[dof];
                }
                if (cur_a > inp.max_acceleration[dof] && cur_a - inp.max_acceleration[dof] <= dust_a) {
                    cur_a = inp.max_acceleration[dof];
                } else if (cur_a < inp_min_acceleration[dof] && inp_min_acceleration[dof] - cur_a <= dust_a) {
                    cur_a = inp_min_acceleration[dof];
                }
            }

            // Calculate brake (if input exceeds or will exceed limits)
            switch (inp_per_dof_control_interface[dof]) {
                case ControlInterface::Position: {
                    if (!std::isinf(inp.max_jerk[dof])) {
                        if (position_limits_active) {
                            p.brake.get_position_brake_trajectory_with_position_limits(inp.current_position[dof], cur_v, cur_a, inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof], inp_min_position[dof], inp_max_position[dof]);
                        } else {
                            p.brake.get_position_brake_trajectory(cur_v, cur_a, inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]);
                        }
                    } else if (!std::isinf(inp.max_acceleration[dof])) {
                        if (position_limits_active) {
                            p.brake.get_second_order_position_brake_trajectory_with_position_limits(inp.current_position[dof], cur_v, inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp_min_position[dof], inp_max_position[dof]);
                        } else {
                            p.brake.get_second_order_position_brake_trajectory(cur_v, inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof]);
                        }
                    }
                    p.set_boundary(inp.current_position[dof], cur_v, cur_a, inp.target_position[dof], inp.target_velocity[dof], inp.target_acceleration[dof]);
                } break;
                case ControlInterface::Velocity: {
                    if (!std::isinf(inp.max_jerk[dof])) {
                        p.brake.get_velocity_brake_trajectory(cur_a, inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]);
                    } else {
                        p.brake.get_second_order_velocity_brake_trajectory();
                    }

                    // With position limits, cap the effective target velocity so
                    // that a full stop always fits inside the remaining distance
                    // to the limits. The user's input is not modified.
                    double target_v = inp.target_velocity[dof];
                    if (position_limits_active) {
                        const double p0 = inp.current_position[dof];
                        const double cap_up = !std::isinf(inp.max_jerk[dof])
                            ? velocity_cap_third_order(inp_max_position[dof] - p0, inp_min_acceleration[dof], inp.max_jerk[dof])
                            : (!std::isinf(inp.max_acceleration[dof]) ? velocity_cap_second_order(inp_max_position[dof] - p0, inp_min_acceleration[dof]) : std::numeric_limits<double>::infinity());
                        const double cap_down = !std::isinf(inp.max_jerk[dof])
                            ? velocity_cap_third_order(p0 - inp_min_position[dof], inp.max_acceleration[dof], inp.max_jerk[dof])
                            : (!std::isinf(inp.max_acceleration[dof]) ? velocity_cap_second_order(p0 - inp_min_position[dof], inp.max_acceleration[dof]) : std::numeric_limits<double>::infinity());
                        target_v = std::min(target_v, cap_up);
                        target_v = std::max(target_v, -cap_down);
                    }
                    p.set_boundary_for_velocity(inp.current_position[dof], cur_v, cur_a, target_v, inp.target_acceleration[dof]);
                } break;
            }

            // Finalize pre & post-trajectories
            if (!std::isinf(inp.max_jerk[dof])) {
                p.brake.finalize(p.p[0], p.v[0], p.a[0]);
                // p.accel.finalize(p.pf, p.vf, p.af);
            } else if (!std::isinf(inp.max_acceleration[dof])) {
                p.brake.finalize_second_order(p.p[0], p.v[0], p.a[0]);
                // p.accel.finalize_second_order(p.pf, p.vf, p.af);
            }

            // Fresh block per solve: stale intervals or bounds from a
            // previous calculation on this instance must not leak into the
            // synchronization decision of the next one.
            blocks[dof] = Block {};
            bool found_profile {false};
            switch (inp_per_dof_control_interface[dof]) {
                case ControlInterface::Position: {
                    found_profile = run_position_step1(dof, inp, p);
                    if (found_profile && position_limits_active && !enforce_position_limits_step1(dof, inp, p)) {
                        if constexpr (throw_error) {
                            throw RuckigError("no profile within position limits found in step 1, dof: " + std::to_string(dof) + " input: " + inp.to_string());
                        }
                        return Result::ErrorPositionalLimits;
                    }
                } break;
                case ControlInterface::Velocity: {
                    if (!std::isinf(inp.max_jerk[dof])) {
                        VelocityThirdOrderStep1 step1 {p.v[0], p.a[0], p.vf, p.af, inp.max_velocity[dof], inp_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]};
                        found_profile = step1.get_profile(p, blocks[dof]);
                    } else {
                        VelocitySecondOrderStep1 step1 {p.v[0], p.vf, inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_velocity[dof], inp_min_velocity[dof]};
                        found_profile = step1.get_profile(p, blocks[dof]);
                    }

                    // The velocity interface has no target position, so pf
                    // keeps its 0.0 default. Pin it to each profile's own end
                    // position: get_position_extrema() folds the endpoint into
                    // its result, and an unset default would be reported as a
                    // bogus extremum whenever the whole trajectory runs below
                    // (or above) the origin. Step 1 delivers its results in
                    // the block (synchronization later copies one of them out),
                    // so the block profiles are the ones to pin.
                    blocks[dof].p_min.pf = blocks[dof].p_min.p.back();
                    if (blocks[dof].a) {
                        blocks[dof].a->profile.pf = blocks[dof].a->profile.p.back();
                    }
                    if (blocks[dof].b) {
                        blocks[dof].b->profile.pf = blocks[dof].b->profile.p.back();
                    }
                } break;
            }

            if (!found_profile) {
                const bool has_zero_limits = (inp.max_acceleration[dof] == 0.0 || inp_min_acceleration[dof] == 0.0 || inp.max_jerk[dof] == 0.0);
                if (has_zero_limits) {
                    if constexpr (throw_error) {
                        throw RuckigError("zero limits conflict in step 1, dof: " + std::to_string(dof) + " input: " + inp.to_string());
                    }
                    return Result::ErrorZeroLimits;

                } else {
                    // Distinguish a refusal the physics forces from an
                    // internal failure: for the third-order velocity
                    // interface, a descent-bound certificate proves that no
                    // limit-respecting trajectory exists, and that answer is
                    // final -- no nudge retry can help it. Anything else keeps
                    // the generic step-1 error (a genuine solver finding).
                    // The certificate reads the input's own endpoints; the
                    // brake prefix may have changed the state step 1 saw.
                    if (inp_per_dof_control_interface[dof] == ControlInterface::Velocity && std::isfinite(inp.max_jerk[dof])) {
                        const double v_min_dof = inp.min_velocity ? inp.min_velocity.value()[dof] : -inp.max_velocity[dof];
                        const double a_min_dof = inp.min_acceleration ? inp.min_acceleration.value()[dof] : -inp.max_acceleration[dof];
                        const infeasibility::Box box {v_min_dof, inp.max_velocity[dof], a_min_dof, inp.max_acceleration[dof]};
                        const auto cert = infeasibility::evaluate_velocity(inp.current_velocity[dof], inp.current_acceleration[dof], inp.target_velocity[dof], inp.target_acceleration[dof], box, inp.max_jerk[dof]);
                        if (cert.kind != infeasibility::Kind::None) {
                            if constexpr (throw_error) {
                                throw RuckigError("no limit-respecting trajectory exists for dof " + std::to_string(dof) + " (" + infeasibility::kind_name(cert.kind) + ": velocity " + std::to_string(cert.bound) + " leaves [" + std::to_string(v_min_dof) + ", " + std::to_string(inp.max_velocity[dof]) + "])");
                            }
                            return Result::ErrorInevitableLimitViolation;
                        }
                    }
                    if constexpr (throw_error) {
                        throw RuckigError("error in step 1, dof: " + std::to_string(dof) + " input: " + inp.to_string());
                    }
                    return Result::ErrorExecutionTimeCalculation;
                }
            }

            traj.independent_min_durations[dof] = blocks[dof].t_min;
            // std::cout << dof << " profile step1: " << blocks[dof].to_string() << std::endl;
        }

        const bool discrete_duration = (inp.duration_discretization == DurationDiscretization::Discrete);
        if (degrees_of_freedom == 1 && !inp.minimum_duration && !discrete_duration) {
            traj.duration = blocks[0].t_min;
            traj.profiles[0][0] = blocks[0].p_min;
            traj.cumulative_times[0] = traj.duration;
            return Result::Working;
        }

        std::optional<size_t> limiting_dof; // The DoF that doesn't need step 2
        const bool found_synchronization = synchronize(inp.minimum_duration, traj.duration, limiting_dof, traj.profiles[0], discrete_duration, delta_time);
        if (!found_synchronization) {
            bool has_zero_limits = false;
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (inp.max_acceleration[dof] == 0.0 || inp_min_acceleration[dof] == 0.0 || inp.max_jerk[dof] == 0.0) {
                    has_zero_limits = true;
                    break;
                }
            }

            if (has_zero_limits) {
                if constexpr (throw_error) {
                    throw RuckigError("zero limits conflict with other degrees of freedom in time synchronization " + std::to_string(traj.duration));
                }
                return Result::ErrorZeroLimits;

            } else {
                if constexpr (throw_error) {
                    throw RuckigError("error in time synchronization: " + std::to_string(traj.duration));
                }
                return Result::ErrorSynchronizationCalculation;
            }
        }

        // None Synchronization
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            if (inp.enabled[dof] && inp_per_dof_synchronization[dof] == Synchronization::None) {
                traj.profiles[0][dof] = blocks[dof].p_min;
                if (blocks[dof].t_min > traj.duration) {
                    traj.duration = blocks[dof].t_min;
                    limiting_dof = dof;
                }
            }
        }
        traj.cumulative_times[0] = traj.duration;

        if constexpr (return_error_at_maximal_duration) {
            if (traj.duration > 7.6e3) {
                return Result::ErrorTrajectoryDuration;
            }
        }

        if (traj.duration == 0.0) {
            // Copy all profiles for end state. Disabled DoFs never ran Step 1
            // (their blocks are unset); keep the held current-state profile
            // assigned above instead of copying indeterminate data.
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (!inp.enabled[dof]) {
                    continue;
                }
                traj.profiles[0][dof] = blocks[dof].p_min;
            }
            return Result::Working;
        }

        if (!discrete_duration && std::all_of(inp_per_dof_synchronization.begin(), inp_per_dof_synchronization.end(), [](Synchronization s){ return s == Synchronization::None; })) {
            return Result::Working;
        }

        // Phase Synchronization
        if (limiting_dof && std::any_of(inp_per_dof_synchronization.begin(), inp_per_dof_synchronization.end(), [](Synchronization s){ return s == Synchronization::Phase; })) {
            // Phase synchronization scales one limiting profile
            // proportionally onto the others. A DoF that first has to brake
            // back into the limits box runs on its own time schedule, which
            // breaks the proportional (straight-line) contract. Refuse the
            // combination explicitly instead of emitting motion that is
            // neither phase-synchronized nor valid.
            bool any_participating_brake {false};
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (inp_enabled[dof] && inp_per_dof_synchronization[dof] == Synchronization::Phase && traj.profiles[0][dof].brake.duration > 0.0) {
                    any_participating_brake = true;
                    break;
                }
            }
            if (any_participating_brake) {
                if constexpr (throw_error) {
                    throw RuckigError("phase synchronization with a brake trajectory cannot preserve the straight-line contract.");
                }
                return Result::ErrorSynchronizationCalculation;
            }

            const Profile& p_limiting = traj.profiles[0][limiting_dof.value()];
            if (is_input_collinear(inp, p_limiting.direction, limiting_dof.value())) {
                bool found_time_synchronization {true};
                for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                    if (!inp.enabled[dof] || dof == limiting_dof || inp_per_dof_synchronization[dof] != Synchronization::Phase) {
                        continue;
                    }

                    Profile& p = traj.profiles[0][dof];
                    const double t_profile = traj.duration - p.brake.duration - p.accel.duration;

                    p.t = p_limiting.t; // Copy timing information from limiting DoF
                    p.control_signs = p_limiting.control_signs;

                    // Profile::ReachedLimits::NONE is a small hack, as there is no specialization for that in the check function
                    switch (inp_per_dof_control_interface[dof]) {
                        case ControlInterface::Position: {
                            switch (p.control_signs) {
                                case Profile::ControlSigns::UDDU: {
                                    if (!std::isinf(inp.max_jerk[dof])) {
                                        found_time_synchronization &= p.check_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(t_profile, new_phase_control[dof], eff_max_velocity[dof], eff_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]);
                                    } else if (!std::isinf(inp.max_acceleration[dof])) {
                                        found_time_synchronization &= p.check_for_second_order_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(t_profile, new_phase_control[dof], -new_phase_control[dof], eff_max_velocity[dof], eff_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof]);
                                    } else {
                                        found_time_synchronization &= p.check_for_first_order_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(t_profile, new_phase_control[dof], eff_max_velocity[dof], eff_min_velocity[dof]);
                                    }
                                } break;
                                case Profile::ControlSigns::UDUD: {
                                    if (!std::isinf(inp.max_jerk[dof])) {
                                        found_time_synchronization &= p.check_with_timing<Profile::ControlSigns::UDUD, Profile::ReachedLimits::NONE>(t_profile, new_phase_control[dof], eff_max_velocity[dof], eff_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]);
                                    } else {
                                        found_time_synchronization &= p.check_for_second_order_with_timing<Profile::ControlSigns::UDUD, Profile::ReachedLimits::NONE>(t_profile, new_phase_control[dof], -new_phase_control[dof], eff_max_velocity[dof], eff_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof]);
                                    }
                                } break;
                            }
                        } break;
                        case ControlInterface::Velocity: {
                            switch (p.control_signs) {
                                case Profile::ControlSigns::UDDU: {
                                    if (!std::isinf(inp.max_jerk[dof])) {
                                        found_time_synchronization &= p.check_for_velocity_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(t_profile, new_phase_control[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof], eff_max_velocity[dof], eff_min_velocity[dof]);
                                    } else {
                                        found_time_synchronization &= p.check_for_second_order_velocity_with_timing<Profile::ControlSigns::UDDU, Profile::ReachedLimits::NONE>(t_profile, new_phase_control[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], eff_max_velocity[dof], eff_min_velocity[dof]);
                                    }
                                } break;
                                case Profile::ControlSigns::UDUD: {
                                    if (!std::isinf(inp.max_jerk[dof])) {
                                        found_time_synchronization &= p.check_for_velocity_with_timing<Profile::ControlSigns::UDUD, Profile::ReachedLimits::NONE>(t_profile, new_phase_control[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof], eff_max_velocity[dof], eff_min_velocity[dof]);
                                    } else {
                                        found_time_synchronization &= p.check_for_second_order_velocity_with_timing<Profile::ControlSigns::UDUD, Profile::ReachedLimits::NONE>(t_profile, new_phase_control[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], eff_max_velocity[dof], eff_min_velocity[dof]);
                                    }
                                } break;
                            }
                        } break;
                    }

                    // Same pin as in step 1: the phase-scaled velocity
                    // profile's endpoint must be what get_position_extrema()
                    // reports.
                    if (inp_per_dof_control_interface[dof] == ControlInterface::Velocity) {
                        p.pf = p.p.back();
                    }

                    p.limits = p_limiting.limits; // After check method call to set correct limits
                }

                if (found_time_synchronization && std::all_of(inp_per_dof_synchronization.begin(), inp_per_dof_synchronization.end(), [](Synchronization s){ return s == Synchronization::Phase || s == Synchronization::None; })) {
                    return Result::Working;
                }
            }
        }

        // Time Synchronization
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            const bool skip_synchronization = (dof == limiting_dof || inp_per_dof_synchronization[dof] == Synchronization::None) && !discrete_duration;
            if (!inp.enabled[dof] || skip_synchronization) {
                continue;
            }

            Profile& p = traj.profiles[0][dof];
            const double t_profile = traj.duration - p.brake.duration - p.accel.duration;

            if (inp_per_dof_synchronization[dof] == Synchronization::TimeIfNecessary && std::abs(inp.target_velocity[dof]) < eps && std::abs(inp.target_acceleration[dof]) < eps) {
                p = blocks[dof].p_min;
                continue;
            }

            // Check if the final time corresponds to an extremal profile calculated in step 1
            if (is_extremal_duration(t_profile, blocks[dof].t_min)) {
                p = blocks[dof].p_min;
                continue;
            } else if (blocks[dof].a && is_extremal_duration(t_profile, blocks[dof].a->right)) {
                p = blocks[dof].a->profile;
                continue;
            } else if (blocks[dof].b && is_extremal_duration(t_profile, blocks[dof].b->right)) {
                p = blocks[dof].b->profile;
                continue;
            }

            bool found_time_synchronization {false};
            switch (inp_per_dof_control_interface[dof]) {
                case ControlInterface::Position: {
                    if (!std::isinf(inp.max_jerk[dof])) {
                        PositionThirdOrderStep2 step2 {t_profile, p.p[0], p.v[0], p.a[0], p.pf, p.vf, p.af, eff_max_velocity[dof], eff_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]};
                        found_time_synchronization = step2.get_profile(p);
                    } else if (!std::isinf(inp.max_acceleration[dof])) {
                        PositionSecondOrderStep2 step2 {t_profile, p.p[0], p.v[0], p.pf, p.vf, eff_max_velocity[dof], eff_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof]};
                        found_time_synchronization = step2.get_profile(p);
                    } else {
                        PositionFirstOrderStep2 step2 {t_profile, p.p[0], p.pf, eff_max_velocity[dof], eff_min_velocity[dof]};
                        found_time_synchronization = step2.get_profile(p);
                    }
                } break;
                case ControlInterface::Velocity: {
                    if (!std::isinf(inp.max_jerk[dof])) {
                        VelocityThirdOrderStep2 step2 {t_profile, p.v[0], p.a[0], p.vf, p.af, eff_max_velocity[dof], eff_min_velocity[dof], inp.max_acceleration[dof], inp_min_acceleration[dof], inp.max_jerk[dof]};
                        found_time_synchronization = step2.get_profile(p);
                    } else {
                        VelocitySecondOrderStep2 step2 {t_profile, p.v[0], p.vf, inp.max_acceleration[dof], inp_min_acceleration[dof], eff_max_velocity[dof], eff_min_velocity[dof]};
                        found_time_synchronization = step2.get_profile(p);
                    }

                    // Same pin as in step 1: the rewritten profile's endpoint
                    // must be what get_position_extrema() reports.
                    p.pf = p.p.back();
                } break;
            }
            if (!found_time_synchronization) {
                if constexpr (throw_error) {
                    throw RuckigError("error in step 2 in dof: " + std::to_string(dof) + " for t sync: " + std::to_string(traj.duration) + " input: " + inp.to_string());
                }
                return Result::ErrorSynchronizationCalculation;
            }
            // std::cout << dof << " profile step2: " << p.to_string() << std::endl;
        }


        // Post-solve verification for extreme per-DoF limit ratios: when one
        // DoF's velocity or jerk budget is more than ~20x tighter than the
        // others, the synchronization can emit plans that ride far outside
        // the tight DoF's limits. Never hand such a plan to the user --
        // report the calculation failure instead.
        {
            double v_max_all = 0.0, v_min_mag = std::numeric_limits<double>::infinity();
            double j_max_all = 0.0, j_min_mag = std::numeric_limits<double>::infinity();
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (!inp_enabled[dof]) {
                    continue;
                }
                v_max_all = std::max(v_max_all, inp.max_velocity[dof]);
                v_min_mag = std::min(v_min_mag, inp.max_velocity[dof]);
                j_max_all = std::max(j_max_all, inp.max_jerk[dof]);
                j_min_mag = std::min(j_min_mag, inp.max_jerk[dof]);
            }

            const bool extreme_ratios = (v_min_mag > 0.0 && v_max_all / v_min_mag > 20.0) || (j_min_mag > 0.0 && j_max_all / j_min_mag > 20.0);
            if (extreme_ratios && traj.duration > 0.0) {
                bool violates {false};
                for (size_t dof = 0; dof < degrees_of_freedom && !violates; ++dof) {
                    if (!inp_enabled[dof]) {
                        continue;
                    }
                    // Only a DoF whose own budget is (near-)tightest can be
                    // ridden outside its limits by this failure mode; DoFs
                    // with comfortable limits get the same answer from their
                    // own profile checks, so skip the sampling for them.
                    if (inp.max_velocity[dof] > 2.0 * v_min_mag && inp.max_jerk[dof] > 2.0 * j_min_mag) {
                        continue;
                    }
                    // An excursion the DoF's own boundary states force is not
                    // something synchronization did, and refusing it reports the
                    // library for obeying physics. Solve such a DoF entirely on
                    // its own, with no second DoF and no jerk ratio, and the
                    // same excursion appears -- so this test, which only looks
                    // when the ratios are extreme, would otherwise refuse in
                    // company what it emits without complaint alone.
                    if (excursion_is_inevitable(inp, dof)) {
                        continue;
                    }
                    const Profile& p = traj.profiles[0][dof];
                    const double v_hi = inp.max_velocity[dof] + 1e-9 * std::max(1.0, inp.max_velocity[dof]);
                    const double v_lo = (inp.min_velocity ? inp.min_velocity.value()[dof] : -inp.max_velocity[dof]) - 1e-9 * std::max(1.0, inp.max_velocity[dof]);
                    const double a_hi = inp.max_acceleration[dof] + 1e-9 * std::max(1.0, inp.max_acceleration[dof]);
                    const double a_lo = (inp.min_acceleration ? inp.min_acceleration.value()[dof] : -inp.max_acceleration[dof]) - 1e-9 * std::max(1.0, inp.max_acceleration[dof]);
                    for (size_t i = 0; i < 7 && !violates; ++i) {
                        if (p.t[i] <= 0.0) {
                            continue;
                        }
                        for (size_t k = 1; k <= 16; ++k) {
                            const double tau = p.t[i] * static_cast<double>(k) / 16.0;
                            const auto [pv, vv, av] = integrate(tau, p.p[i], p.v[i], p.a[i], p.j[i]);
                            (void)pv;
                            if (vv > v_hi || vv < v_lo || av > a_hi || av < a_lo) {
                                violates = true;
                                break;
                            }
                        }
                    }
                }

                if (violates) {
                    if constexpr (throw_error) {
                        throw RuckigError("synchronized plan violates the per-DoF limits under extreme limit ratios.");
                    }
                    return Result::ErrorExecutionTimeCalculation;
                }
            }
        }

        return Result::Working;
    }

    //! Calculate the time-optimal waypoint-based trajectory
    //!
    //! Inputs that sit exactly on a solver knife-edge (e.g. states sampled
    //! from a previous trajectory whose acceleration plateau ends at the
    //! sample point) can fail Step 1/Step 2 by pure floating-point
    //! degeneracy while infinitesimally perturbed neighbors solve. Retry
    //! once with the start state nudged a few ULPs toward the box center;
    //! deterministic and bounded to one extra solve on the failure path.
    template<bool throw_error>
    Result calculate(const InputParameter<DOFs, CustomVector>& inp, Trajectory<DOFs, CustomVector>& traj, double delta_time, bool& was_interrupted) {
        // Closed-form infeasibility certificate, checked before any solve:
        // for the position interface the trajectory ends exactly at the
        // user's (pf, vf, af), so if that state cannot come to rest inside
        // the limits no repair knob can ever help -- every profile of every
        // duration violates. Refusing here removes exactly the inputs on
        // which the bounded searches below would burn their full budget for
        // nothing.
        //
        // Deliberately NOT mirrored for the start state: demanding that the
        // start can come to a full stop (v = 0 and a = 0) inside the limits is
        // stricter than physical feasibility -- a plan may brake maximally,
        // dip toward the wall, and come back without its acceleration ever
        // vanishing there -- and refused feasible plans that way. The start
        // state is instead handled by the enforcement machinery: a brake
        // trajectory aware of the limits, the step-1 velocity-box search, and
        // the final gate with the end-state stop margin below.
        bool limits_active {false};
        for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
            limits_active |= std::isfinite(inp.max_position[dof]) || std::isfinite(inp.min_position[dof]);
        }
        if (limits_active) {
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (!inp.enabled[dof] || (inp.per_dof_control_interface ? inp.per_dof_control_interface.value()[dof] : inp.control_interface) != ControlInterface::Position) {
                    continue;
                }

                const double p_max = inp.max_position[dof];
                const double p_min = inp.min_position[dof];
                const double j_max = inp.max_jerk[dof];
                const double a_max = inp.max_acceleration[dof];
                const double a_min = inp.min_acceleration ? inp.min_acceleration.value()[dof] : -inp.max_acceleration[dof];
                const auto stop_up = [&](double v, double a) {
                    return !std::isinf(j_max) ? stop_distance_third_order(v, a, a_min, j_max) : stop_distance_second_order(v, a_min);
                };
                const auto stop_down = [&](double v, double a) {
                    return !std::isinf(j_max) ? stop_distance_third_order(-v, -a, a_max, j_max) : stop_distance_second_order(-v, a_max);
                };

                const double pf = inp.target_position[dof];
                if (pf + stop_up(inp.target_velocity[dof], inp.target_acceleration[dof]) > p_max + position_limit_tolerance(p_max)
                    || pf - stop_down(inp.target_velocity[dof], inp.target_acceleration[dof]) < p_min - position_limit_tolerance(p_min)) {
                    if constexpr (throw_error) {
                        throw RuckigError("target state of DoF " + std::to_string(dof) + " cannot come to rest inside the position limits, input: " + inp.to_string());
                    }
                    return Result::ErrorPositionalLimits;
                }
            }
        }

        // A synchronized plan whose per-DoF repair fails at the fixed
        // t_sync may still be servable at a longer duration: tightening the
        // offending DoF's velocity box raises its honest minimum duration.
        // One bounded resynchronization attempt covers that class; states
        // whose excursion floor is duration-independent fail again and are
        // reported, which is correct.
        Result result {Result::Working};
        constexpr size_t MAX_RESYNC_RETRIES {1};
        // The retry tightens the offending DoF's own kinematic box in an
        // input copy -- the same channel as the degeneracy retry below --
        // because calculate_attempt re-derives its effective box from the
        // input on every solve.
        std::optional<InputParameter<DOFs, CustomVector>> resync_inp;
        const InputParameter<DOFs, CustomVector>* active_inp = &inp;
        for (size_t attempt = 0; attempt <= MAX_RESYNC_RETRIES; ++attempt) {
            result = calculate_attempt<throw_error>(*active_inp, traj, delta_time, was_interrupted);
            if (attempt == 0 && !was_interrupted && (result == Result::ErrorExecutionTimeCalculation || result == Result::ErrorSynchronizationCalculation)) {
                auto inp_retry = inp;
                for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                    if (!inp_retry.enabled[dof]) {
                        continue;
                    }
                    const double v_min = inp_retry.min_velocity ? inp_retry.min_velocity.value()[dof] : -inp_retry.max_velocity[dof];
                    const double a_min = inp_retry.min_acceleration ? inp_retry.min_acceleration.value()[dof] : -inp_retry.max_acceleration[dof];
                    const double step_v = 8.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(inp_retry.current_velocity[dof]));
                    const double step_a = 8.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(inp_retry.current_acceleration[dof]));
                    const double v_center = 0.5 * (inp_retry.max_velocity[dof] + v_min);
                    const double a_center = 0.5 * (inp_retry.max_acceleration[dof] + a_min);
                    inp_retry.current_velocity[dof] += std::clamp(v_center - inp_retry.current_velocity[dof], -step_v, step_v);
                    inp_retry.current_acceleration[dof] += std::clamp(a_center - inp_retry.current_acceleration[dof], -step_a, step_a);

                    // Target states on a family-selection boundary (e.g. target
                    // acceleration exactly at a profile switch) degenerate the
                    // same way; nudge them by the same infinitesimal amount.
                    const double vf_center = 0.5 * (inp_retry.max_velocity[dof] + v_min);
                    const double af_center = 0.5 * (inp_retry.max_acceleration[dof] + a_min);
                    inp_retry.target_velocity[dof] += std::clamp(vf_center - inp_retry.target_velocity[dof], -step_v, step_v);
                    inp_retry.target_acceleration[dof] += std::clamp(af_center - inp_retry.target_acceleration[dof], -step_a, step_a);
                }
                result = calculate_attempt<throw_error>(inp_retry, traj, delta_time, was_interrupted);
            }

            if (result != Result::Working || !limits_active) {
                break;
            }

            // Final position-limit gate: the synchronization may hand back a
            // profile that leaves the workspace even though every Step-1
            // block was compliant. Try a fixed-duration per-DoF repair, then
            // one resynchronization with a tightened velocity box.
            bool gate_failed {false};
            size_t failed_dof {0};
            for (size_t dof = 0; dof < degrees_of_freedom; ++dof) {
                if (!inp.enabled[dof]) {
                    continue;
                }

                const auto [up, down] = profile_position_violations(dof, inp, traj.profiles[0][dof]);
                if (!up && !down) {
                    continue;
                }

                Profile repaired = traj.profiles[0][dof];
                if (repair_profile_step2(dof, inp, traj.duration, repaired)) {
                    traj.profiles[0][dof] = repaired;
                    continue;
                }

                gate_failed = true;
                failed_dof = dof;
                break;
            }

            if (!gate_failed) {
                return Result::Working;
            }
            if (attempt < MAX_RESYNC_RETRIES && inp_per_dof_control_interface[failed_dof] == ControlInterface::Position) {
                if (!resync_inp) {
                    resync_inp = inp;
                }
                // Halving the velocity box raises this DoF's honest minimum
                // duration, so synchronize must pick a longer -- and for the
                // tightened DoF compliant -- shared duration.
                resync_inp.value().max_velocity[failed_dof] *= 0.5;
                if (resync_inp.value().min_velocity) {
                    resync_inp.value().min_velocity.value()[failed_dof] *= 0.5;
                }
                active_inp = &resync_inp.value();
                continue;
            }

            if constexpr (throw_error) {
                throw RuckigError("trajectory of DoF " + std::to_string(failed_dof) + " exceeds position limits, input: " + inp.to_string());
            }
            return Result::ErrorPositionalLimits;
        }
        return result;
    }
    //! Continue the trajectory calculation
    //!
    //! The state-to-state solve is atomic: it either completes in one pass
    //! (microseconds, no interruption points) or fails outright, so there is
    //! never a partial state to resume. "Continuing" is therefore exactly
    //! recompleting the calculation deterministically for this input; kept
    //! for interface parity with the waypoint backend.
    template<bool throw_error>
    Result continue_calculation(const InputParameter<DOFs, CustomVector>& inp, Trajectory<DOFs, CustomVector>& traj, double delta_time, bool& was_interrupted) {
        bool unused {false};
        return calculate<throw_error>(inp, traj, delta_time, unused);
    }

};

} // namespace ruckig

