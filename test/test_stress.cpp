// Randomized stress test for numerical stability.
//
// Samples state-to-state problems with limits drawn log-uniformly across many
// orders of magnitude, so that every decade is equally represented and the
// three limits routinely stand in extreme ratios to one another. Every
// trajectory is then validated independently of the solver's own accept/reject
// decision.
//
// Two properties are asserted, and they are of different kinds:
//
//   * Hard invariants -- a trajectory that Ruckig returns must reach its target
//     and respect its limits. These must hold exactly, on every platform.
//
//   * The share of valid inputs Ruckig declines to solve. This is reported
//     rather than asserted at a tight threshold, because it depends on the last
//     bits of floating-point results and so on the compiler and the host. Only
//     a loose ceiling is enforced, to catch a wholesale regression.
//
//     Inputs whose velocity limit no trajectory can respect are counted apart
//     from that share. An acceleration can only be brought to zero at the jerk
//     limit, and the velocity moves while it is: some sampled states therefore
//     overshoot the limit no matter what the solver does, so declining them is
//     a correct answer. Counting them as failures hid what the solver was
//     actually doing -- they are every decline these sets have left.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include <ruckig/ruckig.hpp>


using namespace ruckig;


namespace {

//! Outcome counters for one sampled set of problems.
struct Report {
    long considered {0};   //!< inputs Ruckig accepts as valid and can represent
    long declined {0};     //!< valid inputs for which no trajectory was found
    long threw {0};
    long missed_target {0};
    long broke_limits {0};
    long not_finite {0};
    long limit_unreachable {0};  //!< declined, with a velocity limit no trajectory can respect
    long too_short {0};    //!< a requested minimum duration was not honoured

    double worst_position {0.0};
    double worst_velocity {0.0};
    double worst_acceleration {0.0};
};


//! Sampler for limits and states. Limits are log-uniform so that the ratios
//! between them span the whole range, which is where the closed-form profile
//! equations are worst conditioned.
class Sampler {
    std::mt19937 gen;
    std::normal_distribution<double> normal {0.0, 1.0};

public:
    explicit Sampler(uint32_t seed): gen(seed) { }

    double log_uniform(double lo, double hi) {
        std::uniform_real_distribution<double> dist {std::log(lo), std::log(hi)};
        return std::exp(dist(gen));
    }

    double uniform(double lo, double hi) {
        std::uniform_real_distribution<double> dist {lo, hi};
        return dist(gen);
    }

    //! A state value at a given fraction of a limit, never beyond `cap` of it,
    //! so that the target state stays inside the limits and the input is valid.
    double fraction_of(double limit, double cap = 0.95) {
        return limit * std::clamp(0.4 * normal(gen), -cap, cap);
    }

    double gaussian(double scale) {
        return scale * normal(gen);
    }
};


//! Jerk is bounded, so an initial acceleration can only be brought to zero over
//! |a0|/jmax seconds, during which the velocity changes by a further
//! sign(a0)*a0^2/(2*jmax) whatever the solver does. This is where that leaves
//! the velocity, and no trajectory from (v0, a0) stops short of it.
double unavoidable_velocity(double v0, double a0, double jmax) {
    return v0 + std::copysign(a0 * a0 / (2 * jmax), a0);
}


//! Is the velocity limit one that can be respected at all from this state? If
//! not, an excursion past it is not a defect.
bool velocity_limit_is_reachable(double v0, double a0, double vmax, double jmax) {
    return std::abs(v0) <= vmax && std::abs(unavoidable_velocity(v0, a0, jmax)) <= vmax;
}


//! Is this an input for which no trajectory respects the velocity limit?
//!
//! Declining such an input is a correct answer. Ruckig also sometimes returns a
//! braking trajectory for one instead, its brake phases being exempt from the
//! velocity check by design, and which of the two it does turns on the last bits
//! of the profile equations. Either way it is not a numerical failure, which is
//! what the declined figure is meant to track.
template<size_t DOFs>
bool velocity_limit_unreachable(const InputParameter<DOFs>& input) {
    if (input.control_interface != ControlInterface::Position) {
        return false;   // the velocity interface has no velocity limit to break
    }
    for (size_t dof = 0; dof < DOFs; ++dof) {
        const double jmax = input.max_jerk[dof];
        if (jmax <= 0.0 || std::isinf(jmax)) {
            continue;
        }
        const double reached = unavoidable_velocity(input.current_velocity[dof],
                                                    input.current_acceleration[dof], jmax);
        const double vmax = input.max_velocity[dof];
        const double vmin = input.min_velocity ? input.min_velocity.value()[dof] : -vmax;
        if (reached > vmax || reached < vmin) {
            return true;
        }
    }
    return false;
}


//! Validate one trajectory against the problem it was asked to solve.
template<size_t DOFs>
void validate(const InputParameter<DOFs>& input, const Trajectory<DOFs>& trajectory, Report& report) {
    const double duration = trajectory.get_duration();
    if (!std::isfinite(duration) || duration < 0.0) {
        report.not_finite++;
        return;
    }

    if (input.minimum_duration) {
        const double requested = *input.minimum_duration;
        if (requested - duration > 1e-9 * std::max(1.0, requested)) {
            report.too_short++;
        }
    }

    // Sample the trajectory. The traversed position range is the scale against
    // which the end-position error has to be judged: the profile accumulates
    // its end position as a sum of increments spanning that range, so the
    // floating-point error is proportional to it, and not to the endpoint value
    // -- which may be arbitrarily close to zero after a huge excursion.
    constexpr int samples = 512;
    std::array<double, DOFs> lowest, highest;
    lowest.fill(std::numeric_limits<double>::infinity());
    highest.fill(-std::numeric_limits<double>::infinity());
    std::array<double, DOFs> velocity_over {}, acceleration_over {}, jerk_over {};
    velocity_over.fill(0.0);
    acceleration_over.fill(0.0);
    jerk_over.fill(0.0);

    for (int i = 0; i <= samples; ++i) {
        StandardVector<double, DOFs> position {}, velocity {}, acceleration {}, jerk {};
        size_t section {0};
        trajectory.at_time(duration * i / samples, position, velocity, acceleration, jerk, section);

        for (size_t dof = 0; dof < DOFs; ++dof) {
            if (!std::isfinite(position[dof]) || !std::isfinite(velocity[dof])
                || !std::isfinite(acceleration[dof]) || !std::isfinite(jerk[dof])) {
                report.not_finite++;
                return;
            }
            lowest[dof] = std::min(lowest[dof], position[dof]);
            highest[dof] = std::max(highest[dof], position[dof]);
            velocity_over[dof] = std::max(velocity_over[dof],
                (std::abs(velocity[dof]) - input.max_velocity[dof]) / input.max_velocity[dof]);
            acceleration_over[dof] = std::max(acceleration_over[dof],
                (std::abs(acceleration[dof]) - input.max_acceleration[dof]) / input.max_acceleration[dof]);
            jerk_over[dof] = std::max(jerk_over[dof],
                (std::abs(jerk[dof]) - input.max_jerk[dof]) / input.max_jerk[dof]);
        }
    }

    StandardVector<double, DOFs> p_end {}, v_end {}, a_end {};
    trajectory.at_time(duration, p_end, v_end, a_end);

    bool target_missed = false, limits_broken = false;
    for (size_t dof = 0; dof < DOFs; ++dof) {
        const double p_scale = std::max({highest[dof] - lowest[dof],
                                         std::abs(input.target_position[dof]),
                                         std::abs(input.current_position[dof]), 1.0});
        const double ep = std::abs(p_end[dof] - input.target_position[dof]) / p_scale;
        const double ev = std::abs(v_end[dof] - input.target_velocity[dof]) / std::max(1.0, input.max_velocity[dof]);
        const double ea = std::abs(a_end[dof] - input.target_acceleration[dof]) / std::max(1.0, input.max_acceleration[dof]);

        report.worst_position = std::max(report.worst_position, ep);
        report.worst_velocity = std::max(report.worst_velocity, ev);
        report.worst_acceleration = std::max(report.worst_acceleration, ea);
        if (ep > 1e-6 || ev > 1e-6 || ea > 1e-6) {
            target_missed = true;
        }

        const bool check_velocity = velocity_limit_is_reachable(
            input.current_velocity[dof], input.current_acceleration[dof],
            input.max_velocity[dof], input.max_jerk[dof]);
        const bool check_acceleration = std::abs(input.current_acceleration[dof]) <= input.max_acceleration[dof];
        if ((check_velocity && velocity_over[dof] > 1e-6)
            || (check_acceleration && acceleration_over[dof] > 1e-6)
            || jerk_over[dof] > 1e-6) {
            limits_broken = true;
        }
    }
    if (target_missed) {
        report.missed_target++;
    }
    if (limits_broken) {
        report.broke_limits++;
    }
}


//! Solve one problem and fold the outcome into `report`.
template<size_t DOFs>
void solve_and_validate(const InputParameter<DOFs>& input, Report& report) {
    Ruckig<DOFs> otg;
    Trajectory<DOFs> trajectory;

    // Only judge the solver on inputs it accepts as valid in the first place.
    if (!otg.template validate_input<false>(input, false, true)) {
        return;
    }

    Result result;
    try {
        result = otg.calculate(input, trajectory);
    } catch (const std::exception&) {
        report.considered++;
        report.threw++;
        return;
    }

    // A duration beyond the numerical range of the algorithm is a documented
    // outcome, and these samplers can ask for trajectories lasting 1e8 s.
    if (result == Result::ErrorTrajectoryDuration) {
        return;
    }

    report.considered++;
    if (result < 0) {
        if (velocity_limit_unreachable<DOFs>(input)) {
            report.limit_unreachable++;
        } else {
            report.declined++;
        }
        return;
    }

    validate<DOFs>(input, trajectory, report);
}


void describe(const char* name, const Report& report) {
    std::printf("  %-22s considered=%-8ld declined=%-6ld (%.3f%%)  limit-unreachable=%-6ld  worst rel err: p=%.2e v=%.2e a=%.2e\n",
                name, report.considered, report.declined,
                report.considered > 0 ? 100.0 * report.declined / report.considered : 0.0,
                report.limit_unreachable,
                report.worst_position, report.worst_velocity, report.worst_acceleration);
}


//! Assert the invariants that must hold on every platform, and report the rest.
void check_report(const char* name, const Report& report, double declined_ceiling) {
    CAPTURE( std::string(name) );
    describe(name, report);

    // A returned trajectory must be usable. These are not tolerances that can
    // drift with the compiler -- they either hold or the solver is wrong.
    CHECK( report.threw == 0 );
    CHECK( report.not_finite == 0 );
    CHECK( report.missed_target == 0 );
    CHECK( report.broke_limits == 0 );
    CHECK( report.too_short == 0 );

    REQUIRE( report.considered > 0 );
    // Loose ceiling: enough to catch a wholesale regression, not so tight that
    // a different compiler trips it.
    CHECK( double(report.declined) / report.considered <= declined_ceiling );
}


constexpr long default_samples {20000};

long sample_count() {
    if (const char* env = std::getenv("RUCKIG_STRESS_SAMPLES")) {
        const long n = std::atol(env);
        if (n > 0) {
            return n;
        }
    }
    return default_samples;
}

} // namespace


TEST_CASE("stress-single-dof") {
    const long n = sample_count();
    Sampler sampler {42};

    SUBCASE("limits spanning seven decades") {
        Report report;
        for (long i = 0; i < n; ++i) {
            InputParameter<1> input;
            const double vmax = sampler.log_uniform(1e-3, 1e4);
            const double amax = sampler.log_uniform(1e-3, 1e5);
            const double jmax = sampler.log_uniform(1e-3, 1e7);
            const double p_scale = vmax * vmax / amax;
            input.max_velocity = {vmax};
            input.max_acceleration = {amax};
            input.max_jerk = {jmax};
            input.current_position = {sampler.gaussian(p_scale)};
            input.target_position = {sampler.gaussian(p_scale)};
            input.current_velocity = {sampler.fraction_of(vmax)};
            input.target_velocity = {sampler.fraction_of(vmax)};
            input.current_acceleration = {sampler.fraction_of(amax)};
            input.target_acceleration = {sampler.fraction_of(amax)};
            solve_and_validate<1>(input, report);
        }
        check_report("wide-range", report, 0.002);
    }

    SUBCASE("jerk far larger than the other limits") {
        Report report;
        for (long i = 0; i < n; ++i) {
            InputParameter<1> input;
            const double vmax = sampler.log_uniform(0.01, 1.0);
            const double amax = sampler.log_uniform(1.0, 10.0);
            const double jmax = sampler.log_uniform(1e2, 1e6);
            const double p_scale = vmax * vmax / amax;
            input.max_velocity = {vmax};
            input.max_acceleration = {amax};
            input.max_jerk = {jmax};
            input.current_position = {sampler.gaussian(p_scale)};
            input.target_position = {sampler.gaussian(p_scale)};
            input.current_velocity = {sampler.fraction_of(vmax)};
            input.target_velocity = {sampler.fraction_of(vmax)};
            input.current_acceleration = {sampler.fraction_of(amax)};
            input.target_acceleration = {sampler.fraction_of(amax)};
            solve_and_validate<1>(input, report);
        }
        check_report("high-jerk", report, 0.002);
    }

    SUBCASE("displacements below one jerk phase") {
        Report report;
        for (long i = 0; i < n; ++i) {
            InputParameter<1> input;
            input.max_velocity = {sampler.log_uniform(0.01, 10.0)};
            input.max_acceleration = {sampler.log_uniform(0.1, 100.0)};
            input.max_jerk = {sampler.log_uniform(1.0, 1e5)};
            const double p0 = sampler.gaussian(1.0);
            input.current_position = {p0};
            input.target_position = {p0 + std::copysign(sampler.log_uniform(1e-12, 1e-3), sampler.gaussian(1.0))};
            input.current_velocity = {0.0};
            input.target_velocity = {0.0};
            input.current_acceleration = {0.0};
            input.target_acceleration = {0.0};
            solve_and_validate<1>(input, report);
        }
        check_report("tiny-displacement", report, 0.002);
    }

    SUBCASE("states sitting exactly on a limit") {
        Report report;
        for (long i = 0; i < n; ++i) {
            InputParameter<1> input;
            const double vmax = sampler.log_uniform(0.1, 100.0);
            const double amax = sampler.log_uniform(0.1, 100.0);
            input.max_velocity = {vmax};
            input.max_acceleration = {amax};
            input.max_jerk = {sampler.log_uniform(0.1, 1e4)};
            const double p_scale = vmax * vmax / amax;
            input.current_position = {sampler.gaussian(p_scale)};
            input.target_position = {sampler.gaussian(p_scale)};
            input.current_velocity = {0.0};
            input.target_velocity = {0.0};
            input.current_acceleration = {0.0};
            input.target_acceleration = {0.0};

            const double sign = (sampler.uniform(-1.0, 1.0) > 0) ? 1.0 : -1.0;
            switch (static_cast<int>(sampler.uniform(0.0, 4.0)) % 4) {
                case 0: input.current_velocity = {sign * vmax}; break;
                case 1: input.target_velocity = {sign * vmax}; break;
                case 2: input.current_acceleration = {sign * amax}; break;
                case 3: input.target_acceleration = {sign * amax}; break;
            }
            solve_and_validate<1>(input, report);
        }
        check_report("on-the-limit", report, 0.002);
    }
}


TEST_CASE("stress-synchronization") {
    // A single DoF with no minimum duration never reaches Step 2: there is
    // nothing to synchronize to. These problems are multi-DoF, so all but the
    // slowest DoF has to be stretched to the common duration, and some also
    // request a minimum duration so that every DoF goes through Step 2.
    const long n = sample_count() / 2;
    Sampler sampler {1234};
    constexpr size_t DOFs = 3;

    auto fill_wide = [&](InputParameter<DOFs>& input) {
        for (size_t dof = 0; dof < DOFs; ++dof) {
            const double vmax = sampler.log_uniform(1e-2, 1e3);
            const double amax = sampler.log_uniform(1e-2, 1e4);
            const double jmax = sampler.log_uniform(1e-2, 1e5);
            input.max_velocity[dof] = vmax;
            input.max_acceleration[dof] = amax;
            input.max_jerk[dof] = jmax;
            const double p_scale = vmax * vmax / amax;
            input.current_position[dof] = sampler.gaussian(p_scale);
            input.target_position[dof] = sampler.gaussian(p_scale);
            input.current_velocity[dof] = sampler.fraction_of(vmax);
            input.target_velocity[dof] = sampler.fraction_of(vmax);
            input.current_acceleration[dof] = sampler.fraction_of(amax);
            input.target_acceleration[dof] = sampler.fraction_of(amax);
        }
    };

    SUBCASE("per-dof limits spanning five decades") {
        Report report;
        for (long i = 0; i < n; ++i) {
            InputParameter<DOFs> input;
            fill_wide(input);
            solve_and_validate<DOFs>(input, report);
        }
        check_report("sync-wide", report, 0.002);
    }

    SUBCASE("with a requested minimum duration") {
        Report report;
        for (long i = 0; i < n; ++i) {
            InputParameter<DOFs> input;
            fill_wide(input);
            input.minimum_duration = sampler.log_uniform(1e-2, 1e4);
            solve_and_validate<DOFs>(input, report);
        }
        check_report("sync-minimum-duration", report, 0.002);
    }

    SUBCASE("near-identical dofs") {
        // Every DoF has the same limits and a displacement differing by a few
        // ULP, so the synchronization time lands right on a blocked-interval
        // boundary -- the worst-conditioned choice available.
        Report report;
        for (long i = 0; i < n; ++i) {
            InputParameter<DOFs> input;
            const double vmax = sampler.log_uniform(0.1, 100.0);
            const double amax = sampler.log_uniform(0.1, 100.0);
            const double jmax = sampler.log_uniform(0.1, 1e4);
            double target = vmax * vmax / amax;
            for (size_t dof = 0; dof < DOFs; ++dof) {
                input.max_velocity[dof] = vmax;
                input.max_acceleration[dof] = amax;
                input.max_jerk[dof] = jmax;
                input.current_position[dof] = 0.0;
                input.target_position[dof] = target;
                input.current_velocity[dof] = 0.0;
                input.target_velocity[dof] = 0.0;
                input.current_acceleration[dof] = 0.0;
                input.target_acceleration[dof] = 0.0;
                target = std::nextafter(target, std::numeric_limits<double>::infinity());
            }
            if (sampler.uniform(0.0, 1.0) < 0.5) {
                input.minimum_duration = sampler.log_uniform(1e-2, 1e3);
            }
            solve_and_validate<DOFs>(input, report);
        }
        check_report("sync-degenerate", report, 0.002);
    }
}
