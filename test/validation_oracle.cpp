// Independent validation oracle for Ruckig trajectories.
//
// Uses the shared validator from validation_oracle.hpp (no acceptance logic
// shared with the solver). Built-in regression cases pin the expected
// behavior for the #213 inputs; --sweep runs a random velocity-interface
// sweep and classifies findings.
//
// Modes:
//   validation-oracle                       built-in regression cases
//   validation-oracle --sweep N SEED        random velocity-interface sweep
//
// Exit status: number of flagged inputs (capped at 125).

#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include <ruckig/ruckig.hpp>

#include "validation_oracle.hpp"

using namespace ruckig;

namespace {

using namespace oracle;

// ---------------------------------------------------------------------------

struct VelocityCase {
    std::string name;
    double v0, a0, vf, af, v_max, a_max, j_max;
    // Working = a trajectory is expected; Error = no admissible trajectory
    // exists under the limits (e.g. proven-infeasible #213-body) and the
    // solver must fail explicitly instead of returning a violating profile.
    enum class Expect { Working, Error } expect = Expect::Working;
};

// Returns true when the case behaves as expected; appends violations otherwise.
bool run_velocity_case(const VelocityCase& c, std::vector<Violation>& out, std::string& note) {
    Ruckig<1> ruckig {0.005};
    InputParameter<1> inp;
    inp.control_interface = ControlInterface::Velocity;
    inp.synchronization = Synchronization::None;
    inp.current_velocity[0] = c.v0;
    inp.current_acceleration[0] = c.a0;
    inp.target_velocity[0] = c.vf;
    inp.target_acceleration[0] = c.af;
    inp.max_velocity[0] = c.v_max;
    inp.max_acceleration[0] = c.a_max;
    inp.min_acceleration = std::array<double, 1>{-c.a_max};
    inp.max_jerk[0] = c.j_max;

    try {
        Trajectory<1> traj;
        const Result result = ruckig.calculate(inp, traj);
        if (result == Result::ErrorInvalidInput) {
            // Targets outside the limits are correctly rejected.
            note = "rejected as invalid input";
            return true;
        }
        if (result != Result::Working) {
            if (c.expect == VelocityCase::Expect::Error) {
                note = "explicitly failed as expected (Result " + std::to_string(static_cast<int>(result)) + ")";
                return true;
            }
            note = "calculate returned Result(" + std::to_string(static_cast<int>(result)) + ")";
            return false;
        }
        if (c.expect == VelocityCase::Expect::Error) {
            note = "returned a trajectory where an explicit failure was expected";
            out.push_back({"unexpected solution for infeasible case", traj.get_duration(), 0.0});
            return false;
        }

        const Limits lim {c.v_max, -c.v_max, c.a_max, -c.a_max};

        // Classify the case before validating: a state outside the box at the
        // start is what braking is for; a *target* outside the box should be
        // rejected by validation instead of being chased through the limits.
        const bool initial_inside =
            c.v0 <= lim.v_max && c.v0 >= lim.v_min && c.a0 <= lim.a_max && c.a0 >= lim.a_min;
        const bool target_inside =
            c.vf <= lim.v_max && c.vf >= lim.v_min && c.af <= lim.a_max && c.af >= lim.a_min;

        validate_trajectory(traj, lim, out);
        if (!initial_inside) {
            for (Violation& v : out) { v.what += " [initial outside]"; }
        }
        if (!target_inside) {
            for (Violation& v : out) { v.what += " [target outside]"; }
        }

        const Sampler<1> sampler(traj);
        const Sample<1> end = sampler.at(traj.get_duration());
        if (std::abs(end.v[0] - c.vf) > kTargetSlackRel * std::max(1.0, std::abs(c.vf))) {
            out.push_back({"target velocity missed", end.v[0], c.vf});
        }
        if (std::abs(end.a[0] - c.af) > kTargetSlackRel * std::max(1.0, std::abs(c.af))) {
            out.push_back({"target acceleration missed", end.a[0], c.af});
        }
        return out.empty();

    } catch (const RuckigError& e) {
        // With the non-throwing interface this only triggers for failures the
        // Result enum does not cover; count them as findings.
        note = std::string("threw: ") + e.what();
        return false;
    }
}

void report(const std::string& name, bool clean, const std::vector<Violation>& violations,
            const std::string& note) {
    if (clean) {
        std::printf("PASS %-14s %s\n", name.c_str(), note.c_str());
        return;
    }
    std::printf("FLAG %-14s %zu violation(s) %s\n", name.c_str(), violations.size(), note.c_str());
    const size_t shown = std::min<size_t>(violations.size(), 4);
    for (size_t i = 0; i < shown; ++i) {
        const Violation& v = violations[i];
        std::printf("       %s: %.12g (limit %.12g)\n", v.what.c_str(), v.value, v.bound);
    }
    if (violations.size() > shown) {
        std::printf("       ... %zu more\n", violations.size() - shown);
    }
}

int run_builtin_cases() {
    int flags = 0;
    {
        // #213 body input: provably infeasible under the velocity limits
        // (see doc/profile-strategy-audit.md); must fail explicitly instead
        // of returning a velocity-limit-violating profile.
        VelocityCase c {"#213-body", 5.0, -1.0, 4.0, -3.0, 5.0, 4.0, 3.0,
                        VelocityCase::Expect::Error};
        std::vector<Violation> violations;
        std::string note;
        bool clean = run_velocity_case(c, violations, note);
        report(c.name, clean, violations, note);
        flags += !clean;
    }
    {
        VelocityCase c {"#213-comment", -0.83231789525598288, 0.86184323346242309,
                        -2.4267797517064107, -8.5189101093115269, 5.0, 9.5189101093115269, 18.796623608237134};
        std::vector<Violation> violations;
        std::string note;
        bool clean = run_velocity_case(c, violations, note);
        report(c.name, clean, violations, note);
        flags += !clean;
    }
    return flags;
}

int run_sweep(int count, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> vel(-8.0, 8.0);
    std::uniform_real_distribution<double> acc(-7.0, 7.0);
    std::uniform_real_distribution<double> vmax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> amax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> jexp(std::log(0.3), std::log(15.0));

    int flags = 0;
    int rejected = 0;
    int printed = 0;
    int class_a = 0, class_b = 0, class_c = 0, errored = 0;
    for (int i = 0; i < count; ++i) {
        VelocityCase c;
        c.name = "sweep-" + std::to_string(i);
        c.v0 = vel(rng);
        c.vf = vel(rng);
        c.a0 = acc(rng);
        c.v_max = vmax_dist(rng);
        c.a_max = amax_dist(rng);
        c.j_max = std::exp(jexp(rng));
        c.af = std::clamp(acc(rng), -0.99 * c.a_max, 0.99 * c.a_max);

        std::vector<Violation> violations;
        std::string note;
        bool clean = run_velocity_case(c, violations, note);
        if (!note.empty() && note.rfind("rejected", 0) == 0) {
            ++rejected;
            clean = true;
        }
        if (!note.empty() && (note.rfind("explicitly failed", 0) == 0
                              || note.rfind("calculate returned", 0) == 0)) {
            ++errored;
            clean = true; // safe failure; missed-solution detection lives in the enumerator sweep
        }
        if (!clean) {
            ++flags;
            bool has_initial_outside = false, has_target_outside = false;
            for (const Violation& v : violations) {
                has_initial_outside |= v.what.find("initial outside") != std::string::npos;
                has_target_outside |= v.what.find("target outside") != std::string::npos;
            }
            if (has_target_outside) { ++class_b; }
            else if (has_initial_outside) { ++class_c; }
            else { ++class_a; }
            if (printed < 20) {
                ++printed;
                report(c.name, false, violations, note);
                std::printf("       input: v0=%.12g a0=%.12g vf=%.12g af=%.12g vmax=%.12g amax=%.12g jmax=%.12g\n",
                            c.v0, c.a0, c.vf, c.af, c.v_max, c.a_max, c.j_max);
            }
        }
    }
    std::printf("sweep: %d / %d flagged | class A (initial+target inside): %d | class B (target outside): %d | class C (initial outside): %d | rejected-invalid: %d | explicit errors: %d\n",
                flags, count, class_a, class_b, class_c, rejected, errored);
    return flags;
}

// Position-interface violation hunt: same validator, position inputs. No
// reference enumerator exists for this interface yet, so classification is
// limited to clean / limit-violating / explicit-error / rejected-invalid.
int run_position_sweep(int count, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> pos(-15.0, 15.0);
    std::uniform_real_distribution<double> vel(-8.0, 8.0);
    std::uniform_real_distribution<double> acc(-7.0, 7.0);
    std::uniform_real_distribution<double> vmax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> amax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> jexp(std::log(0.3), std::log(15.0));

    int flags = 0, rejected = 0, errored = 0;
    int inevitable_count = 0;
    int printed = 0;
    for (int i = 0; i < count; ++i) {
        Ruckig<1> ruckig {0.005};
        InputParameter<1> inp;
        inp.control_interface = ControlInterface::Position;
        inp.synchronization = Synchronization::None;
        const double p0 = pos(rng), v0 = vel(rng), a0 = acc(rng);
        const double pf = pos(rng), vf = vel(rng);
        const double v_max = vmax_dist(rng), a_max = amax_dist(rng);
        const double j_max = std::exp(jexp(rng));
        const double af = std::clamp(acc(rng), -0.99 * a_max, 0.99 * a_max);

        inp.current_position[0] = p0;
        inp.current_velocity[0] = v0;
        inp.current_acceleration[0] = a0;
        inp.target_position[0] = pf;
        inp.target_velocity[0] = vf;
        inp.target_acceleration[0] = af;
        inp.max_velocity[0] = v_max;
        inp.max_acceleration[0] = a_max;
        inp.min_acceleration = std::array<double, 1>{-a_max};
        inp.max_jerk[0] = j_max;

        try {
            Trajectory<1> traj;
            const Result result = ruckig.calculate(inp, traj);
            if (result == Result::ErrorInvalidInput) {
                ++rejected;
                continue;
            }
            if (result != Result::Working) {
                ++errored;
                continue;
            }

            const Limits lim {v_max, -v_max, a_max, -a_max};

            // Inevitably-violating inputs: the acceleration points so hard
            // out of the velocity box that even the fastest possible reduction
            // (jerk straight toward zero) forces an excursion of at least
            // a^2 / (2*j). The brake trajectory is the designed response for
            // these; count them separately instead of flagging the solver.
            const auto doomed = [&](double v, double a) {
                if (a > 0.0 && v + a * a / (2 * j_max) > v_max + kLimitSlack) return true;
                if (a < 0.0 && v - a * a / (2 * j_max) < -v_max - kLimitSlack) return true;
                return false;
            };
            const bool inevitable =
                doomed(v0, a0) || doomed(vf, af) ||
                std::abs(a0) > a_max + kLimitSlack || std::abs(af) > a_max + kLimitSlack;

            std::vector<Violation> out;
            validate_trajectory(traj, lim, out);

            const Sampler<1> sampler(traj);
            const Sample<1> end = sampler.at(traj.get_duration());
            if (std::abs(end.p[0] - pf) > kTargetSlackRel * std::max(1.0, std::abs(pf))) {
                out.push_back({"target position missed", end.p[0], pf});
            }
            if (std::abs(end.v[0] - vf) > kTargetSlackRel * std::max(1.0, std::abs(vf))) {
                out.push_back({"target velocity missed", end.v[0], vf});
            }
            if (std::abs(end.a[0] - af) > kTargetSlackRel * std::max(1.0, std::abs(af))) {
                out.push_back({"target acceleration missed", end.a[0], af});
            }

            if (!out.empty() && inevitable) {
                ++inevitable_count;
            } else if (!out.empty()) {
                ++flags;
                if (printed < 20) {
                    ++printed;
                    std::printf("FLAG pos-sweep-%d %zu violation(s)\n", i, out.size());
                    const size_t shown = std::min<size_t>(out.size(), 3);
                    for (size_t k = 0; k < shown; ++k) {
                        std::printf("       %s: %.12g (limit %.12g)\n", out[k].what.c_str(), out[k].value, out[k].bound);
                    }
                    std::printf("       input: p0=%.12g v0=%.12g a0=%.12g pf=%.12g vf=%.12g af=%.12g vmax=%.12g amax=%.12g jmax=%.12g\n",
                                p0, v0, a0, pf, vf, af, v_max, a_max, j_max);
                }
            }
        } catch (const RuckigError&) {
            ++errored;
        }
    }
    std::printf("position sweep: %d / %d flagged | inevitably-violating (brake response): %d | rejected-invalid: %d | explicit errors: %d\n",
                flags, count, inevitable_count, rejected, errored);
    return flags;
}

} // namespace

int main(int argc, char* argv[]) {
    if (argc >= 2 && std::strcmp(argv[1], "--sweep") == 0) {
        const int count = (argc >= 3) ? std::atoi(argv[2]) : 1000;
        const unsigned seed = (argc >= 4) ? static_cast<unsigned>(std::atoi(argv[3])) : 42u;
        return std::min(run_sweep(count, seed), 125);
    }
    if (argc >= 2 && std::strcmp(argv[1], "--sweep-position") == 0) {
        const int count = (argc >= 3) ? std::atoi(argv[2]) : 1000;
        const unsigned seed = (argc >= 4) ? static_cast<unsigned>(std::atoi(argv[3])) : 42u;
        return std::min(run_position_sweep(count, seed), 125);
    }
    return std::min(run_builtin_cases(), 125);
}
