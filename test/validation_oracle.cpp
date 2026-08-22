// Independent validation oracle for Ruckig trajectories.
//
// Shares no acceptance logic with the solver: a calculated trajectory is
// sampled through `Trajectory::at_time` (exact at every sample), intervals of
// constant jerk are identified (jerk changes mark phase boundaries and are
// localized by bisection), and inside each constant-jerk interval the interior
// extrema of velocity and acceleration are computed analytically from the
// interval endpoints. Hard limits are asserted with an absolute slack that is
// decoupled from the solver's own tolerances; the reached target state is
// asserted with a looser relative slack, because the solver only promises its
// own precision there.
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

using namespace ruckig;

namespace {

constexpr double kLimitSlack = 1e-9;      // absolute slack on hard limits
constexpr double kTargetSlackRel = 1e-6;  // relative slack on the reached target
constexpr int kSamples = 2000;

struct Limits {
    double v_max, v_min, a_max, a_min;
};

struct Violation {
    std::string what;
    double value;
    double bound;
};

template<size_t DOFs>
struct Sample {
    double t = 0.0;
    std::array<double, DOFs> p {}, v {}, a {}, j {};
};

template<size_t DOFs>
class Sampler {
public:
    explicit Sampler(const Trajectory<DOFs>& traj) : traj_(traj) {}

    Sample<DOFs> at(double t) const {
        Sample<DOFs> s;
        s.t = t;
        size_t section;
        traj_.at_time(t, s.p, s.v, s.a, s.j, section);
        return s;
    }

private:
    const Trajectory<DOFs>& traj_;
};

// One constant-jerk interval with exact endpoints. Interior velocity extrema
// sit exactly where acceleration crosses zero inside the interval.
void check_segment_1(double dt, double v0, double a0, double j, const Limits& lim,
                     std::vector<Violation>& out) {
    if (j == 0.0) {
        return;
    }
    if (a0 * (a0 + dt * j) > 0.0) {
        return; // acceleration does not cross zero inside the interval
    }
    const double tz = -a0 / j;
    if (!(tz > 0.0 && tz < dt)) {
        return;
    }
    const double vz = v0 + tz * (a0 + tz * j / 2);
    if (vz > lim.v_max + kLimitSlack) out.push_back({"velocity above max (interior)", vz, lim.v_max});
    if (vz < lim.v_min - kLimitSlack) out.push_back({"velocity below min (interior)", vz, lim.v_min});
}

void walk_interval(const Sampler<1>& sampler, const Sample<1>& s0, const Sample<1>& s1,
                   const Limits& lim, std::vector<Violation>& out, int depth) {
    if (s0.j[0] == s1.j[0] || depth > 60) {
        check_segment_1(s1.t - s0.t, s0.v[0], s0.a[0], s0.j[0], lim, out);
        return;
    }
    const Sample<1> sm = sampler.at(0.5 * (s0.t + s1.t));
    walk_interval(sampler, s0, sm, lim, out, depth + 1);
    walk_interval(sampler, sm, s1, lim, out, depth + 1);
}

void validate_trajectory(const Trajectory<1>& traj, const Limits& lim,
                         std::vector<Violation>& out) {
    const double duration = traj.get_duration();
    if (!(duration >= 0.0) || std::isnan(duration)) {
        out.push_back({"duration not finite/positive", duration, 0.0});
        return;
    }

    const Sampler<1> sampler(traj);
    Sample<1> prev = sampler.at(0.0);

    // A state that starts outside the limit box is what the brake trajectory
    // exists for: exceedances count only once the trajectory has entered the
    // box (latched). A trajectory that starts inside and leaves it is a real
    // finding either way.
    bool entered = prev.v[0] <= lim.v_max + kLimitSlack && prev.v[0] >= lim.v_min - kLimitSlack
        && prev.a[0] <= lim.a_max + kLimitSlack && prev.a[0] >= lim.a_min - kLimitSlack;

    for (int k = 1; k <= kSamples; ++k) {
        const Sample<1> cur = sampler.at(duration * k / kSamples);

        if (!entered && cur.v[0] <= lim.v_max + kLimitSlack && cur.v[0] >= lim.v_min - kLimitSlack
            && cur.a[0] <= lim.a_max + kLimitSlack && cur.a[0] >= lim.a_min - kLimitSlack) {
            entered = true;
        }

        if (entered) {
            if (cur.v[0] > lim.v_max + kLimitSlack) out.push_back({"velocity above max", cur.v[0], lim.v_max});
            if (cur.v[0] < lim.v_min - kLimitSlack) out.push_back({"velocity below min", cur.v[0], lim.v_min});
            if (cur.a[0] > lim.a_max + kLimitSlack) out.push_back({"acceleration above max", cur.a[0], lim.a_max});
            if (cur.a[0] < lim.a_min - kLimitSlack) out.push_back({"acceleration below min", cur.a[0], lim.a_min});

            walk_interval(sampler, prev, cur, lim, out, 0);
        }
        prev = cur;
    }
}

// ---------------------------------------------------------------------------

struct VelocityCase {
    std::string name;
    double v0, a0, vf, af, v_max, a_max, j_max;
};

// Returns true when the case is clean; appends violations otherwise.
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
            note = "calculate returned Result(" + std::to_string(static_cast<int>(result)) + ")";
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
        VelocityCase c {"#213-body", 5.0, -1.0, 4.0, -3.0, 5.0, 4.0, 3.0};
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
    int class_a = 0, class_b = 0, class_c = 0;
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
    std::printf("sweep: %d / %d flagged | class A (initial+target inside): %d | class B (target outside): %d | class C (initial outside): %d | rejected-invalid: %d\n",
                flags, count, class_a, class_b, class_c, rejected);
    return flags;
}

} // namespace

int main(int argc, char* argv[]) {
    if (argc >= 2 && std::strcmp(argv[1], "--sweep") == 0) {
        const int count = (argc >= 3) ? std::atoi(argv[2]) : 1000;
        const unsigned seed = (argc >= 4) ? static_cast<unsigned>(std::atoi(argv[3])) : 42u;
        return std::min(run_sweep(count, seed), 125);
    }
    return std::min(run_builtin_cases(), 125);
}
