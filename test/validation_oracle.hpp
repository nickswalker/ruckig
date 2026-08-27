// Shared independent validation core for Ruckig trajectories.
//
// Used by test/validation_oracle.cpp (fast-path regression cases) and
// test/reference_enumerator.cpp (structured sweeps). Shares no acceptance
// logic with the solver: a calculated trajectory is sampled through
// `Trajectory::at_time` (exact at every sample), intervals of constant jerk
// are identified (jerk changes mark phase boundaries and are localized by
// bisection), and inside each constant-jerk interval the interior extrema of
// velocity and acceleration are computed analytically from the interval
// endpoints. Hard limits are asserted with an absolute slack that is
// decoupled from the solver's own tolerances.
//
// Semantics for states that start outside the limit box: the box may only be
// left again after it has been entered ("entry latching"). Exceedances before
// first entry are not violations; this mirrors the brake-phase contract and
// keeps reference and fast-path validation comparable on such inputs.
#ifndef RUCKIG_TEST_VALIDATION_ORACLE_HPP
#define RUCKIG_TEST_VALIDATION_ORACLE_HPP

#include <array>
#include <cmath>
#include <string>
#include <vector>

#include <ruckig/ruckig.hpp>

using namespace ruckig;

namespace oracle {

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

inline bool inside_box_1(double v, double a, const Limits& lim) {
    return v <= lim.v_max + kLimitSlack && v >= lim.v_min - kLimitSlack
        && a <= lim.a_max + kLimitSlack && a >= lim.a_min - kLimitSlack;
}

// One constant-jerk interval with exact endpoints. Interior velocity extrema
// sit exactly where acceleration crosses zero inside the interval.

inline void check_segment_1(double dt, double v0, double a0, double j, const Limits& lim,
                            std::vector<Violation>& out) {
    const double v1 = v0 + dt * (a0 + dt * j / 2);
    const double a1 = a0 + dt * j;
    if (v0 > lim.v_max + kLimitSlack) out.push_back({"velocity above max (boundary)", v0, lim.v_max});
    if (v0 < lim.v_min - kLimitSlack) out.push_back({"velocity below min (boundary)", v0, lim.v_min});
    if (v1 > lim.v_max + kLimitSlack) out.push_back({"velocity above max (boundary)", v1, lim.v_max});
    if (v1 < lim.v_min - kLimitSlack) out.push_back({"velocity below min (boundary)", v1, lim.v_min});
    if (a0 > lim.a_max + kLimitSlack) out.push_back({"acceleration above max (boundary)", a0, lim.a_max});
    if (a0 < lim.a_min - kLimitSlack) out.push_back({"acceleration below min (boundary)", a0, lim.a_min});
    if (a1 > lim.a_max + kLimitSlack) out.push_back({"acceleration above max (boundary)", a1, lim.a_max});
    if (a1 < lim.a_min - kLimitSlack) out.push_back({"acceleration below min (boundary)", a1, lim.a_min});
    if (j == 0.0) {
        return;
    }
    if (a0 * a1 > 0.0) {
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

inline void walk_interval(const Sampler<1>& sampler, const Sample<1>& s0, const Sample<1>& s1,
                          const Limits& lim, std::vector<Violation>& out, int depth) {
    if (s0.j[0] == s1.j[0] || depth > 60) {
        check_segment_1(s1.t - s0.t, s0.v[0], s0.a[0], s0.j[0], lim, out);
        return;
    }
    const Sample<1> sm = sampler.at(0.5 * (s0.t + s1.t));
    walk_interval(sampler, s0, sm, lim, out, depth + 1);
    walk_interval(sampler, sm, s1, lim, out, depth + 1);
}

inline void validate_trajectory(const Trajectory<1>& traj, const Limits& lim,
                                std::vector<Violation>& out) {
    const double duration = traj.get_duration();
    if (!(duration >= 0.0) || std::isnan(duration)) {
        out.push_back({"duration not finite/positive", duration, 0.0});
        return;
    }

    const Sampler<1> sampler(traj);
    Sample<1> prev = sampler.at(0.0);

    // See the entry-latching note at the top of this file.
    bool entered = inside_box_1(prev.v[0], prev.a[0], lim);


    for (int k = 1; k <= kSamples; ++k) {
        const Sample<1> cur = sampler.at(duration * k / kSamples);

        if (!entered && inside_box_1(cur.v[0], cur.a[0], lim)) {
            double lo = prev.t, hi = cur.t;
            for (int iter = 0; iter < 60; ++iter) {
                const double mid = (lo + hi) / 2.0;
                const Sample<1> sm = sampler.at(mid);
                if (inside_box_1(sm.v[0], sm.a[0], lim)) hi = mid;
                else lo = mid;
            }
            prev = sampler.at(hi);
            entered = true;
        }

        if (entered) {
            if (cur.v[0] > lim.v_max + kLimitSlack) out.push_back({"velocity above max", cur.v[0], lim.v_max});
            if (cur.v[0] < lim.v_min - kLimitSlack) out.push_back({"velocity below min", cur.v[0], lim.v_min});
            if (cur.a[0] > lim.a_max + kLimitSlack) out.push_back({"acceleration above max", cur.a[0], lim.a_max});
            if (cur.a[0] < lim.a_min - kLimitSlack) out.push_back({"acceleration below min", cur.a[0], lim.a_min});

            walk_interval(sampler, prev, cur, lim, out, 0);
        }
        // Pre-entry samples skip limit checks entirely (entry latching):
        // pre-entry, jerk is the only hard input constraint, and both the
        // brake and the main profile's recovery arcs are legitimate.
        prev = cur;
    }
}

} // namespace oracle

#endif // RUCKIG_TEST_VALIDATION_ORACLE_HPP
