// Reference family enumerator for the third-order velocity interface.
//
// Independent of the solver's algebra: for each input, every jerk-sign
// pattern of up to four constant-jerk segments (alphabet {+J, 0, -J}) is
// enumerated. Fixing the pattern leaves the segment durations as unknowns;
// the acceleration difference constrains them linearly and the velocity
// difference quadratically. Free dimensions beyond the two constraints are
// swept on a grid, the remaining two unknowns are solved in closed form,
// and every candidate is checked for nonnegativity, acceleration limits
// (boundaries suffice: acceleration is linear within a segment), velocity
// limits (including interior extrema where acceleration crosses zero), and
// the reached target state. The minimum feasible duration is the reference.
//
// Compared against Ruckig's fast path:
//   - fast path errors but a reference solution exists  -> missed solution
//   - fast path duration exceeds the reference by > 2%  -> suboptimal
//   - fast path trajectory fails the exact validator    -> limit violation
//
// Modes:
//   reference-enumerator --sweep N SEED     random inputs, 1 DoF velocity
//   reference-enumerator --case v0 a0 vf af vmax amax jmax
//
//
// STATUS: WIP. Verified working on simple inputs; NOT yet trustworthy on
// inputs needing 3-4 segment solutions (#213 body): some solve_pattern
// branches pass u=0 into validation where the linear relation requires a
// nonzero duration. Next step: print ju/jw inside build_and_check to catch
// the misrouted branch, then re-run --sweep.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include <ruckig/ruckig.hpp>

using namespace ruckig;

namespace {

constexpr double kLimitSlack = 1e-9;
constexpr double kTargetSlackRel = 1e-6;
constexpr double kOptSlack = 1.02;       // 2% tolerance on duration comparison
constexpr int kPatternMaxLen = 4;
constexpr int kFreeGrid = 24;
constexpr double kTMax = 60.0;           // generous upper bound per segment

struct Limits {
    double v_max, v_min, a_max, a_min, j_max;
};

struct Violation {
    std::string what;
    double value;
    double bound;
};

struct Sample {
    double t = 0.0;
    double p = 0.0, v = 0.0, a = 0.0, jj = 0.0;
};

struct Traj {
    std::vector<double> times, jerks; // segment-wise
};


// Full exact validation of a candidate trajectory (segments).
bool validate_candidate(const Traj& traj, const Limits& lim, double v0, double a0,
                        double vf, double af, std::vector<Violation>& out) {
    double p = 0.0, v = v0, a = a0;
    auto check_state = [&](double vv, double aa) {
        if (vv > lim.v_max + kLimitSlack) out.push_back({"ref: velocity above max", vv, lim.v_max});
        if (vv < lim.v_min - kLimitSlack) out.push_back({"ref: velocity below min", vv, lim.v_min});
        if (aa > lim.a_max + kLimitSlack) out.push_back({"ref: acceleration above max", aa, lim.a_max});
        if (aa < lim.a_min - kLimitSlack) out.push_back({"ref: acceleration below min", aa, lim.a_min});
    };
    check_state(v, a);
    for (size_t i = 0; i < traj.times.size(); ++i) {
        const double dt = traj.times[i];
        const double j = traj.jerks[i];
        if (dt < -kLimitSlack) out.push_back({"ref: negative duration", dt, 0.0});
        if (dt <= 0.0) continue;
        // interior extremum of v where a crosses zero
        if (j != 0.0 && a * (a + dt * j) <= 0.0 && !(a == 0.0)) {
            const double tz = -a / j;
            if (tz > 0.0 && tz < dt) {
                const double vz = v + tz * (a + tz * j / 2);
                check_state(vz, std::numeric_limits<double>::quiet_NaN());
            }
        }
        p += dt * (v + dt * (a / 2 + dt * j / 6));
        v += dt * (a + dt * j / 2);
        a += dt * j;
        check_state(v, a);
    }
    if (std::abs(v - vf) > kTargetSlackRel * std::max(1.0, std::abs(vf))) {
        out.push_back({"ref: target velocity missed", v, vf});
    }
    if (std::abs(a - af) > kTargetSlackRel * std::max(1.0, std::abs(af))) {
        out.push_back({"ref: target acceleration missed", a, af});
    }
    (void)p;
    return out.empty();
}

// Directly integrated residual of the full pattern over durations t[]:
//   e1 = sum(j_k * t_k) - da
//   e2 = (integrated velocity change) - dv
static void pattern_residual(const double jerks[], const double t[], int len,
                             double v0, double a0, double da, double dv,
                             double& e1, double& e2) {
    e1 = -da;
    e2 = -dv;
    double a = a0;
    for (int k = 0; k < len; ++k) {
        e1 += jerks[k] * t[k];
        // v-change of segment k: a*t + j*t^2/2, with `a` the segment-start accel
        e2 += a * t[k] + jerks[k] * t[k] * t[k] / 2;
        a += jerks[k] * t[k];
    }
}

// Solve one pattern exactly: grid over the leading (len-2) durations; the last
// two unknowns follow from the linear delta-a equation, and the delta-v
// residual along that line is quadratic in the remaining unknown -- captured
// exactly by fitting through three direct-integration evaluations.
//
// Every candidate is validated by direct integration (limits incl. interior
// extrema, target state). Returns the minimum valid total duration.
static bool solve_pattern(const double jerks[], int len, const Limits& lim,
                          double v0, double a0, double vf, double af,
                          Traj& best, double& best_duration) {
    const double da = af - a0;
    const double dv = vf - v0;
    const double J = lim.j_max;

    // Per-input sweep bound for the free durations.
    const double tb = std::min(60.0, (std::abs(da) + std::abs(dv)) / J +
                                         2.0 * (lim.a_max - lim.a_min) / J + 2.0);
    const int free_n = len - 2;
    if (free_n < 0) return false;
    const int fg_count = static_cast<int>(std::pow(48.0, free_n));

    bool found = false;
    for (int fg = 0; fg < fg_count; ++fg) {
        double fixed_t[2] = {0.0, 0.0};
        int code = fg;
        for (int k = 0; k < free_n; ++k) {
            fixed_t[k] = tb * (code % 48) / 48.0;
            code /= 48;
        }

        // Unknown pair: u = t[len-2], w = t[len-1].
        // Delta-a: j_u*u + j_w*w = Ra, Ra = da - (fixed contributions).
        double ju = jerks[len - 2], jw = jerks[len - 1];
        double Ra = da;
        for (int k = 0; k < free_n; ++k) Ra -= jerks[k] * fixed_t[k];

        auto build_and_check = [&](double u, double w) {
            std::fprintf(stderr, "  BAC u=%g w=%g\n", u, w);
            if (!(u >= -kLimitSlack) || !(w >= -kLimitSlack)) return false;
            double t[kPatternMaxLen];
            for (int k = 0; k < free_n; ++k) t[k] = fixed_t[k];
            t[len - 2] = std::max(u, 0.0);
            t[len - 1] = std::max(w, 0.0);

            // Full validation by direct integration.
            std::vector<Violation> viol;
            const bool ok = validate_candidate(
                    Traj{std::vector<double>(t, t + len),
                         std::vector<double>(jerks, jerks + len)},
                    lim, v0, a0, vf, af, viol);
            std::fprintf(stderr, "  BAC validate=%d nviol=%zu", ok, viol.size());
            for (auto& v : viol) std::fprintf(stderr, " [%s]", v.what.c_str());
            std::fprintf(stderr, "\n");
            if (!ok)
                return false;
            double tot = 0.0;
            for (int k = 0; k < len; ++k) tot += t[k];
            if (tot < best_duration) {
                best_duration = tot;
                best = Traj{std::vector<double>(t, t + len),
                            std::vector<double>(jerks, jerks + len)};
                found = true;
            }
            return true;
        };

        // Degenerate: both jerk coefficients zero -> delta-a must hold on its own.
        if (ju == 0.0 && jw == 0.0) {
            if (std::abs(Ra) > kLimitSlack) continue;
            // Sweep w on a grid, u = 0.
            for (int g = 0; g < 32; ++g) {
                build_and_check(0.0, tb * g / 32.0);
            }
            continue;
        }

        // Residual R2(w) with u = (Ra - jw*w)/ju. Along this line the
        // delta-a equation holds identically and the integrated delta-v is
        // exactly quadratic in w -- so fitting through three direct
        // integration evaluations captures every root.
        auto r2 = [&](double w) {
            const double u = (ju != 0.0) ? (Ra - jw * w) / ju : 0.0;
            double t[kPatternMaxLen];
            for (int k = 0; k < free_n; ++k) t[k] = fixed_t[k];
            t[len - 2] = std::max(u, 0.0);
            t[len - 1] = std::max(w, 0.0);
            double e1, e2;
            pattern_residual(jerks, t, len, v0, a0, da, dv, e1, e2);
            return e2;
        };

        const double wa = 0.0, wb = tb;
        const double wm = 0.5 * (wa + wb);
        const double ra_ = r2(wa), rm_ = r2(wm), rb_ = r2(wb);
        // Quadratic fit coefficients via divided differences.
        const double s01 = (rm_ - ra_) / (wm - wa);
        const double s12 = (rb_ - rm_) / (wb - wm);
        const double Aq = (s01 - s12) / (wa - wb);
        const double Bq = s01 - Aq * (wa + wm);
        const double Cq = ra_;
        if (Aq == 0.0) {
            if (Bq != 0.0) {
                const double w_root = -Cq / Bq;
                const double u = (ju != 0.0) ? (Ra - jw * w_root) / ju : 0.0;
                build_and_check(u, w_root);
            }
            continue;
        }
        const double disc = Bq * Bq - 4 * Aq * Cq;
        if (disc < 0.0) continue;
        const double sq = std::sqrt(disc);
        const double w_roots[2] = {(-Bq + sq) / (2 * Aq), (-Bq - sq) / (2 * Aq)};
        if (len == 3 && jerks[0] < 0.0) {
            std::fprintf(stderr, "FIT t1=%g Aq=%g Bq=%g Cq=%g disc=%g roots=[%g %g] (w in [%g %g])\n",
                         fixed_t[0], Aq, Bq, Cq, disc, w_roots[0], w_roots[1], wa, wb);
        }
        for (const double wr : w_roots) {
            if (!(wr >= wa && wr <= wb)) continue;
            const double u = (ju != 0.0) ? (Ra - jw * wr) / ju : 0.0;
            build_and_check(u, wr);
        }
    }
    return found;
}

// Enumerate patterns and return the best (minimum-total-time) valid trajectory.
// Returns false when no valid candidate was found.
bool reference_best(const Limits& lim, double v0, double a0, double vf, double af,
                    Traj& best, double& best_duration) {
    best_duration = std::numeric_limits<double>::infinity();
    bool found = false;

    const double J = lim.j_max;
    const double da = af - a0;

    for (int len = 1; len <= kPatternMaxLen; ++len) {
        const int patterns = static_cast<int>(std::pow(3.0, len));
        for (int pi = 0; pi < patterns; ++pi) {
            int code = pi;
            double jerks[kPatternMaxLen];
            bool has_nonzero = false, adjacent_same = false;
            for (int k = 0; k < len; ++k) {
                const int d = code % 3;
                code /= 3;
                jerks[k] = (d == 0) ? J : (d == 1 ? -J : 0.0);
                if (jerks[k] != 0.0) has_nonzero = true;
                if (k > 0 && ((jerks[k] != 0.0 && jerks[k] == jerks[k - 1]) ||
                              (jerks[k] == 0.0 && jerks[k - 1] == 0.0))) {
                    adjacent_same = true;
                }
            }
            if (!has_nonzero || adjacent_same) continue;
            if (solve_pattern(jerks, len, lim, v0, a0, vf, af, best, best_duration)) {
                found = true;
            }
        }
    }
    return found;
}

} // namespace

int main(int argc, char* argv[]) {
    if (argc >= 2 && std::strcmp(argv[1], "--case") == 0 && argc >= 9) {
        const double v0 = atof(argv[2]), a0 = atof(argv[3]), vf = atof(argv[4]), af = atof(argv[5]);
        const double vmax = atof(argv[6]), amax = atof(argv[7]), jmax = atof(argv[8]);
        Limits lim{vmax, -vmax, amax, -amax, jmax};
        Traj best; double dur;
        const bool found = reference_best(lim, v0, a0, vf, af, best, dur);
        if (!found) { std::printf("no reference solution\n"); return 1; }
        std::printf("reference duration %.9g s\n", dur);
        std::printf("segments:");
        double t_sum = 0.0;
        for (size_t i = 0; i < best.times.size(); ++i) {
            std::printf(" [%.6g s, j=%+.4g]", best.times[i], best.jerks[i]);
            t_sum += best.times[i];
        }
        std::printf("  (sum %.6g)\n", t_sum);
        std::vector<Violation> v;
        validate_candidate(best, lim, v0, a0, vf, af, v);
        std::printf("validation: %s\n", v.empty() ? "clean" : "FAILED");
        return 0;
    }

    if (argc >= 2 && std::strcmp(argv[1], "--sweep") == 0) {
        const int count = (argc >= 3) ? std::atoi(argv[2]) : 200;
        const unsigned seed = (argc >= 4) ? static_cast<unsigned>(std::atoi(argv[3])) : 42u;
        std::mt19937 rng(seed);
        std::uniform_real_distribution<double> vel(-8.0, 8.0);
        std::uniform_real_distribution<double> acc(-7.0, 7.0);
        std::uniform_real_distribution<double> vmax_dist(0.5, 10.0);
        std::uniform_real_distribution<double> amax_dist(0.5, 10.0);
        std::uniform_real_distribution<double> jexp(std::log(0.3), std::log(15.0));

        int missed = 0, violated = 0, suboptimal = 0, clean = 0, rejected = 0;
        for (int i = 0; i < count; ++i) {
            const double v0 = vel(rng), vf = vel(rng), a0 = acc(rng);
            const double vmax = vmax_dist(rng), amax = amax_dist(rng);
            const double jmax = std::exp(jexp(rng));
            const double af = std::clamp(acc(rng), -0.99 * amax, 0.99 * amax);

            Limits lim{vmax, -vmax, amax, -amax, jmax};
            Traj best; double bdur;
            const bool ref_found = reference_best(lim, v0, a0, vf, af, best, bdur);

            Ruckig<1> ruckig{0.005};
            InputParameter<1> inp;
            inp.control_interface = ControlInterface::Velocity;
            inp.synchronization = Synchronization::None;
            inp.current_velocity[0] = v0; inp.current_acceleration[0] = a0;
            inp.target_velocity[0] = vf; inp.target_acceleration[0] = af;
            inp.max_velocity[0] = vmax;
            inp.max_acceleration[0] = amax;
            inp.min_acceleration = std::array<double, 1>{-amax};
            inp.max_jerk[0] = jmax;

            Trajectory<1> traj;
            const Result result = ruckig.calculate(inp, traj);

            if (result == Result::ErrorInvalidInput) { ++rejected; continue; }
            if (result != Result::Working) {
                if (ref_found) { ++missed;
                    if (missed <= 5) std::printf("MISSED #%d: fast path errored, ref=%.6g s  v0=%.6g a0=%.6g vf=%.6g af=%.6g vmax=%.6g amax=%.6g jmax=%.6g\n",
                        i, bdur, v0, a0, vf, af, vmax, amax, jmax);
                }
                continue;
            }

            // Fast path worked: check violations + optimality.
            // (Reuse the oracle's validator logic inline, compactly.)
            bool violation = false;
            {
                const double duration = traj.get_duration();
                size_t section; double p{}, pv{}, pa{}, pj{};
                for (int k = 0; k <= 4000; ++k) {
                    traj.at_time(duration * k / 4000, p, pv, pa, pj, section);
                    if (pv > vmax + 1e-9 || pv < -vmax - 1e-9 ||
                        pa > amax + 1e-9 || pa < -amax - 1e-9) { violation = true; break; }
                }
            }
            if (violation) { ++violated; continue; }

            const double fdur = traj.get_duration();
            if (ref_found && fdur > bdur * kOptSlack) {
                ++suboptimal;
                if (suboptimal <= 5) std::printf("SUBOPTIMAL #%d: fast=%.6g ref=%.6g  v0=%.6g a0=%.6g vf=%.6g af=%.6g vmax=%.6g amax=%.6g jmax=%.6g\n",
                    i, fdur, bdur, v0, a0, vf, af, vmax, amax, jmax);
            } else {
                ++clean;
            }
        }
        std::printf("sweep: %d inputs | clean=%d missed=%d violated=%d suboptimal=%d rejected=%d\n",
                    count, clean, missed, violated, suboptimal, rejected);
        return 0;
    }

    std::printf("usage:\n  reference-enumerator --sweep N SEED\n  reference-enumerator --case v0 a0 vf af vmax amax jmax\n");
    return 0;
}
