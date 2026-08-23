// Reference family enumerator for the third-order velocity interface.
//
// Independent of the solver's algebra: for each input, every jerk-sign
// pattern of up to four constant-jerk segments (alphabet {+J, 0, -J}) is
// enumerated; adjacent equal entries are dropped (mergeable without loss).
// Fixing the pattern leaves the segment durations as unknowns: the
// acceleration difference constrains them linearly and the velocity
// difference quadratically. The leading (len-2) durations are swept on a
// coarse grid plus local refinement; the trailing two unknowns are solved
// in closed form per grid point:
//   both trailing jerks nonzero: parameterize by w = t[len-1], with
//     u = (Ra - jw*w)/ju from the delta-a equation; the delta-v residual
//     along that line is an *exact* quadratic in w, captured by fitting
//     through three unclamped direct-integration evaluations.
//   ju == 0, jw != 0: w = Ra/jw is forced by delta-a; the residual is
//     linear in u -> one exact root.
//   ju != 0, jw == 0: u = Ra/ju is forced; residual linear in w -> one
//     exact root.
//   ju == jw == 0: unreachable (adjacent zeros are merged away).
// Every candidate is checked by direct integration: nonnegative durations,
// acceleration limits (boundaries suffice: acceleration is linear within a
// segment), velocity limits including interior extrema where acceleration
// crosses zero, and the reached target state. Out-of-box initial states use
// the same entry-latching semantics as the shared fast-path validator. The
// minimum feasible total duration over all patterns is the reference.
//
// Compared against Ruckig's fast path:
//   - fast path errors but a reference solution exists   -> missed solution
//   - fast path duration exceeds the reference by > 2%   -> suboptimal
//   - fast path trajectory fails the exact validator     -> limit violation
//   - fast path succeeds but no reference was found      -> unverified
//     (enumerator coverage gap or exotic solver shape; needs manual triage)
//
// Modes:
//   reference-enumerator --sweep N SEED     random inputs, 1 DoF velocity
//   reference-enumerator --case v0 a0 vf af vmax amax jmax
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include <ruckig/ruckig.hpp>

#include "validation_oracle.hpp"

using namespace ruckig;
using oracle::Violation;

namespace {

constexpr double kOptSlack = 1.02;   // 2% tolerance on duration comparison
constexpr int kPatternMaxLen = 4;
constexpr int kGridPoints = 48;      // per free dimension
constexpr int kTopSeeds = 8;         // grid hits refined per input

struct RefProblem {
    oracle::Limits lim;
    double j_max;
};

struct Traj {
    std::vector<double> times, jerks; // segment-wise
};

// Directly integrated residual of the full pattern over durations t[]:
//   e1 = sum(j_k * t_k) - da          (delta-acceleration)
//   e2 = (integrated velocity change) - dv
static void pattern_residual(const double jerks[], const double t[], int len,
                             double a0, double da, double dv,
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

// Full exact validation of a candidate trajectory (segments), with the same
// entry-latching semantics as oracle::validate_trajectory.
bool validate_candidate(const Traj& traj, const RefProblem& pr, double v0, double a0,
                        double vf, double af, std::vector<Violation>& out) {
    const oracle::Limits& lim = pr.lim;
    double p = 0.0, v = v0, a = a0;
    const auto inside = [&](double vv, double aa) {
        return vv <= lim.v_max + oracle::kLimitSlack && vv >= lim.v_min - oracle::kLimitSlack
            && aa <= lim.a_max + oracle::kLimitSlack && aa >= lim.a_min - oracle::kLimitSlack;
    };

    // Entry-latching semantics matching Profile::check_for_velocity: events
    // inside a constant-jerk phase are evaluated in time order, so an entry
    // crossing that precedes an interior extremum puts that extremum under
    // the limit contract.
    const auto inside_entry = [&](double vv, double aa) {
        return vv <= lim.v_max + 2 * oracle::kLimitSlack && vv >= lim.v_min - 2 * oracle::kLimitSlack
            && aa <= lim.a_max + 2 * oracle::kLimitSlack && aa >= lim.a_min - 2 * oracle::kLimitSlack;
    };
    // Brake contract for pre-entry acceleration: recovery may only pull the
    // acceleration back toward the box, never deepen beyond where the
    // trajectory started. Without this, pattern searches find "faster"
    // recoveries that swing the acceleration far outside -- motions no
    // physical system (and no Ruckig brake) would perform.
    const double a_cap = std::max(std::abs(a0), lim.a_max) + 2 * oracle::kLimitSlack;
    const auto accel_in_recovery = [&](double aa) {
        return std::abs(aa) <= a_cap;
    };
    bool entered = inside(v, a);
    auto advance = [&](double dt, double j) {
        if (dt < -oracle::kLimitSlack) out.push_back({"ref: negative duration", dt, 0.0});
        if (dt <= 0.0) return;

        double t_entry = std::numeric_limits<double>::infinity();
        if (entered) {
            t_entry = 0.0;
        } else {
            const auto consider = [&](double tt) {
                if (tt < 0.0 || tt > dt || tt >= t_entry) return;
                if (inside_entry(v + tt * (a + tt * j / 2), a + tt * j)) t_entry = tt;
            };
            for (double bound : {lim.v_max, lim.v_min}) {
                const double c = v - bound;
                if (j != 0.0) {
                    const double disc = a*a - 2*j*c;
                    if (disc >= 0.0) {
                        const double sq = std::sqrt(disc);
                        consider((-a + sq) / j);
                        consider((-a - sq) / j);
                    }
                } else if (a != 0.0) {
                    consider(-c / a);
                }
            }
            for (double bound : {lim.a_max, lim.a_min}) {
                if (j != 0.0) consider((bound - a) / j);
            }
            consider(dt);
        }

        if (j != 0.0 && a * (a + dt * j) <= 0.0) {
            const double tz = -a / j;
            if (tz > 0.0 && tz < dt && t_entry <= tz) {
                const double vz = v + tz * (a + tz * j / 2);
                if (vz > lim.v_max + oracle::kLimitSlack) out.push_back({"ref: velocity above max", vz, lim.v_max});
                if (vz < lim.v_min - oracle::kLimitSlack) out.push_back({"ref: velocity below min", vz, lim.v_min});
            }
        }

        p += dt * (v + dt * (a / 2 + dt * j / 6));
        v += dt * (a + dt * j / 2);
        a += dt * j;

        if (!entered && t_entry <= dt) entered = true;
        if (entered) {
            if (v > lim.v_max + oracle::kLimitSlack) out.push_back({"ref: velocity above max", v, lim.v_max});
            if (v < lim.v_min - oracle::kLimitSlack) out.push_back({"ref: velocity below min", v, lim.v_min});
            if (a > lim.a_max + oracle::kLimitSlack) out.push_back({"ref: acceleration above max", a, lim.a_max});
            if (a < lim.a_min - oracle::kLimitSlack) out.push_back({"ref: acceleration below min", a, lim.a_min});
        } else {
            // Pre-entry: the acceleration envelope applies at every instant,
            // including interior extremum candidates handled above.
            if (!accel_in_recovery(a)) {
                out.push_back({"ref: acceleration deepened pre-entry", a, a_cap});
            }
        }
    };

    for (size_t i = 0; i < traj.times.size(); ++i) {
        advance(traj.times[i], traj.jerks[i]);
    }
    if (std::abs(v - vf) > oracle::kTargetSlackRel * std::max(1.0, std::abs(vf))) {
        out.push_back({"ref: target velocity missed", v, vf});
    }
    if (std::abs(a - af) > oracle::kTargetSlackRel * std::max(1.0, std::abs(af))) {
        out.push_back({"ref: target acceleration missed", a, af});
    }
    (void)p;
    return out.empty();
}

struct Cand {
    double u, w; // trailing durations t[len-2], t[len-1]
};

// Solve the trailing pair for given leading durations; append candidates.
static void solve_trailing(const double jerks[], int len,
                           double a0, double da, double dv,
                           const double tfree[], double tb,
                           std::vector<Cand>& cands) {
    const double ju = jerks[len - 2], jw = jerks[len - 1];
    double Ra = da;
    for (int k = 0; k < len - 2; ++k) Ra -= jerks[k] * tfree[k];

    // Delta-v residual at arbitrary (possibly negative) durations -- pure
    // algebra, no clamping, so polynomial fits stay exact.
    auto e2_of = [&](double u, double w) {
        double t[kPatternMaxLen];
        for (int k = 0; k < len - 2; ++k) t[k] = tfree[k];
        t[len - 2] = u;
        t[len - 1] = w;
        double e1, e2;
        pattern_residual(jerks, t, len, a0, da, dv, e1, e2);
        return e2;
    };

    const double pad = 1e-9 * std::max(1.0, tb);
    const double flat_tol = 1e-9 * std::max(1.0, std::abs(dv));
    const auto in_range = [&](double x) { return x >= -pad && x <= tb + pad; };

    if (ju != 0.0 && jw != 0.0) {
        // Along u(w) = (Ra - jw*w)/ju the residual is an exact quadratic in w.
        auto r2 = [&](double w) { return e2_of((Ra - jw * w) / ju, w); };
        const double wa = 0.0, wb = tb, wm = 0.5 * tb;
        const double ra_ = r2(wa), rm_ = r2(wm), rb_ = r2(wb);
        const double s01 = (rm_ - ra_) / (wm - wa);
        const double s12 = (rb_ - rm_) / (wb - wm);
        const double Aq = (s01 - s12) / (wa - wb);
        const double Bq = s01 - Aq * (wa + wm);
        const double Cq = ra_;
        auto push_w = [&](double w) {
            if (!in_range(w)) return;
            cands.push_back({(Ra - jw * w) / ju, w});
        };
        if (std::abs(Aq) * tb * tb + std::abs(Bq) * tb <= flat_tol) {
            // Flat over the sweep window: either no solution or a continuum.
            if (std::abs(Cq) <= flat_tol) { push_w(0.0); push_w(tb); }
        } else {
            const double disc = Bq * Bq - 4 * Aq * Cq;
            if (disc >= 0.0) {
                const double sq = std::sqrt(disc);
                push_w((-Bq + sq) / (2 * Aq));
                push_w((-Bq - sq) / (2 * Aq));
            }
        }
    } else if (ju == 0.0) {
        // Delta-a forces w exactly; residual is linear in u.
        const double wstar = Ra / jw;
        if (in_range(wstar)) {
            const double e0 = e2_of(0.0, wstar), e1v = e2_of(tb, wstar);
            const double slope = (e1v - e0) / tb;
            auto push_u = [&](double u) {
                if (!in_range(u)) return;
                cands.push_back({u, wstar});
            };
            if (std::abs(slope) * tb <= flat_tol) {
                if (std::abs(e0) <= flat_tol) { push_u(0.0); push_u(tb); }
            } else {
                push_u(-e0 / slope);
            }
        }
    } else {
        // jw == 0: delta-a forces u exactly; residual is linear in w.
        const double ustar = Ra / ju;
        if (in_range(ustar)) {
            const double e0 = e2_of(ustar, 0.0), e1v = e2_of(ustar, tb);
            const double slope = (e1v - e0) / tb;
            auto push_w = [&](double w) {
                if (!in_range(w)) return;
                cands.push_back({ustar, w});
            };
            if (std::abs(slope) * tb <= flat_tol) {
                if (std::abs(e0) <= flat_tol) { push_w(0.0); push_w(tb); }
            } else {
                push_w(-e0 / slope);
            }
        }
    }
}

struct Seed {
    double jerks[kPatternMaxLen];
    int len;
    double tfree[2];
};

struct SearchCtx {
    RefProblem pr;
    double v0, a0, vf, af;
    double da, dv;
    double tb;

    Traj best;
    double best_duration = std::numeric_limits<double>::infinity();
    bool found = false;

    std::vector<Seed> seeds;      // top-k grid hits, ascending by duration
    std::vector<double> seed_dur;
};

// Validate one candidate; on success update best and the top-seed list.
static void accept_candidate(SearchCtx& ctx, const double jerks[], int len,
                             const double t[]) {
    Traj cand{std::vector<double>(t, t + len),
              std::vector<double>(jerks, jerks + len)};
    std::vector<Violation> viol;
    if (!validate_candidate(cand, ctx.pr, ctx.v0, ctx.a0, ctx.vf, ctx.af, viol)) return;
    const double tot = std::accumulate(t, t + len, 0.0);
    ctx.found = true;
    if (tot < ctx.best_duration) {
        ctx.best_duration = tot;
        ctx.best = cand;
    }
    if (len < 3) return; // nothing to refine
    Seed s;
    std::memcpy(s.jerks, jerks, sizeof(s.jerks));
    s.len = len;
    for (int k = 0; k < len - 2; ++k) s.tfree[k] = t[k];
    for (size_t i = 0; i < ctx.seeds.size(); ++i) {
        if (ctx.seeds[i].len != len) continue;
        bool dup = true;
        for (int k = 0; k < len - 2; ++k) {
            if (std::abs(ctx.seeds[i].tfree[k] - s.tfree[k]) > 1e-9 * std::max(1.0, ctx.tb)) dup = false;
        }
        if (dup) return; // already tracked
    }
    const size_t pos = std::lower_bound(ctx.seed_dur.begin(), ctx.seed_dur.end(), tot)
        - ctx.seed_dur.begin();
    if (pos >= kTopSeeds) return;
    ctx.seeds.insert(ctx.seeds.begin() + static_cast<long>(pos), s);
    ctx.seed_dur.insert(ctx.seed_dur.begin() + static_cast<long>(pos), tot);
    if (ctx.seeds.size() > kTopSeeds) {
        ctx.seeds.pop_back();
        ctx.seed_dur.pop_back();
    }
}

static bool solve_pattern(const double jerks[], int len, SearchCtx& ctx) {
    const double da = ctx.da, dv = ctx.dv;
    const double pad = 1e-9 * std::max(1.0, ctx.tb);

    if (len == 1) {
        const double t0 = da / jerks[0];
        if (t0 >= -pad) {
            const double t[1] = {std::max(t0, 0.0)};
            accept_candidate(ctx, jerks, 1, t);
        }
        return ctx.found;
    }

    const int free_n = len - 2;
    long grids = 1;
    for (int k = 0; k < free_n; ++k) grids *= kGridPoints;
    std::vector<Cand> cands;
    for (long fg = 0; fg < grids; ++fg) {
        double tfree[2] = {0.0, 0.0};
        long code = fg;
        for (int k = 0; k < free_n; ++k) {
            tfree[k] = ctx.tb * static_cast<double>(code % kGridPoints) / kGridPoints;
            code /= kGridPoints;
        }
        cands.clear();
        solve_trailing(jerks, len, ctx.a0, da, dv, tfree, ctx.tb, cands);
        for (const Cand& c : cands) {
            double t[kPatternMaxLen];
            for (int k = 0; k < free_n; ++k) t[k] = tfree[k];
            t[len - 2] = std::max(c.u, 0.0);
            t[len - 1] = std::max(c.w, 0.0);
            accept_candidate(ctx, jerks, len, t);
        }
    }
    return ctx.found;
}

// Compass search on the leading durations of one seed; the trailing pair is
// re-solved exactly at every trial, so each evaluation is a full candidate.
static void refine_seed(SearchCtx& ctx, const Seed& s) {
    const int free_n = s.len - 2;
    auto attempt = [&](const double tf[]) {
        std::vector<Cand> cands;
        solve_trailing(s.jerks, s.len, ctx.a0, ctx.da, ctx.dv, tf, ctx.tb, cands);
        double best_here = std::numeric_limits<double>::infinity();
        for (const Cand& c : cands) {
            double t[kPatternMaxLen];
            for (int k = 0; k < free_n; ++k) t[k] = tf[k];
            t[s.len - 2] = std::max(c.u, 0.0);
            t[s.len - 1] = std::max(c.w, 0.0);
            Traj cand{std::vector<double>(t, t + s.len),
                      std::vector<double>(s.jerks, s.jerks + s.len)};
            std::vector<Violation> viol;
            if (!validate_candidate(cand, ctx.pr, ctx.v0, ctx.a0, ctx.vf, ctx.af, viol)) continue;
            const double tot = std::accumulate(t, t + s.len, 0.0);
            if (tot < best_here) best_here = tot;
            if (tot < ctx.best_duration) {
                ctx.best_duration = tot;
                ctx.best = cand;
                ctx.found = true;
            }
        }
        return best_here;
    };

    double cur[2] = {s.tfree[0], s.tfree[1]};
    double cur_tot = attempt(cur);
    if (!std::isfinite(cur_tot)) return;
    double step = ctx.tb / kGridPoints;
    for (int iter = 0; iter < 120 && step > 1e-7 * ctx.tb; ++iter) {
        bool improved = false;
        for (int d = 0; d < free_n && !improved; ++d) {
            for (int sgn = 0; sgn < 2 && !improved; ++sgn) {
                double trial[2] = {cur[0], cur[1]};
                trial[d] += (sgn == 0) ? step : -step;
                trial[d] = std::clamp(trial[d], 0.0, ctx.tb);
                if (trial[d] == cur[d]) continue;
                const double tot = attempt(trial);
                if (tot < cur_tot - 1e-12 * std::max(1.0, cur_tot)) {
                    cur_tot = tot;
                    cur[0] = trial[0];
                    cur[1] = trial[1];
                    improved = true;
                }
            }
        }
        if (!improved) step *= 0.5;
    }
}

// Enumerate patterns and return the best (minimum-total-time) valid
// trajectory. Returns false when no valid candidate was found.
bool reference_best(const RefProblem& pr, double v0, double a0, double vf, double af,
                    Traj& best, double& best_duration) {
    const double da = af - a0, dv = vf - v0;
    const double base_tb = std::min(60.0, (std::abs(da) + std::abs(dv)) / pr.j_max
                                                + 2.0 * (pr.lim.a_max - pr.lim.a_min) / pr.j_max
                                                + 2.0);

    for (int pass = 0; pass < 2; ++pass) {
        SearchCtx ctx;
        ctx.pr = pr;
        ctx.v0 = v0; ctx.a0 = a0; ctx.vf = vf; ctx.af = af;
        ctx.da = da; ctx.dv = dv;
        ctx.tb = base_tb * ((pass == 0) ? 1.0 : 3.0);

        for (int len = 1; len <= kPatternMaxLen; ++len) {
            int patterns = 1;
            for (int k = 0; k < len; ++k) patterns *= 3;
            for (int pi = 0; pi < patterns; ++pi) {
                int code = pi;
                double jerks[kPatternMaxLen];
                bool has_nonzero = false, adjacent_mergeable = false;
                for (int k = 0; k < len; ++k) {
                    const int d = code % 3;
                    code /= 3;
                    jerks[k] = (d == 0) ? pr.j_max : (d == 1 ? -pr.j_max : 0.0);
                    if (jerks[k] != 0.0) has_nonzero = true;
                    if (k > 0 && ((jerks[k] != 0.0 && jerks[k] == jerks[k - 1]) ||
                                  (jerks[k] == 0.0 && jerks[k - 1] == 0.0))) {
                        adjacent_mergeable = true;
                    }
                }
                if (!has_nonzero || adjacent_mergeable) continue;
                solve_pattern(jerks, len, ctx);
            }
        }

        for (const Seed& s : ctx.seeds) refine_seed(ctx, s);

        if (ctx.found) {
            best = ctx.best;
            best_duration = ctx.best_duration;
            return true;
        }
    }
    return false;
}

void print_case(double v0, double a0, double vf, double af, double vmax, double amax, double jmax) {
    std::printf("v0=%.17g a0=%.17g vf=%.17g af=%.17g vmax=%.17g amax=%.17g jmax=%.17g\n",
                v0, a0, vf, af, vmax, amax, jmax);
}

bool necessarily_infeasible(const RefProblem& pr, double v0, double a0, double vf, double af,
                            std::string* certificate);

int run_case(double v0, double a0, double vf, double af, double vmax, double amax, double jmax) {
    const RefProblem pr{{vmax, -vmax, amax, -amax}, jmax};
    Traj best;
    double dur = 0.0;
    const bool found = reference_best(pr, v0, a0, vf, af, best, dur);
    if (!found) {
        std::printf("no reference solution\n");
        print_case(v0, a0, vf, af, vmax, amax, jmax);
        std::string cert;
        if (necessarily_infeasible(pr, v0, a0, vf, af, &cert)) {
            std::printf("certificate: %s\n", cert.c_str());
        } else {
            std::printf("certificate: none (open refusal)\n");
        }
        return 1;
    }
    std::printf("reference duration %.9g s\n", dur);
    std::printf("segments:");
    double t_sum = 0.0;
    for (size_t i = 0; i < best.times.size(); ++i) {
        std::printf(" [%.6g s, j=%+.4g]", best.times[i], best.jerks[i]);
        t_sum += best.times[i];
    }
    std::printf("  (sum %.6g)\n", t_sum);
    std::vector<Violation> v;
    validate_candidate(best, pr, v0, a0, vf, af, v);
    std::printf("validation: %s\n", v.empty() ? "clean" : "FAILED");

    // Fast-path comparison for the same input.
    Ruckig<1> ruckig{0.005};
    InputParameter<1> inp;
    inp.control_interface = ControlInterface::Velocity;
    inp.synchronization = Synchronization::None;
    inp.current_velocity[0] = v0;
    inp.current_acceleration[0] = a0;
    inp.target_velocity[0] = vf;
    inp.target_acceleration[0] = af;
    inp.max_velocity[0] = vmax;
    inp.max_acceleration[0] = amax;
    inp.min_acceleration = std::array<double, 1>{-amax};
    inp.max_jerk[0] = jmax;
    Trajectory<1> traj;
    const Result result = ruckig.calculate(inp, traj);
    if (result == Result::Working) {
        std::printf("fast path: %.9g s", traj.get_duration());
        if (dur > 0.0) {
            std::printf(" (ratio %.4f)", traj.get_duration() / dur);
        }
        std::printf("\n");
        std::vector<Violation> fv;
        oracle::validate_trajectory(traj, pr.lim, fv);
        std::printf("fast-path validation: %s\n", fv.empty() ? "clean" : "FAILED");
        for (size_t i = 0; i < std::min<size_t>(fv.size(), 4); ++i) {
            std::printf("  %s: %.12g (limit %.12g)\n", fv[i].what.c_str(), fv[i].value, fv[i].bound);
        }
    } else {
        std::printf("fast path: error %d\n", static_cast<int>(result));
        std::string cert;
        if (necessarily_infeasible(pr, v0, a0, vf, af, &cert)) {
            std::printf("certificate: %s\n", cert.c_str());
        } else {
            std::printf("certificate: none (open refusal)\n");
        }
    }
    return 0;
}

// True when no trajectory respecting the velocity limits can exist: sitting
// at a velocity boundary with acceleration pushing further out forces an
// excursion of at least a^2 / (2*jMax). Even driving the acceleration
// straight to zero at maximum jerk, the state overshoots the box -- so every
// box-respecting trajectory violates it. Used to classify consistent
// solver/enumerator refusals with an explicit, machine-checkable certificate.
bool necessarily_infeasible(const RefProblem& pr, double v0, double a0, double vf, double af,
                            std::string* certificate = nullptr) {
    const auto doomed = [&](double v, double a, const char* which, std::string* out) {
        if (a > 0.0 && v + a * a / (2 * pr.j_max) > pr.lim.v_max + 1e-9) {
            if (out) {
                *out += std::string(which) + ": upward doom -- v=" + std::to_string(v)
                    + " + a^2/(2j)=" + std::to_string(a * a / (2 * pr.j_max))
                    + " > vMax=" + std::to_string(pr.lim.v_max);
            }
            return true;
        }
        if (a < 0.0 && v - a * a / (2 * pr.j_max) < pr.lim.v_min - 1e-9) {
            if (out) {
                *out += std::string(which) + ": downward doom -- v=" + std::to_string(v)
                    + " - a^2/(2j)=" + std::to_string(a * a / (2 * pr.j_max))
                    + " < vMin=" + std::to_string(pr.lim.v_min);
            }
            return true;
        }
        return false;
    };
    if (pr.j_max <= 0.0 || !std::isfinite(pr.j_max)) return false;
    std::string scratch;
    const bool start_doom = doomed(v0, a0, "start", certificate ? &scratch : nullptr);
    const bool target_doom = start_doom ? false : doomed(vf, af, "target", certificate ? &scratch : nullptr);
    if ((start_doom || target_doom) && certificate) {
        *certificate = scratch;
    }
    return start_doom || target_doom;
}

int run_sweep(int count, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> vel(-8.0, 8.0);
    std::uniform_real_distribution<double> acc(-7.0, 7.0);
    std::uniform_real_distribution<double> vmax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> amax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> jexp(std::log(0.3), std::log(15.0));

    struct Sample6 { double v0, a0, vf, af, vmax, amax, jmax; };
    int clean = 0, missed = 0, violated = 0, suboptimal = 0, unverified = 0;
    int rejected = 0, both_miss = 0;

    // Winning-pattern histogram over the reference optimum wherever the fast
    // path errs or loses: this is the evidence that selects which solver
    // family to add next.
    std::map<std::string, int> miss_patterns, slow_patterns;
    const auto pattern_of = [](const Traj& t) {
        std::string s;
        for (double j : t.jerks) s += (j > 0.0 ? '+' : (j < 0.0 ? '-' : '0'));
        return s;
    };
    std::vector<Sample6> missed_ex, violated_ex, suboptimal_ex, unverified_ex;
    int both_miss_infeasible = 0;
    int alt_dumps = 0;
    std::vector<Sample6> open_miss_ex;

    for (int i = 0; i < count; ++i) {
        const double v0 = vel(rng), vf = vel(rng), a0 = acc(rng);
        const double vmax = vmax_dist(rng), amax = amax_dist(rng);
        const double jmax = std::exp(jexp(rng));
        const double af = std::clamp(acc(rng), -0.99 * amax, 0.99 * amax);

        const RefProblem pr{{vmax, -vmax, amax, -amax}, jmax};
        Traj best;
        double bdur = 0.0;
        const bool ref_found = reference_best(pr, v0, a0, vf, af, best, bdur);

        Ruckig<1> ruckig{0.005};
        InputParameter<1> inp;
        inp.control_interface = ControlInterface::Velocity;
        inp.synchronization = Synchronization::None;
        inp.current_velocity[0] = v0;
        inp.current_acceleration[0] = a0;
        inp.target_velocity[0] = vf;
        inp.target_acceleration[0] = af;
        inp.max_velocity[0] = vmax;
        inp.max_acceleration[0] = amax;
        inp.min_acceleration = std::array<double, 1>{-amax};
        inp.max_jerk[0] = jmax;
        Trajectory<1> traj;
        const Result result = ruckig.calculate(inp, traj);

        const auto ex = [&]() { return Sample6{v0, a0, vf, af, vmax, amax, jmax}; };

        if (result == Result::ErrorInvalidInput) {
            ++rejected;
            continue;
        }
        if (result != Result::Working) {
            if (ref_found) {
                ++missed;
                ++miss_patterns[pattern_of(best)];
                // Dump only in-box, non-doomed misses: out-of-box and
                // physically-doomed inputs are the brake domain, where the
                // enumerator's free pattern search finds recoveries the
                // solver is not required to express.
                const bool in_box = std::abs(v0) <= vmax && std::abs(a0) <= amax
                    && std::abs(vf) <= vmax && std::abs(af) <= amax;
                if (in_box && !necessarily_infeasible(pr, v0, a0, vf, af) && missed_ex.size() < 24) {
                    missed_ex.push_back(ex());
                }
            } else {
                ++both_miss;
                if (necessarily_infeasible(pr, v0, a0, vf, af)) {
                    ++both_miss_infeasible;
                } else if (open_miss_ex.size() < 8) {
                    open_miss_ex.push_back(ex());
                }
            }
            continue;
        }

        std::vector<Violation> fv;
        oracle::validate_trajectory(traj, pr.lim, fv);
        {
            const double duration = traj.get_duration();
            size_t section;
            double p{}, pv{}, pa{}, pj{};
            traj.at_time(duration, p, pv, pa, pj, section);
            if (std::abs(pv - vf) > oracle::kTargetSlackRel * std::max(1.0, std::abs(vf))) {
                fv.push_back({"target velocity missed", pv, vf});
            }
            if (std::abs(pa - af) > oracle::kTargetSlackRel * std::max(1.0, std::abs(af))) {
                fv.push_back({"target acceleration missed", pa, af});
            }
        }
        if (!fv.empty()) {
            ++violated;
            if (violated_ex.size() < 8) violated_ex.push_back(ex());
            continue;
        }

        const double fdur = traj.get_duration();
        if (!ref_found) {
            ++unverified;
            if (unverified_ex.size() < 8) unverified_ex.push_back(ex());
        } else if (fdur > bdur * kOptSlack) {
            ++suboptimal;
            const std::string pat = pattern_of(best);
            ++slow_patterns[pat];
            // Full segment dump for the pure four-phase alternations: the
            // dominant unresolved slow class.
            const bool in_box = std::abs(v0) <= vmax && std::abs(a0) <= amax
                && std::abs(vf) <= vmax && std::abs(af) <= amax;
            if (in_box && alt_dumps < 8) {
                ++alt_dumps;
                std::printf("ALT ");
                print_case(v0, a0, vf, af, vmax, amax, jmax);
                std::printf("    ref dur %.9g fast %.9g segs:", bdur, fdur);
                for (size_t si = 0; si < best.times.size(); ++si) {
                    std::printf(" [%.6g s, j=%+.4g]", best.times[si], best.jerks[si]);
                }
                std::printf("\n");
            }
            if (suboptimal_ex.size() < 8) suboptimal_ex.push_back(ex());
        } else {
            ++clean;
        }
    }

    auto dump = [](const char* tag, const std::vector<Sample6>& xs) {
        for (const Sample6& s : xs) {
            std::printf("%s ", tag);
            print_case(s.v0, s.a0, s.vf, s.af, s.vmax, s.amax, s.jmax);
        }
    };
    const auto dump_hist = [](const char* tag, const std::map<std::string, int>& h) {
        std::vector<std::pair<int, const std::string*>> rows;
        for (const auto& [pat, n] : h) rows.push_back({n, &pat});
        std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        for (const auto& [n, pat] : rows) {
            std::printf("HIST %s %-8s %d\n", tag, pat->c_str(), n);
        }
    };
    dump_hist("miss", miss_patterns);
    dump_hist("slow", slow_patterns);
    dump("MISSED", missed_ex);
    dump("VIOLATED", violated_ex);
    dump("SUBOPTIMAL", suboptimal_ex);
    dump("UNVERIFIED", unverified_ex);
    dump("OPEN-MISS", open_miss_ex);
    std::printf("sweep(seed %u): %d inputs | clean=%d missed=%d violated=%d suboptimal=%d unverified=%d rejected=%d both-miss=%d (provably-infeasible=%d, open=%d)\n",
                seed, count, clean, missed, violated, suboptimal, unverified, rejected, both_miss, both_miss_infeasible, both_miss - both_miss_infeasible);
    return 0;
}

} // namespace

int main(int argc, char* argv[]) {
    if (argc >= 2 && std::strcmp(argv[1], "--case") == 0 && argc >= 9) {
        return run_case(atof(argv[2]), atof(argv[3]), atof(argv[4]), atof(argv[5]),
                        atof(argv[6]), atof(argv[7]), atof(argv[8]));
    }
    if (argc >= 2 && std::strcmp(argv[1], "--sweep") == 0) {
        const int count = (argc >= 3) ? std::atoi(argv[2]) : 200;
        const unsigned sd = (argc >= 4) ? static_cast<unsigned>(std::atoi(argv[3])) : 42u;
        return run_sweep(count, sd);
    }
    std::printf("usage:\n  reference-enumerator --sweep N SEED\n  reference-enumerator --case v0 a0 vf af vmax amax jmax\n");
    return 0;
}
