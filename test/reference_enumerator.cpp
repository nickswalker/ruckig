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
constexpr int kPatternMaxLen = 8;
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
    double tfree[kPatternMaxLen];
};

struct SearchCtx {
    RefProblem pr;
    double v0, a0, vf, af;
    double da, dv;
    double tb;
    std::mt19937* rng = nullptr;  // randomized sampling for deep patterns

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
    if (free_n > 2) {
        // Deep patterns (len 5-6): the exhaustive grid is exponential in
        // the free dimensions, so sample leading-duration vectors at
        // random and let seed refinement do the local work. Only reached
        // from deep_best (reference_best stays exhaustive).
        std::uniform_real_distribution<double> unit(0.0, 1.0);
        const char* env_samples = std::getenv("DEEP_SAMPLES");
        const int samples = env_samples ? std::atoi(env_samples)
            : ((free_n == 3) ? 4000 : 8000);
        for (int si = 0; si < samples; ++si) {
            double tfree[kPatternMaxLen] = {0.0};
            if (si > 0) {
                for (int k = 0; k < free_n; ++k) tfree[k] = ctx.tb * unit(*ctx.rng);
            }
            std::vector<Cand> cands;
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
    double cur[kPatternMaxLen];
    for (int k = 0; k < free_n; ++k) cur[k] = s.tfree[k];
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

    double cur_tot = attempt(cur);
    if (!std::isfinite(cur_tot)) return;
    double step = ctx.tb / kGridPoints;
    for (int iter = 0; iter < 120 && step > 1e-7 * ctx.tb; ++iter) {
        bool improved = false;
        for (int d = 0; d < free_n && !improved; ++d) {
            for (int sgn = 0; sgn < 2 && !improved; ++sgn) {
                double trial[kPatternMaxLen];
                std::copy(cur, cur + free_n, trial);
                trial[d] += (sgn == 0) ? step : -step;
                trial[d] = std::clamp(trial[d], 0.0, ctx.tb);
                if (trial[d] == cur[d]) continue;
                const double tot = attempt(trial);
                if (tot < cur_tot - 1e-12 * std::max(1.0, cur_tot)) {
                    cur_tot = tot;
                    std::copy(trial, trial + free_n, cur);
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

        // The fast reference stays exhaustive: four segments, grids only.
        for (int len = 1; len <= 4; ++len) {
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

// Deep witness search for inputs the four-segment reference cannot resolve:
// extends the pattern alphabet to six segments and swaps the exponential
// leading-duration grid for randomized sampling plus seed refinement, with
// progressively longer time bounds. Deterministic per input. This is a
// feasibility probe, not an optimality reference -- any validated witness
// proves the input feasible.
bool deep_best(const RefProblem& pr, double v0, double a0, double vf, double af,
               Traj& best, double& best_duration) {
    const double da = af - a0, dv = vf - v0;
    const double base_tb = std::min(120.0, (std::abs(da) + std::abs(dv)) / pr.j_max
                                                  + 2.0 * (pr.lim.a_max - pr.lim.a_min) / pr.j_max
                                                  + 4.0);

    // Seed the sampler deterministically from the input so reruns agree.
    const auto bits = [](double d) {
        unsigned long long b; std::memcpy(&b, &d, sizeof(b)); return b;
    };
    std::mt19937 rng(static_cast<unsigned>(
        (bits(v0) * 0x9E3779B97F4A7C15ull) ^ (bits(a0) * 0xBF58476D1CE4E5B9ull)
        ^ (bits(vf) * 0x94D049BB133111EBull) ^ (bits(af) * 0xC2B2AE3D27D4EB4Full)));

    for (int pass = 0; pass < 3; ++pass) {
        SearchCtx ctx;
        ctx.pr = pr;
        ctx.v0 = v0; ctx.a0 = a0; ctx.vf = vf; ctx.af = af;
        ctx.da = da; ctx.dv = dv;
        const double tb_scale = (pass == 2)
            ? (std::getenv("DEEP_TB_SCALE") ? std::atof(std::getenv("DEEP_TB_SCALE")) : 10.0)
            : ((pass == 1) ? 3.0 : 1.0);
        ctx.tb = base_tb * tb_scale;
        ctx.rng = &rng;

        const char* env_max_len = std::getenv("DEEP_MAX_LEN");
        const int max_len = std::clamp(env_max_len ? std::atoi(env_max_len) : 6, 1, kPatternMaxLen);
        for (int len = 1; len <= max_len; ++len) {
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

static bool state_inside(const double v, const double a, const oracle::Limits& lim) {
    return v <= lim.v_max + oracle::kLimitSlack && v >= lim.v_min - oracle::kLimitSlack
        && a <= lim.a_max + oracle::kLimitSlack && a >= lim.a_min - oracle::kLimitSlack;
}

static std::pair<double, double> integrate_va(double v, double a, double j, double dt) {
    return {v + dt * (a + dt * j / 2.0), a + dt * j};
}

// Find first full-state entry of a recovery prefix. The prefix starts
// outside the box; each segment is sampled, then the first crossing interval
// is refined analytically by binary search. The resulting state seeds an
// independent in-box reference replan.
static bool first_entry(const Traj& prefix, const RefProblem& pr, double v0, double a0,
                        double& entry_time, double& entry_v, double& entry_a) {
    if (state_inside(v0, a0, pr.lim)) return false;
    double elapsed = 0.0, v = v0, a = a0;
    for (size_t i = 0; i < prefix.times.size(); ++i) {
        const double dt = prefix.times[i], j = prefix.jerks[i];
        if (dt <= 0.0) continue;
        std::vector<double> cuts {0.0, dt};
        for (const double bound : {pr.lim.v_min, pr.lim.v_max}) {
            const double c = v - bound;
            if (std::abs(j) > 0.0) {
                const double disc = a * a - 2.0 * j * c;
                if (disc >= 0.0) {
                    const double root = std::sqrt(disc);
                    for (const double t : {(-a - root) / j, (-a + root) / j}) {
                        if (t > 0.0 && t < dt) cuts.push_back(t);
                    }
                }
            } else if (std::abs(a) > 0.0) {
                const double t = -c / a;
                if (t > 0.0 && t < dt) cuts.push_back(t);
            }
        }
        if (std::abs(j) > 0.0) {
            for (const double bound : {pr.lim.a_min, pr.lim.a_max}) {
                const double t = (bound - a) / j;
                if (t > 0.0 && t < dt) cuts.push_back(t);
            }
        }
        std::sort(cuts.begin(), cuts.end());
        cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
        for (size_t k = 0; k + 1 < cuts.size(); ++k) {
            const double lo = cuts[k], hi = cuts[k + 1];
            const double mid = (lo + hi) / 2.0;
            const auto [vm, am] = integrate_va(v, a, j, mid);
            if (!state_inside(vm, am, pr.lim)) continue;
            const auto [ve, ae] = integrate_va(v, a, j, lo);
            entry_time = elapsed + lo;
            entry_v = ve;
            entry_a = ae;
            return true;
        }
        const auto [ve, ae] = integrate_va(v, a, j, dt);
        v = ve;
        a = ae;
        elapsed += dt;
    }
    return false;
}

static std::tuple<double, double, double> state_at_time(const Traj& traj, double v0, double a0, double time) {
    double v = v0, a = a0, elapsed = 0.0;
    for (size_t i = 0; i < traj.times.size(); ++i) {
        const double local = std::clamp(time - elapsed, 0.0, traj.times[i]);
        if (local > 0.0) {
            v += local * (a + local * traj.jerks[i] / 2.0);
            a += local * traj.jerks[i];
        }
        elapsed += traj.times[i];
        if (elapsed >= time) break;
    }
    return {elapsed, v, a};
}

static bool envelope_witness(const RefProblem& pr, double v0, double a0, double vf, double af,
                             Traj& best, double& best_duration, std::mt19937& rng) {
    const double base_tb = std::min(120.0, (std::abs(af - a0) + std::abs(vf - v0)) / pr.j_max
                                                  + 2.0 * (pr.lim.a_max - pr.lim.a_min) / pr.j_max
                                                  + 4.0);
    const char* env_samples = std::getenv("ENVELOPE_SAMPLES");
    const int samples = env_samples ? std::max(1, std::atoi(env_samples)) : 2000;
    int replans = 0;
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    auto try_prefix = [&](const Traj& prefix) {
        double first_time{}, first_v{}, first_a{};
        if (!first_entry(prefix, pr, v0, a0, first_time, first_v, first_a)) return false;

        double prefix_total = std::accumulate(prefix.times.begin(), prefix.times.end(), 0.0);
        const double scale = std::max(1.0, first_time);
        const std::array<double, 7> post_entry_offsets {
            0.0, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5
        };
        for (const double relative_offset : post_entry_offsets) {
            const double probe_time = std::min(prefix_total, first_time + relative_offset * scale);
            const auto [ignored_time, ve, ae] = state_at_time(prefix, v0, a0, probe_time);
            (void)ignored_time;
            if (!state_inside(ve, ae, pr.lim)) continue;
            ++replans;

            Traj suffix;
            double suffix_duration = 0.0;
            if (!reference_best(pr, ve, ae, vf, af, suffix, suffix_duration)) continue;

            Traj combined;
            double remaining = probe_time;
            for (size_t i = 0; i < prefix.times.size() && remaining > 0.0; ++i) {
                const double dt = std::min(prefix.times[i], remaining);
                if (dt > 0.0) {
                    combined.times.push_back(dt);
                    combined.jerks.push_back(prefix.jerks[i]);
                }
                remaining -= dt;
            }
            combined.times.insert(combined.times.end(), suffix.times.begin(), suffix.times.end());
            combined.jerks.insert(combined.jerks.end(), suffix.jerks.begin(), suffix.jerks.end());
            std::vector<Violation> violations;
            if (!validate_candidate(combined, pr, v0, a0, vf, af, violations)) continue;
            best = std::move(combined);
            best_duration = std::accumulate(best.times.begin(), best.times.end(), 0.0);
            return true;
        }
        return false;
    };

    std::vector<Traj> directed;
    auto add_directed = [&](double j, double dt) {
        if (dt > 0.0) directed.push_back({std::vector<double>{dt}, std::vector<double>{j}});
    };
    const std::array<double, 10> hold_fractions {0.0, 0.05, 0.1, 0.2, 0.35, 0.4, 0.45, 0.47, 0.48, 0.5};
    auto add_held_recovery = [&](double recovery_jerk, double recovery_time) {
        for (const double fraction : hold_fractions) {
            const double hold = base_tb * fraction;
            directed.push_back({std::vector<double>{hold, recovery_time},
                                std::vector<double>{0.0, recovery_jerk}});
        }
    };
    auto add_boundary_recovery = [&](double recovery_jerk, double target_a, bool below) {
        const double recovery_time = (target_a - a0) / recovery_jerk;
        if (!(recovery_time > 0.0)) return;
        for (const double fraction : hold_fractions) {
            const double hold = base_tb * fraction;
            const double held_v = v0 + hold * a0;
            const auto [vr, ar] = integrate_va(held_v, a0, recovery_jerk, recovery_time);
            (void)ar;
            const double velocity_boundary = below ? pr.lim.v_min : pr.lim.v_max;
            const double velocity_hold = (velocity_boundary - vr) / target_a;
            if (velocity_hold > 0.0) {
                directed.push_back({std::vector<double>{hold, recovery_time, velocity_hold},
                                    std::vector<double>{0.0, recovery_jerk, 0.0}});
            } else {
                directed.push_back({std::vector<double>{hold, recovery_time},
                                    std::vector<double>{0.0, recovery_jerk}});
            }
        }
    };
    if (a0 > pr.lim.a_max) add_held_recovery(-pr.j_max, (a0 - pr.lim.a_max) / pr.j_max);
    if (a0 < pr.lim.a_min) add_held_recovery(pr.j_max, (pr.lim.a_min - a0) / pr.j_max);
    if (a0 > pr.lim.a_max) add_boundary_recovery(-pr.j_max, -pr.lim.a_max, false);
    auto add_peak_recovery = [&](double recovery_jerk, double boundary_a, bool below) {
        const double peak_sign = below ? 1.0 : -1.0;
        const double peak_limit = std::max(std::abs(boundary_a), std::abs(a0)) * 1.25;
        for (const double fraction : hold_fractions) {
            const double hold = base_tb * fraction;
            for (const double peak_factor : {1.0, 1.05, 1.1, 1.25}) {
                const double peak_a = peak_sign * std::max(std::abs(boundary_a), std::abs(a0)) * peak_factor;
                const double t_up = (peak_a - a0) / recovery_jerk;
                const double t_down = (boundary_a - peak_a) / (-recovery_jerk);
                if (!(t_up > 0.0) || !(t_down > 0.0) || std::abs(peak_a) > peak_limit) continue;
                const double held_v = v0 + hold * a0;
                const auto [v1, a1] = integrate_va(held_v, a0, recovery_jerk, t_up);
                const auto [v_down, a_down] = integrate_va(v1, peak_a, -recovery_jerk, t_down);
                (void)a1;
                (void)a_down;
                const double velocity_boundary = below ? pr.lim.v_min : pr.lim.v_max;
                const double dv_down = v_down - v1;
                const double peak_hold = (velocity_boundary - v1 - dv_down) / peak_a;
                if (peak_hold > 0.0) {
                    directed.push_back({std::vector<double>{hold, t_up, peak_hold, t_down},
                                        std::vector<double>{0.0, recovery_jerk, 0.0, -recovery_jerk}});
                }
            }
        }
    };
    if (a0 > pr.lim.a_max) add_peak_recovery(-pr.j_max, -pr.lim.a_max, false);
    if (a0 < pr.lim.a_min) add_peak_recovery(pr.j_max, pr.lim.a_max, true);
    if (a0 > pr.lim.a_max) add_boundary_recovery(-pr.j_max, -pr.lim.a_max, false);
    if (a0 < pr.lim.a_min) add_boundary_recovery(pr.j_max, pr.lim.a_max, true);
    if (v0 < pr.lim.v_min && a0 > 0.0) add_directed(0.0, (pr.lim.v_min - v0) / a0);
    if (v0 > pr.lim.v_max && a0 < 0.0) add_directed(0.0, (pr.lim.v_max - v0) / a0);
    for (const Traj& prefix : directed) {
        if (try_prefix(prefix)) return true;
    }



    for (int sample = 0; sample < samples && replans < 256; ++sample) {
        const int len = 1 + static_cast<int>(rng() % 4);
        double jerks[kPatternMaxLen], times[kPatternMaxLen] = {0.0};
        int previous = -1;
        for (int k = 0; k < len; ++k) {
            int symbol;
            do { symbol = static_cast<int>(rng() % 3); } while (symbol == previous);
            previous = symbol;
            jerks[k] = (symbol == 0) ? pr.j_max : (symbol == 1 ? -pr.j_max : 0.0);
            times[k] = base_tb * unit(rng);
        }
        if (try_prefix({std::vector<double>(times, times + len),
                        std::vector<double>(jerks, jerks + len)})) return true;
    }
    return false;
}
// Deterministic boundary diagnostic using the previously known six-segment
// witness. It compares an exact first-entry replan with infinitesimally later
// states along the same prefix while preserving continuity.
int run_entry_case() {
    const double vmax = 4.3900396177988412;
    const double amax = 4.5155466094038043;
    const double jmax = 7.4704325964038043;
    const RefProblem pr{{vmax, -vmax, amax, -amax}, jmax};
    const double v0 = 2.1593607521627209, a0 = -4.613308849089529;
    const double vf = 4.0774051498249353, af = -4.470391143647545;
    const Traj prefix{{2.98884, 1.23037, 3.49549, 1.21124},
                      {0.0, jmax, 0.0, -jmax}};
    double te{}, ve{}, ae{};
    if (!first_entry(prefix, pr, v0, a0, te, ve, ae)) {
        std::printf("entry-case: no entry found\n");
        return 1;
    }
    std::printf("entry-case: t=%.12g v=%.12g a=%.12g inside=%s\n",
                te, ve, ae, state_inside(ve, ae, pr.lim) ? "yes" : "no");
    for (const double offset : {0.0, 1e-10, 1e-8, 1e-6, 1e-4}) {
        const double t = std::min(std::accumulate(prefix.times.begin(), prefix.times.end(), 0.0),
                                  te + offset * std::max(1.0, te));
        const auto [ignored, pv, pa] = state_at_time(prefix, v0, a0, t);
        (void)ignored;
        Traj suffix;
        double duration = 0.0;
        const bool found = state_inside(pv, pa, pr.lim)
            && reference_best(pr, pv, pa, vf, af, suffix, duration);
        std::printf("  offset=%.3g v=%.12g a=%.12g replan=%s\n",
                    offset, pv, pa, found ? "yes" : "no");
    }
    return 0;
}
// Constructive finite-family probe. It searches monotone jerk transitions
// a0 -> am -> af with an optional acceleration hold at am. A validated result
// is a feasibility proof for that input; failure is deliberately not an
// infeasibility claim.
static bool constructive_recovery_witness(const RefProblem& pr, double v0, double a0,
                                          double vf, double af, Traj& best, double& duration) {
    const double dv = vf - v0;
    std::vector<double> mids {pr.lim.a_min, pr.lim.a_max, 0.0, a0, af};
    for (int i = 0; i <= 32; ++i) {
        mids.push_back(pr.lim.a_min + (pr.lim.a_max - pr.lim.a_min) * i / 32.0);
    }
    for (const double am : mids) {
        for (const double j1 : {-pr.j_max, pr.j_max}) {
            const double t1 = (am - a0) / j1;
            if (t1 < -1e-10) continue;
            for (const double j2 : {-pr.j_max, pr.j_max}) {
                const double t2 = (af - am) / j2;
                if (t2 < -1e-10) continue;
                const double d1 = (am * am - a0 * a0) / (2.0 * j1);
                const double d2 = (af * af - am * am) / (2.0 * j2);
                const double transition_delta = d1 + d2;
                double hold = 0.0;
                if (std::abs(am) > 1e-10) {
                    hold = (dv - transition_delta) / am;
                    if (hold < -1e-10) continue;
                } else if (std::abs(dv - transition_delta) > 1e-8 * std::max(1.0, std::abs(dv))) {
                    continue;
                }
                Traj candidate{{std::max(t1, 0.0), std::max(hold, 0.0), std::max(t2, 0.0)},
                               {j1, 0.0, j2}};
                std::vector<Violation> violations;
                if (!validate_candidate(candidate, pr, v0, a0, vf, af, violations)) continue;
                best = std::move(candidate);
                duration = std::accumulate(best.times.begin(), best.times.end(), 0.0);
                return true;
            }
        }
    }
    return false;
}

// Entry-face intersection probe: independently solve a prefix into sampled
// box faces and a suffix from that face to the target, then validate the
// concatenation. Positive-only evidence; no failure is a certificate.
static bool entry_face_witness(const RefProblem& pr, double v0, double a0, double vf, double af,
                               Traj& best, double& best_duration) {
    const char* env_points = std::getenv("ENTRY_FACE_POINTS");
    const int points = env_points ? std::max(2, std::atoi(env_points)) : 9;
    auto try_entry = [&](double ve, double ae) {
        Traj prefix, suffix;
        double prefix_duration = 0.0, suffix_duration = 0.0;
        if (!reference_best(pr, v0, a0, ve, ae, prefix, prefix_duration)) return false;
        if (!reference_best(pr, ve, ae, vf, af, suffix, suffix_duration)) return false;
        Traj combined;
        combined.times = prefix.times;
        combined.jerks = prefix.jerks;
        combined.times.insert(combined.times.end(), suffix.times.begin(), suffix.times.end());
        combined.jerks.insert(combined.jerks.end(), suffix.jerks.begin(), suffix.jerks.end());
        std::vector<Violation> violations;
        if (!validate_candidate(combined, pr, v0, a0, vf, af, violations)) return false;
        best = std::move(combined);
        best_duration = std::accumulate(best.times.begin(), best.times.end(), 0.0);
        return true;
    };

    for (int i = 0; i < points; ++i) {
        const double fraction = i / static_cast<double>(points - 1);
        const double a = pr.lim.a_min + fraction * (pr.lim.a_max - pr.lim.a_min);
        const double v = pr.lim.v_min + fraction * (pr.lim.v_max - pr.lim.v_min);
        if (try_entry(pr.lim.v_min, a) || try_entry(pr.lim.v_max, a)
            || try_entry(v, pr.lim.a_min) || try_entry(v, pr.lim.a_max)) {
            return true;
        }
    }
    return false;
}

struct ScalarInterval {
    double lo, hi;
};

static double interval_min_square(const ScalarInterval x) {
    if (x.lo <= 0.0 && x.hi >= 0.0) return 0.0;
    return std::min(x.lo * x.lo, x.hi * x.hi);
}

static double interval_max_square(const ScalarInterval x) {
    return std::max(x.lo * x.lo, x.hi * x.hi);
}

static double interval_min_abs_square_difference(const ScalarInterval x, double y) {
    const double d0 = std::abs(x.lo * x.lo - y * y);
    const double d1 = std::abs(x.hi * x.hi - y * y);
    const double ay = std::abs(y);
    if (ay >= std::min(std::abs(x.lo), std::abs(x.hi))
        && ay <= std::max(std::abs(x.lo), std::abs(x.hi))) {
        return 0.0;
    }
    return std::min(d0, d1);
}

// Sound target-side certificate over one closed entry-state interval. A cell
// is accepted only when the same crossing branch is forced for every state in
// it and the resulting velocity bound is outside the box for every state.
static bool target_interval_certificate(const RefProblem& pr, const ScalarInterval ve,
                                        const ScalarInterval ae, double vf, double af) {
    const double j = pr.j_max;
    if (!(j > 0.0) || !std::isfinite(j)) return false;
    const double transition = interval_min_abs_square_difference(ae, af) / (2.0 * j);

    if (af < 0.0) {
        const bool crossing = ae.lo > 0.0 || vf > ve.hi || ve.hi - vf < transition - 1e-9;
        if (crossing) return vf + af * af / (2.0 * j) > pr.lim.v_max + 1e-9;
        const bool no_crossing = ae.hi <= 0.0 && vf <= ve.lo;
        if (!no_crossing) return false;
        const ScalarInterval m {std::max(ae.lo, af), std::max(ae.hi, af)};
        const double bound_lo = vf + (af * af - interval_max_square(m)) / (2.0 * j);
        return bound_lo > pr.lim.v_max + 1e-9;
    }
    if (af > 0.0) {
        const bool crossing = ae.hi < 0.0 || vf < ve.lo || vf - ve.lo < transition - 1e-9;
        if (crossing) return vf - af * af / (2.0 * j) < pr.lim.v_min - 1e-9;
        const bool no_crossing = ae.lo >= 0.0 && vf >= ve.hi;
        if (!no_crossing) return false;
        const ScalarInterval m {std::min(ae.lo, af), std::min(ae.hi, af)};
        const double bound_hi = vf - (af * af - interval_max_square(m)) / (2.0 * j);
        return bound_hi < pr.lim.v_min - 1e-9;
    }
    return false;
}

static bool entry_boundary_interval_certificate(const RefProblem& pr, double vf, double af) {
    const char* env_points = std::getenv("ENTRY_INTERVAL_POINTS");
    const int points = env_points ? std::max(2, std::atoi(env_points)) : 32;
    for (int i = 0; i < points; ++i) {
        const double lo = i / static_cast<double>(points);
        const double hi = (i + 1) / static_cast<double>(points);
        const ScalarInterval a {pr.lim.a_min + lo * (pr.lim.a_max - pr.lim.a_min),
                                pr.lim.a_min + hi * (pr.lim.a_max - pr.lim.a_min)};
        const ScalarInterval v {pr.lim.v_min + lo * (pr.lim.v_max - pr.lim.v_min),
                                pr.lim.v_min + hi * (pr.lim.v_max - pr.lim.v_min)};
        if (!target_interval_certificate(pr, {pr.lim.v_min, pr.lim.v_min}, a, vf, af)
            || !target_interval_certificate(pr, {pr.lim.v_max, pr.lim.v_max}, a, vf, af)
            || !target_interval_certificate(pr, v, {pr.lim.a_min, pr.lim.a_min}, vf, af)
            || !target_interval_certificate(pr, v, {pr.lim.a_max, pr.lim.a_max}, vf, af)) {
            return false;
        }
    }
    return true;
}

// Heavy manual probe: --deep-case v0 a0 vf af vmax amax jmax
int run_deep_case(double v0, double a0, double vf, double af, double vmax, double amax, double jmax) {
    const RefProblem pr{{vmax, -vmax, amax, -amax}, jmax};
    Traj best;
    double dur = 0.0;
    std::mt19937 envelope_rng(42u);
    const bool found = std::getenv("ENVELOPE_ONLY")
        ? envelope_witness(pr, v0, a0, vf, af, best, dur, envelope_rng)
        : deep_best(pr, v0, a0, vf, af, best, dur);
    if (!found) {
        std::printf("no witness found\n");
        return 1;
    }
    std::printf("witness duration %.9f s\n", dur);
    for (size_t i = 0; i < best.times.size(); ++i) {
        std::printf("  [%9.6f s, j=%+.6g]\n", best.times[i], best.jerks[i]);
    }
    return 0;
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

// True when no trajectory respecting the velocity limits can exist: the
// shared descent-bound certificate engine proves it (endpoint doom plus
// last-ascent rules; include/ruckig/infeasibility.hpp). The engine is gated
// on both endpoints being inside the velocity box -- out-of-box states are
// brake domain, where deepening before re-entry is legal and no endpoint
// bound says anything. Used to classify consistent solver/enumerator
// refusals with an explicit, machine-checkable certificate; the sweeps
// additionally count cert-conflicts (certificate fired, yet a valid
// solution exists) which must stay zero.
bool necessarily_infeasible(const RefProblem& pr, double v0, double a0, double vf, double af,
                            std::string* certificate = nullptr) {
    const auto cert = infeasibility::evaluate_velocity(v0, a0, vf, af,
        infeasibility::Box{pr.lim.v_min, pr.lim.v_max, pr.lim.a_min, pr.lim.a_max}, pr.j_max);
    if (cert.kind == infeasibility::Kind::None) {
        return false;
    }
    if (certificate) {
        *certificate = std::string(infeasibility::kind_name(cert.kind))
            + ": forced velocity " + std::to_string(cert.bound)
            + " leaves [" + std::to_string(pr.lim.v_min) + ", " + std::to_string(pr.lim.v_max) + "]";
    }
    return true;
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
    // Certificate bookkeeping: per-kind counts over all certified refusals,
    // plus cert-conflicts -- a certificate firing on an input with a known
    // valid solution. Any conflict means the engine is unsound and fails the
    // sweep; zero across the sweeps is the empirical soundness evidence.
    std::map<std::string, int> cert_kinds;
    int cert_conflicts = 0;
    int rejected_certified = 0;
    std::vector<Sample6> conflict_ex;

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

        const bool certified = necessarily_infeasible(pr, v0, a0, vf, af);

        if (certified && (ref_found || result == Result::Working)) {
            ++cert_conflicts;
            if (conflict_ex.size() < 8) {
                conflict_ex.push_back(ex());
            }
        }

        if (result == Result::ErrorInvalidInput) {
            // Validation rejections include the target-side certificates,
            // which front-run what used to be explicit step-1 failures.
            if (certified) {
                ++rejected_certified;
                std::string kind_cert;
                necessarily_infeasible(pr, v0, a0, vf, af, &kind_cert);
                ++cert_kinds[kind_cert];
            }
            ++rejected;
            continue;
        }
        if (result != Result::Working) {
            if (ref_found) {
                ++missed;
                ++miss_patterns[pattern_of(best)];
                // Dump only in-box, uncertified misses: out-of-box inputs
                // are brake domain (the enumerator's free pattern search
                // finds recoveries no family table should express), and
                // certified inputs are proven infeasible.
                const bool in_box = std::abs(v0) <= vmax && std::abs(a0) <= amax
                    && std::abs(vf) <= vmax && std::abs(af) <= amax;
                if (in_box && !necessarily_infeasible(pr, v0, a0, vf, af) && missed_ex.size() < 24) {
                    missed_ex.push_back(ex());
                }
            } else {
                ++both_miss;
                if (necessarily_infeasible(pr, v0, a0, vf, af)) {
                    ++both_miss_infeasible;
                    std::string kind_cert;
                    necessarily_infeasible(pr, v0, a0, vf, af, &kind_cert);
                    ++cert_kinds[kind_cert];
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
    dump_hist("cert", cert_kinds);
    dump("MISSED", missed_ex);
    dump("VIOLATED", violated_ex);
    dump("SUBOPTIMAL", suboptimal_ex);
    dump("UNVERIFIED", unverified_ex);
    dump("OPEN-MISS", open_miss_ex);
    dump("CERT-CONFLICT", conflict_ex);
    std::printf("sweep(seed %u): %d inputs | clean=%d missed=%d violated=%d suboptimal=%d unverified=%d rejected=%d (certified=%d) both-miss=%d (certified=%d, open=%d) | cert-conflicts=%d\n",
                seed, count, clean, missed, violated, suboptimal, unverified, rejected, rejected_certified, both_miss, both_miss_infeasible, both_miss - both_miss_infeasible, cert_conflicts);
    return (cert_conflicts == 0 && violated == 0) ? 0 : 1;
}

// Probe the open set: inputs where the solver errors AND the four-segment
// reference finds nothing AND no certificate fires. For each, run the deep
// witness search; a validated witness reclassifies the input as feasible
// (unserved -- brake domain or solver family gap), otherwise it stays open.
int run_open_sweep(int count, unsigned seed) {
    std::mt19937 rng(seed);
    std::mt19937 probe_rng(seed ^ 0xA5A5A5A5u);
    std::uniform_real_distribution<double> vel(-8.0, 8.0);
    std::uniform_real_distribution<double> acc(-7.0, 7.0);
    std::uniform_real_distribution<double> vmax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> amax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> jexp(std::log(0.3), std::log(15.0));
    struct Sample6 { double v0, a0, vf, af, vmax, amax, jmax; };

    int opened = 0, witnessed = 0, in_box_witnessed = 0;
    int envelope_witnessed = 0, constructive_witnessed = 0;
    int in_box_open = 0, out_velocity_open = 0, out_acceleration_open = 0;
    int printed_open = 0, printed_in_box_open = 0;
    std::vector<Sample6> witness_ex;
    int face_witnessed = 0, interval_certified = 0, interval_conflicts = 0;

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

        if (result == Result::Working || ref_found || result == Result::ErrorInvalidInput) continue;
        if (necessarily_infeasible(pr, v0, a0, vf, af)) continue;
        // An open case: classify its entry-latching geometry before probing.
        ++opened;
        const bool in_box = std::abs(v0) <= vmax && std::abs(a0) <= amax
            && std::abs(vf) <= vmax && std::abs(af) <= amax;
        if (in_box) ++in_box_open;
        if (std::abs(v0) > vmax || std::abs(vf) > vmax) ++out_velocity_open;
        if (std::abs(a0) > amax || std::abs(af) > amax) ++out_acceleration_open;
        if (printed_open < 8 || (in_box && printed_in_box_open < 8)) {
            print_case(v0, a0, vf, af, vmax, amax, jmax);
            std::printf("OPEN-GEOMETRY %s\n", in_box ? "in-box" : "out-of-box");
            ++printed_open;
            if (in_box) ++printed_in_box_open;
        }
        const bool interval_cert = std::getenv("OPEN_INTERVAL")
            && entry_boundary_interval_certificate(pr, vf, af);
        if (interval_cert) ++interval_certified;

        Traj witness;
        double wdur = 0.0;
        bool found_witness = false;
        if (!std::getenv("OPEN_SKIP_DEEP")) {
            found_witness = deep_best(pr, v0, a0, vf, af, witness, wdur);
        }
        bool used_constructive = false;
        if (!found_witness && std::getenv("OPEN_CONSTRUCTIVE")) {
            found_witness = constructive_recovery_witness(pr, v0, a0, vf, af, witness, wdur);
            used_constructive = found_witness;
            if (used_constructive) ++constructive_witnessed;
        }
        bool used_envelope = false;
        if (!found_witness && std::getenv("OPEN_ENVELOPE")) {
            std::mt19937 envelope_rng(static_cast<unsigned>(probe_rng()) ^ static_cast<unsigned>(i * 0x9E3779B9u));
            found_witness = envelope_witness(pr, v0, a0, vf, af, witness, wdur, envelope_rng);
            used_envelope = found_witness;
            if (used_envelope) ++envelope_witnessed;
        }
        bool used_face = false;
        if (!found_witness && std::getenv("OPEN_FACES")) {
            found_witness = entry_face_witness(pr, v0, a0, vf, af, witness, wdur);
            used_face = found_witness;
            if (used_face) ++face_witnessed;
        }
        if (interval_cert && found_witness) ++interval_conflicts;
        if (found_witness) {
            ++witnessed;
            const bool witness_in_box = std::abs(v0) <= vmax && std::abs(a0) <= amax
                && std::abs(vf) <= vmax && std::abs(af) <= amax;
            if (witness_in_box) ++in_box_witnessed;
            if (witness_ex.size() < 12) {
                std::printf("WITNESS%s%s%s%s v0=%.9g a0=%.9g vf=%.9g af=%.9g vmax=%.6g amax=%.6g jmax=%.6g dur=%.6f segs:",
                            witness_in_box ? "-INBOX" : "", used_constructive ? "-CONSTRUCTIVE" : "", used_envelope ? "-ENVELOPE" : "", used_face ? "-FACE" : "", v0, a0, vf, af, vmax, amax, jmax, wdur);
                for (size_t si = 0; si < witness.times.size(); ++si) {
                    std::printf(" [%.6g s, j=%+.4g]", witness.times[si], witness.jerks[si]);
                }
                std::printf("\n");
            }
        }
    }

    std::printf("open-sweep(seed %u): %d inputs | open=%d (in-box=%d out-velocity=%d out-acceleration=%d) witnessed=%d (deep=%d constructive=%d envelope=%d face=%d in-box=%d) interval-certified=%d interval-conflicts=%d still-open=%d\n",
                seed, count, opened, in_box_open, out_velocity_open, out_acceleration_open, witnessed, witnessed - constructive_witnessed - envelope_witnessed - face_witnessed, constructive_witnessed, envelope_witnessed, face_witnessed, in_box_witnessed, interval_certified, interval_conflicts, opened - witnessed - interval_certified);
    return interval_conflicts == 0 ? 0 : 1;
}

} // namespace


// ---------------------------------------------------------------------------
// Position-interface reference probe.
//
// A numerical witness finder: multistart Nelder-Mead over the full seven
// phase durations per jerk-sign class, driving the exact-integration
// boundary residuals to zero with mild time pressure, then an exact
// validation gate (limits with entry latching, interior velocity extrema,
// target tolerances). Any accepted witness is hard evidence against solver
// optimality; absence of witnesses across many inputs is the closure
// evidence. This is deliberately numerical -- it is test tooling, and it
// must stay independent of the solver's algebra.

struct PosProblem {
    oracle::Limits lim;
    double j_max;
    double p0, v0, a0, pf, vf, af;
};

struct PosState { double p, v, a; };

static PosState pos_integrate(const double jerks[7], const double t[7], const PosState& s0) {
    PosState s = s0;
    for (int i = 0; i < 7; ++i) {
        const double dt = t[i];
        if (dt <= 0.0) continue;
        const double jj = jerks[i];
        s.p += dt * (s.v + dt * (s.a / 2 + dt * jj / 6));
        s.v += dt * (s.a + dt * jj / 2);
        s.a += dt * jj;
    }
    return s;
}

// Exact validation of a candidate position trajectory: nonnegative times,
// limits with entry latching (pre-entry, jerk is the only hard constraint),
// interior velocity extrema at acceleration zero crossings, target state.
static bool pos_validate(const double jerks[7], const double t[7], const PosProblem& pr,
                         std::vector<Violation>* reason) {
    double p = pr.p0, v = pr.v0, a = pr.a0;
    const oracle::Limits& lim = pr.lim;
    const auto inside = [&](double vv, double aa) {
        return vv <= lim.v_max + oracle::kLimitSlack && vv >= lim.v_min - oracle::kLimitSlack
            && aa <= lim.a_max + oracle::kLimitSlack && aa >= lim.a_min - oracle::kLimitSlack;
    };
    bool entered = inside(v, a);
    double t_sum = 0.0;

    for (int i = 0; i < 7; ++i) {
        const double dt = t[i];
        if (dt < -oracle::kLimitSlack) {
            if (reason) reason->push_back({"ref: negative duration", dt, 0.0});
            return false;
        }
        if (dt <= 0.0) continue;
        const double jj = jerks[i];

        double t_entry = std::numeric_limits<double>::infinity();
        if (entered) {
            t_entry = 0.0;
        } else {
            const auto consider = [&](double tt) {
                if (tt < 0.0 || tt > dt || tt >= t_entry) return;
                const double vv = v + tt * (a + tt * jj / 2);
                const double aa = a + tt * jj;
                if (inside(vv, aa)) t_entry = tt;
            };
            for (double bound : {lim.v_max, lim.v_min}) {
                const double c = v - bound;
                if (jj != 0.0) {
                    const double disc = a * a - 2 * jj * c;
                    if (disc >= 0.0) {
                        const double sq = std::sqrt(disc);
                        consider((-a + sq) / jj);
                        consider((-a - sq) / jj);
                    }
                } else if (a != 0.0) {
                    consider(-c / a);
                }
            }
            for (double bound : {lim.a_max, lim.a_min}) {
                if (jj != 0.0) consider((bound - a) / jj);
            }
            consider(dt);
        }

        if (jj != 0.0 && a * (a + dt * jj) < 0.0) {
            const double tz = -a / jj;
            if (tz > 0.0 && tz < dt && t_entry <= tz) {
                const double vz = v + tz * (a + tz * jj / 2);
                if (vz > lim.v_max + oracle::kLimitSlack) {
                    if (reason) reason->push_back({"ref: velocity above max (interior)", vz, lim.v_max});
                    return false;
                }
                if (vz < lim.v_min - oracle::kLimitSlack) {
                    if (reason) reason->push_back({"ref: velocity below min (interior)", vz, lim.v_min});
                    return false;
                }
            }
        }

        p += dt * (v + dt * (a / 2 + dt * jj / 6));
        v += dt * (a + dt * jj / 2);
        a += dt * jj;
        t_sum += dt;

        if (!entered && t_entry <= dt) entered = true;
        if (entered) {
            if (v > lim.v_max + oracle::kLimitSlack) {
                if (reason) reason->push_back({"ref: velocity above max", v, lim.v_max});
                return false;
            }
            if (v < lim.v_min - oracle::kLimitSlack) {
                if (reason) reason->push_back({"ref: velocity below min", v, lim.v_min});
                return false;
            }
            if (a > lim.a_max + oracle::kLimitSlack) {
                if (reason) reason->push_back({"ref: acceleration above max", a, lim.a_max});
                return false;
            }
            if (a < lim.a_min - oracle::kLimitSlack) {
                if (reason) reason->push_back({"ref: acceleration below min", a, lim.a_min});
                return false;
            }
        }
        if (t_sum > 1e12) {
            if (reason) reason->push_back({"ref: duration unbounded", t_sum, 0.0});
            return false;
        }
    }

    if (std::abs(v - pr.vf) > oracle::kTargetSlackRel * std::max(1.0, std::abs(pr.vf))) {
        if (reason) reason->push_back({"ref: target velocity missed", v, pr.vf});
        return false;
    }
    if (std::abs(a - pr.af) > oracle::kTargetSlackRel * std::max(1.0, std::abs(pr.af))) {
        if (reason) reason->push_back({"ref: target acceleration missed", a, pr.af});
        return false;
    }
    if (std::abs(p - pr.pf) > oracle::kTargetSlackRel * std::max(1.0, std::abs(pr.pf))) {
        if (reason) reason->push_back({"ref: target position missed", p, pr.pf});
        return false;
    }
    return true;
}

// Bounded Nelder-Mead, classic coefficients. Returns best point found.
static void nelder_mead(double (*fn)(const double*, void*), void* ctx, double* x, int n,
                        double step, int max_evals) {
    const double rho = 1.0, chi = 2.0, psi = 0.5, sigma = 0.5;
    std::vector<double> sim((n + 1) * n), fsim(n + 1), centroid(n), xr(n), xe(n), xc(n);
    for (int i = 0; i < n; ++i) sim[i] = x[i];
    for (int i = 0; i < n; ++i) {
        for (int k = 0; k < n; ++k) sim[(i + 1) * n + k] = x[k] + (k == i ? step : 0.0);
    }
    int evals = 0;
    const auto feval = [&](const double* pt) {
        ++evals;
        return fn(pt, ctx);
    };
    for (int i = 0; i <= n; ++i) fsim[i] = feval(&sim[i * n]);

    int iter = 0;
    while (evals < max_evals && iter < 4000) {
        ++iter;
        int i_lo = 0, i_hi = 0;
        for (int i = 1; i <= n; ++i) {
            if (fsim[i] < fsim[i_lo]) i_lo = i;
            if (fsim[i] > fsim[i_hi]) i_hi = i;
        }
        int i_hi2 = -1;
        for (int i = 0; i <= n; ++i) {
            if (i == i_hi) continue;
            if (i_hi2 == -1 || fsim[i] > fsim[i_hi2]) i_hi2 = i;
        }

        const double spread = std::abs(fsim[i_hi] - fsim[i_lo]);
        double size = 0.0;
        for (int k = 0; k < n; ++k) size = std::max(size, std::abs(sim[i_lo * n + k] - sim[i_hi * n + k]));
        if (spread <= 1e-14 && size <= 1e-12) break;

        for (int k = 0; k < n; ++k) {
            double c = 0.0;
            for (int i = 0; i <= n; ++i) {
                if (i == i_hi) continue;
                c += sim[i * n + k];
            }
            centroid[k] = c / n;
        }
        for (int k = 0; k < n; ++k) xr[k] = centroid[k] + rho * (centroid[k] - sim[i_hi * n + k]);
        const double fr = feval(xr.data());

        if (fr < fsim[i_lo]) {
            for (int k = 0; k < n; ++k) xe[k] = centroid[k] + chi * (xr[k] - centroid[k]);
            const double fe = feval(xe.data());
            if (fe < fr) {
                std::copy(xe.data(), xe.data() + n, &sim[i_hi * n]);
                fsim[i_hi] = fe;
            } else {
                std::copy(xr.data(), xr.data() + n, &sim[i_hi * n]);
                fsim[i_hi] = fr;
            }
            continue;
        }

        if (fr < fsim[i_hi2]) {
            std::copy(xr.data(), xr.data() + n, &sim[i_hi * n]);
            fsim[i_hi] = fr;
            continue;
        }

        const bool outside = fr < fsim[i_hi];
        for (int k = 0; k < n; ++k) {
            xc[k] = centroid[k] + (outside ? psi : -psi) * (sim[i_hi * n + k] - centroid[k]);
        }
        const double fc = feval(xc.data());
        if (fc < (outside ? fr : fsim[i_hi])) {
            std::copy(xc.data(), xc.data() + n, &sim[i_hi * n]);
            fsim[i_hi] = fc;
            continue;
        }

        for (int i = 0; i <= n; ++i) {
            if (i == i_lo) continue;
            for (int k = 0; k < n; ++k) sim[i * n + k] = sim[i_lo * n + k] + sigma * (sim[i * n + k] - sim[i_lo * n + k]);
            fsim[i] = feval(&sim[i * n]);
        }
    }
    int i_lo = 0;
    for (int i = 1; i <= n; ++i) {
        if (fsim[i] < fsim[i_lo]) i_lo = i;
    }
    std::copy(&sim[i_lo * n], &sim[i_lo * n] + n, x);
}

struct PosProbeCtx {
    const PosProblem* pr;
    const double* jerks;
    double wa, wv, wp;   // residual weights (inverse tolerances)
    double alpha;        // time pressure
};

static double pos_objective(const double* t, void* ctxp) {
    const PosProbeCtx& ctx = *static_cast<const PosProbeCtx*>(ctxp);
    double tt[7];
    double pen = 0.0, total = 0.0;
    for (int i = 0; i < 7; ++i) {
        tt[i] = t[i];
        if (tt[i] < 0.0) {
            pen += tt[i] * tt[i];
            tt[i] = 0.0;
        }
        total += tt[i];
    }
    const PosState e = pos_integrate(ctx.jerks, tt, {ctx.pr->p0, ctx.pr->v0, ctx.pr->a0});
    const double ra = e.a - ctx.pr->af;
    const double rv = e.v - ctx.pr->vf;
    const double rp = e.p - ctx.pr->pf;
    return (ra * ctx.wa) * (ra * ctx.wa) + (rv * ctx.wv) * (rv * ctx.wv)
        + (rp * ctx.wp) * (rp * ctx.wp) + ctx.alpha * total + 1e6 * pen;
}

// Solve the 3x3 system M x = b via the adjugate; false when singular.
static bool solve3(const double M[3][3], const double b[3], double out[3]) {
    const double det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
    if (std::abs(det) < 1e-300) return false;
    const double inv = 1.0 / det;
    double Minv[3][3];
    Minv[0][0] = (M[1][1] * M[2][2] - M[1][2] * M[2][1]) * inv;
    Minv[0][1] = (M[0][2] * M[2][1] - M[0][1] * M[2][2]) * inv;
    Minv[0][2] = (M[0][1] * M[1][2] - M[0][2] * M[1][1]) * inv;
    Minv[1][0] = (M[1][2] * M[2][0] - M[1][0] * M[2][2]) * inv;
    Minv[1][1] = (M[0][0] * M[2][2] - M[0][2] * M[2][0]) * inv;
    Minv[1][2] = (M[0][2] * M[1][0] - M[0][0] * M[1][2]) * inv;
    Minv[2][0] = (M[1][0] * M[2][1] - M[1][1] * M[2][0]) * inv;
    Minv[2][1] = (M[0][1] * M[2][0] - M[0][0] * M[2][1]) * inv;
    Minv[2][2] = (M[0][0] * M[1][1] - M[0][1] * M[1][0]) * inv;
    for (int i = 0; i < 3; ++i) {
        out[i] = Minv[i][0] * b[0] + Minv[i][1] * b[1] + Minv[i][2] * b[2];
    }
    return true;
}

// Gauss-Newton minimization over phase durations: drive the boundary
// residuals to zero while drifting along the constraint's null space toward
// shorter total time. Returns true when the iterate ends feasible within
// half the validator's target tolerances.
static bool pos_gn_minimize(const PosProblem& pr, const double jerks[7], double t[7],
                            int max_iters) {
    const auto resid = [&](const double tt[7], double rr[3]) {
        const PosState e = pos_integrate(jerks, tt, {pr.p0, pr.v0, pr.a0});
        rr[0] = e.a - pr.af;
        rr[1] = e.v - pr.vf;
        rr[2] = e.p - pr.pf;
    };
    const auto tol_of = [](double target_abs) {
        return oracle::kTargetSlackRel * std::max(1.0, std::abs(target_abs));
    };
    const double tol[3] = {tol_of(pr.af), tol_of(pr.vf), tol_of(pr.pf)};
    // Weights make the three residuals commensurate inside the merit.
    const double w[3] = {1.0 / tol[0], 1.0 / tol[1], 1.0 / tol[2]};

    double beta = 0.5;
    double r[3];
    resid(t, r);

    for (int it = 0; it < max_iters; ++it) {
        const double rnorm = std::sqrt((r[0] * w[0]) * (r[0] * w[0])
            + (r[1] * w[1]) * (r[1] * w[1]) + (r[2] * w[2]) * (r[2] * w[2]));
        if (rnorm < 0.05 && beta < 1e-3) break;

        // Finite-difference Jacobian (3x7).
        double J[3][7];
        for (int k = 0; k < 7; ++k) {
            const double h = 1e-6 * std::max(1.0, std::abs(t[k]));
            double tp[7];
            std::copy(t, t + 7, tp);
            tp[k] += h;
            double rp[3];
            resid(tp, rp);
            for (int i = 0; i < 3; ++i) J[i][k] = (rp[i] - r[i]) / h;
        }

        // Normal matrix with ridge; inverse via solve3 on unit vectors.
        double M[3][3];
        for (int i = 0; i < 3; ++i) {
            for (int k = 0; k < 3; ++k) {
                double s = (i == k) ? 1e-12 : 0.0;
                for (int m = 0; m < 7; ++m) s += J[i][m] * J[k][m];
                M[i][k] = s;
            }
        }
        double Minv[3][3];
        bool ok = true;
        for (int c = 0; c < 3 && ok; ++c) {
            double e[3] = {0.0, 0.0, 0.0};
            e[c] = 1.0;
            ok = solve3(M, e, Minv[c]);
        }
        if (!ok) break;

        // Minimum-norm feasibility correction: d_f = -J^T Minv r.
        double lam[3];
        solve3(M, r, lam);
        double d_f[7];
        for (int k = 0; k < 7; ++k) {
            d_f[k] = -(J[0][k] * lam[0] + J[1][k] * lam[1] + J[2][k] * lam[2]);
        }

        // Null-space time-reduction direction: d_n = -(I - J^T Minv J) 1.
        double d_t[7];
        for (int k = 0; k < 7; ++k) {
            double pj = 0.0;
            for (int i = 0; i < 3; ++i) {
                double row = 0.0;
                for (int q = 0; q < 3; ++q) row += Minv[i][q] * J[q][k];
                pj += J[i][k] * row;
            }
            d_t[k] = -(1.0 - pj);
        }

        // Backtracked combined step.
        double trial[7];
        bool improved = false;
        for (int bt = 0; bt < 14; ++bt) {
            for (int k = 0; k < 7; ++k) {
                trial[k] = std::max(0.0, t[k] + d_f[k] + beta * d_t[k]);
            }
            double r_new[3];
            resid(trial, r_new);
            const double nrm_new = std::sqrt((r_new[0] * w[0]) * (r_new[0] * w[0])
                + (r_new[1] * w[1]) * (r_new[1] * w[1]) + (r_new[2] * w[2]) * (r_new[2] * w[2]));

            double total_old = 0.0, total_new = 0.0;
            for (int k = 0; k < 7; ++k) {
                total_old += t[k];
                total_new += trial[k];
            }

            // Accept when feasibility improves, or holds while time shrinks.
            if (nrm_new < rnorm - 1e-15 || (nrm_new <= rnorm + 1e-12 && total_new < total_old - 1e-15)) {
                std::copy(trial, trial + 7, t);
                std::copy(r_new, r_new + 3, r);
                improved = true;
                break;
            }
            beta *= 0.5;
        }
        if (!improved) {
            beta *= 0.25;
            if (beta < 1e-6) break;
        } else if (beta < 0.4) {
            beta = std::min(0.5, beta * 2.0);
        }
    }

    resid(t, r);
    return std::abs(r[0]) <= 0.5 * tol[0] && std::abs(r[1]) <= 0.5 * tol[1]
        && std::abs(r[2]) <= 0.5 * tol[2];
}

struct PosProbeResult {
    bool feasible = false;
    double duration = std::numeric_limits<double>::infinity();
};

// Multistart probe per jerk-sign class: Gauss-Newton from structured,
// solver-seeded, and random starts; every endpoint passes the exact gate.
static PosProbeResult pos_probe_class(const PosProblem& pr, const double jerks[7],
                                      double t_max, unsigned seed, int starts,
                                      const double* solver_seed) {
    PosProbeResult out;
    std::mt19937 rng(seed);

    const auto try_point = [&](double t[7]) {
        if (!pos_gn_minimize(pr, jerks, t, 60)) return;
        if (pos_validate(jerks, t, pr, nullptr)) {
            double total = 0.0;
            for (int i = 0; i < 7; ++i) total += t[i];
            if (!out.feasible || total < out.duration) {
                out.feasible = true;
                out.duration = total;
            }
        }
    };

    std::uniform_real_distribution<double> uni(0.0, t_max);
    for (int s = 0; s < starts; ++s) {
        double t[7];
        if (s == 0 && solver_seed != nullptr) {
            std::copy(solver_seed, solver_seed + 7, t);
        } else if (s <= 1) {
            for (int i = 0; i < 7; ++i) t[i] = t_max / 8.0;
        } else {
            for (int i = 0; i < 7; ++i) t[i] = uni(rng);
        }
        try_point(t);
    }
    return out;
}

static PosProbeResult pos_probe(const PosProblem& pr, double t_max, unsigned seed,
                                const double* solver_seed) {
    const double j = pr.j_max;
    const double jerks_uddu[7] = {j, 0, -j, 0, -j, 0, j};
    const double jerks_udud[7] = {-j, 0, j, 0, j, 0, -j};
    PosProbeResult up = pos_probe_class(pr, jerks_uddu, t_max, seed, 16, solver_seed);
    PosProbeResult dn = pos_probe_class(pr, jerks_udud, t_max, seed + 7919, 16,
                                        solver_seed);
    PosProbeResult out;
    out.feasible = up.feasible || dn.feasible;
    out.duration = std::min(up.duration, dn.duration);
    return out;
}

static double pos_t_max(const PosProblem& pr) {
    const double pd = std::abs(pr.pf - pr.p0);
    const double vd = std::abs(pr.vf - pr.v0);
    const double ad = std::abs(pr.af - pr.a0);
    const double v_scale = std::max(0.5, std::min(std::abs(pr.lim.v_max), std::abs(pr.lim.v_min)));
    const double a_scale = std::max(0.05, std::abs(pr.lim.a_max));
    return 12.0 * (pd / v_scale + vd / a_scale + ad / std::max(0.05, pr.j_max) + 1.0);
}

int run_position_ref_sweep(int count, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> pos(-15.0, 15.0);
    std::uniform_real_distribution<double> vel(-8.0, 8.0);
    std::uniform_real_distribution<double> acc(-7.0, 7.0);
    std::uniform_real_distribution<double> vmax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> amax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> jexp(std::log(0.3), std::log(15.0));

    int clean = 0, slow = 0, missed = 0, unsolved = 0, rejected = 0;
    int slow_in_box = 0, missed_in_box = 0;
    int printed = 0;
    // Positive-control counters: how often the probe reproduces a feasible
    // solution at all, and how often it matches the solver within slack.
    int probe_feasible = 0, probe_matches_solver = 0, solver_working = 0;

    for (int i = 0; i < count; ++i) {
        const double p0 = pos(rng), v0 = vel(rng), a0 = acc(rng);
        const double pf = pos(rng), vf = vel(rng);
        const double v_max = vmax_dist(rng), a_max = amax_dist(rng);
        const double j_max = std::exp(jexp(rng));
        const double af = std::clamp(acc(rng), -0.99 * a_max, 0.99 * a_max);

        Ruckig<1> ruckig{0.005};
        InputParameter<1> inp;
        inp.control_interface = ControlInterface::Position;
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

        Trajectory<1> traj;
        const Result result = ruckig.calculate(inp, traj);
        if (result == Result::ErrorInvalidInput) {
            ++rejected;
            continue;
        }

        PosProblem pr;
        pr.lim = {v_max, -v_max, a_max, -a_max};
        pr.j_max = j_max;
        pr.p0 = p0; pr.v0 = v0; pr.a0 = a0;
        pr.pf = pf; pr.vf = vf; pr.af = af;

        const double t_max = pos_t_max(pr);
        const double solver_dur = (result == Result::Working) ? traj.get_duration() : 0.0;

        // Seed the probe with the solver's own phase times when available:
        // the probe then tests local optimality directly.
        double solver_seed[7];
        const double* solver_seed_ptr = nullptr;
        if (result == Result::Working) {
            const Profile& sp = traj.get_first_profiles()[0];
            for (size_t k = 0; k < 7; ++k) solver_seed[k] = sp.t[k];
            solver_seed_ptr = solver_seed;
        }

        const PosProbeResult probe = pos_probe(pr, t_max, seed * 1000003u + static_cast<unsigned>(i),
                                               solver_seed_ptr);

        const bool in_box = std::abs(v0) <= v_max && std::abs(a0) <= a_max
            && std::abs(vf) <= v_max && std::abs(af) <= a_max;

        if (result != Result::Working) {
            if (probe.feasible) {
                ++missed;
                if (in_box) ++missed_in_box;
                if (printed < 10) {
                    ++printed;
                    std::printf("MISSED-POS p0=%.10g v0=%.10g a0=%.10g pf=%.10g vf=%.10g af=%.10g vmax=%.10g amax=%.10g jmax=%.10g\n",
                                p0, v0, a0, pf, vf, af, v_max, a_max, j_max);
                    std::printf("    probe dur %.9g\n", probe.duration);
                }
            } else {
                ++unsolved;
            }
            continue;
        }

        ++solver_working;
        if (probe.feasible) {
            ++probe_feasible;
            if (probe.duration <= solver_dur * 1.02) ++probe_matches_solver;
        }
        if (probe.feasible && probe.duration < solver_dur * (1.0 - 0.02)) {
            ++slow;
            if (in_box) ++slow_in_box;
            if (printed < 10) {
                ++printed;
                std::printf("SLOW-POS solver=%.9g probe=%.9g ratio=%.4f p0=%.10g v0=%.10g a0=%.10g pf=%.10g vf=%.10g af=%.10g vmax=%.10g amax=%.10g jmax=%.10g\n",
                            solver_dur, probe.duration, probe.duration / solver_dur,
                            p0, v0, a0, pf, vf, af, v_max, a_max, j_max);
            }
        } else {
            ++clean;
        }
    }

    std::printf("position-ref sweep: %d inputs | clean=%d slow=%d (in-box %d) missed=%d (in-box %d) unsolved=%d rejected=%d | probe: feasible %d/%d working, matches-solver %d\n",
                count, clean, slow, slow_in_box, missed, missed_in_box, unsolved, rejected,
                probe_feasible, solver_working, probe_matches_solver);
    return 0;
}



// ---------------------------------------------------------------------------
// Second-order position reference (analytic): double integrator (p, v),
// accel in [-aMax, aMax], velocity box enforced throughout. Time-optimal
// structure is bang-bang with an optional velocity cruise; both orders are
// evaluated by 1-D golden-section over the up-leg duration, then validated
// against limits and target tolerances exactly.

static bool pso_validate(double p0, double v0, double a_up, double t_up,
                         double cruise, double a_down, double t_down,
                         double pf, double vf, const oracle::Limits& lim) {
    if (t_up < -1e-9 || t_down < -1e-9 || cruise < -1e-9) return false;
    const double tol_v = oracle::kTargetSlackRel * std::max(1.0, std::abs(vf));
    const double tol_p = oracle::kTargetSlackRel * std::max(1.0, std::abs(pf));

    // Piecewise-linear velocity: bounds hold iff every breakpoint holds.
    const double v_mid = v0 + a_up * t_up;
    const double v_end = v_mid + a_down * t_down;
    double p = p0;
    p += t_up * (v0 + a_up * t_up / 2);
    const double p_mid = p;
    p += cruise * v_mid;
    const double p_cruise_end = p;
    p += t_down * (v_mid + a_down * t_down / 2);

    for (double vv : {v0, v_mid, v_end}) {
        if (vv > lim.v_max + oracle::kLimitSlack || vv < lim.v_min - oracle::kLimitSlack) return false;
    }
    // Cruise velocity is v_mid (checked); up/down legs linear between ends.
    if (std::abs(v_end - vf) > tol_v) return false;
    if (std::abs(p - pf) > tol_p) return false;
    (void)p_mid; (void)p_cruise_end;
    return true;
}

static int run_position_second_ref_sweep(int count, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> pos(-15.0, 15.0);
    std::uniform_real_distribution<double> vel(-8.0, 8.0);
    std::uniform_real_distribution<double> vmax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> amax_dist(0.5, 10.0);

    int clean = 0, slow = 0, missed = 0, unsolved = 0, rejected = 0;
    int slow_in_box = 0;
    int printed = 0;

    for (int i = 0; i < count; ++i) {
        const double p0 = pos(rng), v0 = vel(rng);
        const double pf = pos(rng), vf = vel(rng);
        const double v_max = vmax_dist(rng), a_max = amax_dist(rng);

        Ruckig<1> ruckig{0.005};
        InputParameter<1> inp;
        inp.control_interface = ControlInterface::Position;
        inp.current_position[0] = p0;
        inp.current_velocity[0] = v0;
        inp.target_position[0] = pf;
        inp.target_velocity[0] = vf;
        inp.max_velocity[0] = v_max;
        inp.max_acceleration[0] = a_max;
        inp.min_acceleration = std::array<double, 1>{-a_max};
        inp.max_jerk[0] = std::numeric_limits<double>::infinity();

        Trajectory<1> traj;
        const Result result = ruckig.calculate(inp, traj);
        if (result == Result::ErrorInvalidInput) {
            ++rejected;
            continue;
        }

        const oracle::Limits lim{v_max, -v_max, a_max, -a_max};
        const double tol_v = oracle::kTargetSlackRel * std::max(1.0, std::abs(vf));
        const double tol_p = oracle::kTargetSlackRel * std::max(1.0, std::abs(pf));

        // Golden-section over the up-leg duration for both accel orders and
        // all cruise lengths via inner feasibility scan.
        const auto best_for_order = [&](double A) {
            const double q = (vf - v0) / A;             // u - w
            double best = std::numeric_limits<double>::infinity();
            const auto eval_at = [&](double u) {
                const double w = u - q;
                if (w < 0.0) return;
                // Cruise absorbs the position residual; find minimal |c|.
                const double v_mid = v0 + A * u;
                const double pd_no_cruise = v0 * u + A * u * u / 2
                    + (v0 + A * u) * w - A * w * w / 2;
                const double need = (pf - p0) - pd_no_cruise;
                if (std::abs(v_mid) < 1e-9) {
                    if (std::abs(need) > tol_p) return;
                    if (pso_validate(p0, v0, A, u, 0.0, -A, w, pf, vf, lim)) {
                        best = std::min(best, u + w);
                    }
                    return;
                }
                const double c = need / v_mid;
                if (c < -1e-9) return;
                if (pso_validate(p0, v0, A, u, std::max(0.0, c), -A, w, pf, vf, lim)) {
                    best = std::min(best, u + std::max(0.0, c) + w);
                }
            };
            // Scan u over a dense log-ish grid; structure is unimodal in T
            // away from degenerate corners, grid suffices for classification.
            const double u_hi = 4.0 * (std::abs(q) + 2.0 * std::abs(pf - p0) / std::max(0.05, std::abs(A) ) + 10.0);
            for (int k = 0; k <= 4000; ++k) {
                eval_at(u_hi * k / 4000.0);
            }
            return best;
        };

        double ref = std::numeric_limits<double>::infinity();
        ref = std::min(ref, best_for_order(a_max));
        ref = std::min(ref, best_for_order(-a_max));

        const bool in_box = std::abs(v0) <= v_max && std::abs(vf) <= v_max;

        if (result != Result::Working) {
            if (std::isfinite(ref)) {
                ++missed;
                if (printed < 8) {
                    ++printed;
                    std::printf("MISSED-POS2 p0=%.10g v0=%.10g pf=%.10g vf=%.10g vmax=%.10g amax=%.10g ref=%.9g\n",
                                p0, v0, pf, vf, v_max, a_max, ref);
                }
            } else {
                ++unsolved;
            }
            continue;
        }

        const double solver_dur = traj.get_duration();
        if (std::isfinite(ref) && ref < solver_dur * (1.0 - 0.02)) {
            ++slow;
            if (in_box) ++slow_in_box;
            if (printed < 8) {
                ++printed;
                std::printf("SLOW-POS2 solver=%.9g ref=%.9g p0=%.10g v0=%.10g pf=%.10g vf=%.10g vmax=%.10g amax=%.10g\n",
                            solver_dur, ref, p0, v0, pf, vf, v_max, a_max);
            }
        } else {
            ++clean;
        }
    }

    std::printf("position-second-ref sweep: %d inputs | clean=%d slow=%d (in-box %d) missed=%d unsolved=%d rejected=%d\n",
                count, clean, slow, slow_in_box, missed, unsolved, rejected);
    return 0;
}


// ---------------------------------------------------------------------------
// Multi-DoF synchronization sweep.
//
// Validates what nothing else does independently: (a) every DoF's
// Step-2-reconstructed profile satisfies its own limits and reaches its own
// target at the shared t_sync (exact validation over brake leg + main
// phases, entry latching); (b) duration consistency across DoFs; (c)
// minimality of t_sync -- when it exceeds the largest per-DoF minimum
// duration, a Gauss-Newton feasibility witness at fixed tf checks whether a
// smaller common time exists that the block intervals may have skipped.
// In-box inputs only: brake-domain composition is out of contract by
// decision.

// Physically-doomed state: even the fastest possible acceleration reduction
// forces a velocity excursion beyond the box (descent bound a^2 / (2*j)).
static bool sync_state_doomed(double v, double a, double v_max, double j_max) {
    if (a > 0.0 && v + a * a / (2 * j_max) > v_max + 1e-9) return true;
    if (a < 0.0 && v - a * a / (2 * j_max) < -v_max - 1e-9) return true;
    return false;
}

struct SyncProblem {
    bool has_position;
    double p0, v0, a0, pf, vf, af;
    double v_max, a_max, j_max;
};

static bool sync_inside(const SyncProblem& sp, double v, double a) {
    return v <= sp.v_max + oracle::kLimitSlack && v >= -sp.v_max - oracle::kLimitSlack
        && a <= sp.a_max + oracle::kLimitSlack && a >= -sp.a_max - oracle::kLimitSlack;
}

// Walks brake leg + main profile with entry latching; appends violations.
static void sync_validate_profile(const ruckig::Profile& prof, const SyncProblem& sp,
                                  std::vector<Violation>& out) {
    double p = sp.p0, v = sp.v0, a = sp.a0;
    bool entered = sync_inside(sp, v, a);

    const auto advance = [&](double dt, double jj) {
        if (dt <= 0.0) return;
        if (jj != 0.0 && a * (a + dt * jj) < 0.0 && entered) {
            const double tz = -a / jj;
            if (tz > 0.0 && tz < dt) {
                const double vz = v + tz * (a + tz * jj / 2);
                if (vz > sp.v_max + oracle::kLimitSlack || vz < -sp.v_max - oracle::kLimitSlack) {
                    out.push_back({"sync: velocity limit at interior extremum", vz, sp.v_max});
                }
            }
        }
        if (sp.has_position) {
            p += dt * (v + dt * (a / 2 + dt * jj / 6));
        }
        v += dt * (a + dt * jj / 2);
        a += dt * jj;
        if (!entered && sync_inside(sp, v, a)) entered = true;
        if (entered) {
            if (v > sp.v_max + oracle::kLimitSlack) out.push_back({"sync: velocity above max", v, sp.v_max});
            if (v < -sp.v_max - oracle::kLimitSlack) out.push_back({"sync: velocity below min", v, sp.v_max});
            if (a > sp.a_max + oracle::kLimitSlack) out.push_back({"sync: acceleration above max", a, sp.a_max});
            if (a < -sp.a_max - oracle::kLimitSlack) out.push_back({"sync: acceleration below min", a, sp.a_max});
        }
    };

    advance(prof.brake.t[0], prof.brake.j[0]);
    advance(prof.brake.t[1], prof.brake.j[1]);
    for (int i = 0; i < 7; ++i) {
        advance(prof.t[i], prof.j[i]);
    }

    if (std::abs(v - prof.vf) > oracle::kTargetSlackRel * std::max(1.0, std::abs(sp.vf))) {
        out.push_back({"sync: target velocity missed", v, prof.vf});
    }
    if (std::abs(a - prof.af) > oracle::kTargetSlackRel * std::max(1.0, std::abs(sp.af))) {
        out.push_back({"sync: target acceleration missed", a, prof.af});
    }
    if (sp.has_position && std::abs(p - prof.pf) > oracle::kTargetSlackRel * std::max(1.0, std::abs(sp.pf))) {
        out.push_back({"sync: target position missed", p, prof.pf});
    }
}

// Feasibility witness at fixed tf: Gauss-Newton on
//   [delta-a, delta-v, (delta-p), total - tf],
// then an exact limits walk over the found durations. Both jerk-sign
// classes are attempted.
static bool sync_feasible_at_tf(const SyncProblem& sp, double tf,
                                const double* seed_t, unsigned rng_seed) {
    double class_jerks[2][7] = {
        {sp.j_max, 0, -sp.j_max, 0, -sp.j_max, 0, sp.j_max},
        {-sp.j_max, 0, sp.j_max, 0, sp.j_max, 0, -sp.j_max},
    };
    const int n_res = sp.has_position ? 4 : 3;
    const auto resid = [&](const double tt[7], const double jr[7], double rr[]) {
        double p = sp.p0, v = sp.v0, a = sp.a0, total = 0.0;
        for (int i = 0; i < 7; ++i) {
            const double dt = tt[i];
            if (dt <= 0.0) continue;
            const double jj = jr[i];
            if (sp.has_position) {
                p += dt * (v + dt * (a / 2 + dt * jj / 6));
            }
            v += dt * (a + dt * jj / 2);
            a += dt * jj;
            total += dt;
        }
        rr[0] = a - sp.af;
        rr[1] = v - sp.vf;
        int c = 2;
        if (sp.has_position) rr[c++] = p - sp.pf;
        rr[c] = total - tf;
    };
    const auto tol_of = [](double x) { return oracle::kTargetSlackRel * std::max(1.0, std::abs(x)); };
    const double tol_time = 1e-4 * std::max(1.0, tf);
    const double res_tol[4] = {tol_of(sp.af), tol_of(sp.vf),
        sp.has_position ? tol_of(sp.pf) : tol_time, tol_time};
    double w[4];
    for (int i = 0; i < n_res; ++i) w[i] = 1.0 / res_tol[i];

    std::mt19937 rng(rng_seed);
    std::uniform_real_distribution<double> jitter(-0.03, 0.03);

    for (int cls = 0; cls < 2; ++cls) {
        for (int attempt = 0; attempt < 5; ++attempt) {
            double t[7];
            if (attempt == 0 && seed_t != nullptr) {
                const double total = std::accumulate(seed_t, seed_t + 7, 0.0);
                const double scale = tf / std::max(1e-9, total);
                for (int k = 0; k < 7; ++k) t[k] = std::max(0.0, seed_t[k] * scale);
            } else {
                for (int k = 0; k < 7; ++k) {
                    t[k] = (class_jerks[cls][k] != 0.0)
                        ? tf * std::max(0.02, 0.25 + (attempt - 1) * 0.12 + jitter(rng))
                        : 0.0;
                }
            }

            double r[4];
            for (int it = 0; it < 60; ++it) {
                resid(t, class_jerks[cls], r);
                double wn = 0.0;
                for (int i = 0; i < n_res; ++i) wn += (r[i] * w[i]) * (r[i] * w[i]);
                if (wn < 1e-20) break;

                double J[4][7];
                for (int k = 0; k < 7; ++k) {
                    const double h = 1e-6 * std::max(1.0, std::abs(t[k]));
                    double tp[7];
                    std::copy(t, t + 7, tp);
                    tp[k] += h;
                    double rp[4];
                    resid(tp, class_jerks[cls], rp);
                    for (int i = 0; i < n_res; ++i) J[i][k] = (rp[i] - r[i]) / h;
                }

                // Normal matrix + Gaussian elimination with partial pivoting.
                // Augmented: normal matrix | rhs | identity -> 2*n_res+1 cols.
                double A[4][9];
                for (int i = 0; i < n_res; ++i) {
                    for (int k = 0; k < n_res; ++k) {
                        double s = (i == k) ? 1e-12 : 0.0;
                        for (int m = 0; m < 7; ++m) s += J[i][m] * J[k][m];
                        A[i][k] = s;
                    }
                    A[i][n_res] = r[i];
                    for (int k = 0; k < n_res; ++k) A[i][n_res + 1 + k] = (i == k) ? 1.0 : 0.0;
                }
                bool ok = true;
                for (int col = 0; col < n_res && ok; ++col) {
                    int piv = col;
                    for (int row = col + 1; row < n_res; ++row) {
                        if (std::abs(A[row][col]) > std::abs(A[piv][col])) piv = row;
                    }
                    if (std::abs(A[piv][col]) < 1e-300) { ok = false; break; }
                    if (piv != col) {
                        for (int k = 0; k < 2 * n_res; ++k) std::swap(A[col][k], A[piv][k]);
                    }
                    const double inv = 1.0 / A[col][col];
                    for (int k = 0; k < 2 * n_res; ++k) A[col][k] *= inv;
                    for (int row = 0; row < n_res; ++row) {
                        if (row == col) continue;
                        const double fct = A[row][col];
                        for (int k = 0; k < 2 * n_res; ++k) A[row][k] -= fct * A[col][k];
                    }
                }
                if (!ok) break;

                // d = -J^T Minv r via the inverse assembled in A[.., n_res+1..].
                double Minv[4][4];
                for (int i = 0; i < n_res; ++i) {
                    for (int k = 0; k < n_res; ++k) Minv[i][k] = A[i][n_res + 1 + k];
                }
                double lam[4];
                for (int i = 0; i < n_res; ++i) {
                    lam[i] = 0.0;
                    for (int k = 0; k < n_res; ++k) lam[i] += Minv[i][k] * r[k];
                }

                bool finite = true;
                double t_new[7];
                for (int k = 0; k < 7; ++k) {
                    double d = 0.0;
                    for (int i = 0; i < n_res; ++i) d -= J[i][k] * lam[i];
                    t_new[k] = std::max(0.0, t[k] + d);
                    if (!std::isfinite(t_new[k])) finite = false;
                }
                if (!finite) break;

                double r_new[4];
                resid(t_new, class_jerks[cls], r_new);

                bool conv = true;
                for (int i = 0; i < n_res; ++i) {
                    if (std::abs(r_new[i]) > 0.3 * res_tol[i]) conv = false;
                }
                if (conv) {
                    // Exact gate: limits walk over these durations.
                    double p = sp.p0, v = sp.v0, a = sp.a0, total = 0.0;
                    bool entered = sync_inside(sp, v, a);
                    bool limits_ok = true;
                    for (int k = 0; k < 7 && limits_ok; ++k) {
                        const double dt = t_new[k];
                        if (dt <= 0.0) continue;
                        const double jj = class_jerks[cls][k];
                        if (jj != 0.0 && a * (a + dt * jj) < 0.0 && entered) {
                            const double tz = -a / jj;
                            if (tz > 0.0 && tz < dt) {
                                const double vz = v + tz * (a + tz * jj / 2);
                                if (vz > sp.v_max + oracle::kLimitSlack || vz < -sp.v_max - oracle::kLimitSlack) {
                                    limits_ok = false;
                                }
                            }
                        }
                        if (sp.has_position) p += dt * (v + dt * (a / 2 + dt * jj / 6));
                        v += dt * (a + dt * jj / 2);
                        a += dt * jj;
                        total += dt;
                        if (!entered && sync_inside(sp, v, a)) entered = true;
                        if (entered && !sync_inside(sp, v, a)) limits_ok = false;
                    }
                    if (limits_ok && std::abs(total - tf) <= 1e-6 * std::max(1.0, tf)
                        && std::abs(v - sp.vf) <= tol_of(sp.vf)
                        && std::abs(a - sp.af) <= tol_of(sp.af)
                        && (!sp.has_position || std::abs(p - sp.pf) <= tol_of(sp.pf))) {
                        return true;
                    }
                    break;
                }

                std::copy(t_new, t_new + 7, t);
                std::copy(r_new, r_new + 4, r);
            }
        }
    }
    return false;
}


template<size_t DOFs>
int run_sync_sweep_t(int count, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> pos(-10.0, 10.0);
    std::uniform_real_distribution<double> vmax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> amax_dist(0.5, 10.0);
    std::uniform_real_distribution<double> jexp(std::log(0.3), std::log(15.0));

    int total = 0, errors = 0, violation_inputs = 0, rejected = 0;
    int non_tight = 0, probe_smaller = 0, brake_domain = 0;
    std::map<int, int> err_codes;
    int err_all_ref = 0, err_partial_ref = 0, err_consistent = 0, err_no_common_tf = 0;
    double max_gap = 0.0;

    for (int i = 0; i < count; ++i) {
        Ruckig<DOFs> ruckig{0.005};
        InputParameter<DOFs> inp;
        inp.synchronization = Synchronization::Time;
        const bool is_position = (i % 2 == 0);
        inp.control_interface = is_position ? ControlInterface::Position : ControlInterface::Velocity;

        SyncProblem sp[DOFs];
        for (size_t d = 0; d < DOFs; ++d) {
            const double v_max = vmax_dist(rng);
            const double a_max = amax_dist(rng);
            const double j_max = std::exp(jexp(rng));
            sp[d].has_position = is_position;
            sp[d].v_max = v_max;
            sp[d].a_max = a_max;
            sp[d].j_max = j_max;
            std::uniform_real_distribution<double> vdd(-0.8 * v_max, 0.8 * v_max);
            std::uniform_real_distribution<double> add(-0.8 * a_max, 0.8 * a_max);
            sp[d].v0 = vdd(rng);
            sp[d].vf = vdd(rng);
            sp[d].a0 = add(rng);
            sp[d].af = add(rng) * (0.99 / 0.8);
            inp.max_velocity[d] = v_max;
            inp.max_acceleration[d] = a_max;
            inp.min_acceleration = std::array<double, DOFs>{};
            for (size_t k = 0; k < DOFs; ++k) {
                inp.min_acceleration.value()[k] = -inp.max_acceleration[k];
            }
            inp.max_jerk[d] = j_max;
            if (is_position) {
                sp[d].p0 = pos(rng);
                sp[d].pf = pos(rng);
                inp.current_position[d] = sp[d].p0;
                inp.target_position[d] = sp[d].pf;
            } else {
                sp[d].p0 = 0.0;
                sp[d].pf = 0.0;
            }
            inp.current_velocity[d] = sp[d].v0;
            inp.current_acceleration[d] = sp[d].a0;
            inp.target_velocity[d] = sp[d].vf;
            inp.target_acceleration[d] = sp[d].af;
        }

        bool any_doomed_pre = false;
        for (size_t d = 0; d < DOFs; ++d) {
            any_doomed_pre |= sync_state_doomed(sp[d].v0, sp[d].a0, sp[d].v_max, sp[d].j_max)
                || sync_state_doomed(sp[d].vf, sp[d].af, sp[d].v_max, sp[d].j_max)
                || std::abs(sp[d].a0) > sp[d].a_max + 1e-9
                || std::abs(sp[d].af) > sp[d].a_max + 1e-9;
        }

        Trajectory<DOFs> traj;
        const Result result = ruckig.calculate(inp, traj);
        ++total;
        if (result == Result::ErrorInvalidInput) {
            ++rejected;
            continue;
        }
        if (result != Result::Working) {
            if (any_doomed_pre) {
                ++brake_domain;
            } else {
                ++errors;
                err_codes[static_cast<int>(result)]++;
                // Attribute: is there a COMMON tf where every DoF has a
                // valid profile? Per-DoF solvability alone is not enough --
                // the intersection of feasible-duration sets may be empty.
                bool all_ref = true;
                bool any_ref = false;
                double lb_all = 0.0;
                for (size_t d = 0; d < DOFs; ++d) {
                    RefProblem rp{{sp[d].v_max, -sp[d].v_max, sp[d].a_max, -sp[d].a_max}, sp[d].j_max};
                    Traj ref_traj;
                    double ref_dur = 0.0;
                    const bool found = reference_best(rp, sp[d].v0, sp[d].a0, sp[d].vf, sp[d].af,
                                                      ref_traj, ref_dur);
                    all_ref &= found;
                    any_ref |= found;
                    if (found) lb_all = std::max(lb_all, ref_dur);
                }

                bool common_tf = false;
                if (all_ref) {
                    const double horizon = lb_all * 4.0 + 10.0;
                    double tfv = lb_all;
                    while (tfv <= horizon && !common_tf) {
                        bool all_ok = true;
                        for (size_t d = 0; d < DOFs && all_ok; ++d) {
                            all_ok = sync_feasible_at_tf(sp[d], tfv, nullptr,
                                seed * 104729u + static_cast<unsigned>(i) * 17u + static_cast<unsigned>(d));
                        }
                        common_tf = all_ok;
                        tfv += std::max(0.05, lb_all * 0.02);
                    }
                }

                if (all_ref && common_tf) {
                    ++err_all_ref;
                    if (err_all_ref <= 3) {
                        std::printf("DEFECT-CANDIDATE result=%d\n", static_cast<int>(result));
                        for (size_t d = 0; d < DOFs; ++d) {
                            std::printf("  dof %zu: v0=%.17g a0=%.17g vf=%.17g af=%.17g vmax=%.17g amax=%.17g jmax=%.17g\n",
                                d, sp[d].v0, sp[d].a0, sp[d].vf, sp[d].af, sp[d].v_max, sp[d].a_max, sp[d].j_max);
                        }
                    }
                } else if (all_ref) {
                    ++err_no_common_tf;
                } else if (any_ref) {
                    ++err_partial_ref;
                } else {
                    ++err_consistent;
                }
                if (errors <= 3) {
                std::printf("ERR-CASE result=%d\n", static_cast<int>(result));
                    for (size_t d = 0; d < DOFs; ++d) {
                        std::printf("  dof %zu: v0=%.17g a0=%.17g vf=%.17g af=%.17g vmax=%.17g amax=%.17g jmax=%.17g tmin=%.9g\n",
                            d, sp[d].v0, sp[d].a0, sp[d].vf, sp[d].af, sp[d].v_max, sp[d].a_max, sp[d].j_max,
                            traj.get_independent_min_durations()[d]);
                    }
                }
            }
            continue;
        }

        const double t_sync = traj.get_duration();
        bool any_violation = false;
        double lb = 0.0;
        bool any_brake = false;
        bool any_doomed = any_doomed_pre;
        for (size_t d = 0; d < DOFs; ++d) {
            const Profile& prof = traj.get_first_profiles()[d];

            // Strict validation away from the brake domain only; doomed
            // states receive brake responses by design.
            if (!any_doomed) {
                std::vector<Violation> vv;
                sync_validate_profile(prof, sp[d], vv);
                if (!vv.empty()) any_violation = true;
            }
            const double dur_d = prof.brake.duration + prof.t_sum.back();
            if (std::abs(dur_d - t_sync) > 1e-6 * std::max(1.0, t_sync)) {
                any_violation = true;
            }
            lb = std::max(lb, traj.get_independent_min_durations()[d]);
            if (prof.brake.duration > 0.0) any_brake = true;
        }
        if (any_doomed) ++brake_domain;
        else if (any_violation) {
            ++violation_inputs;
        }

        if (any_brake || t_sync <= lb + 1e-9) continue;
        ++non_tight;

        const auto all_feasible_at = [&](double tf) {
            for (size_t d = 0; d < DOFs; ++d) {
                if (!sync_feasible_at_tf(sp[d], tf,
                        traj.get_first_profiles()[d].t.data(),
                        seed * 7919u + static_cast<unsigned>(i) * 131u + static_cast<unsigned>(d))) {
                    return false;
                }
            }
            return true;
        };

        if (all_feasible_at(t_sync - 1e-9)) continue;

        double best_feasible = std::numeric_limits<double>::infinity();
        bool found = false;
        const int grid_n = 8;
        for (int k = 1; k <= grid_n && !found; ++k) {
            const double cand = lb + (t_sync - lb) * (k / static_cast<double>(grid_n)) * 0.999;
            if (all_feasible_at(cand)) {
                best_feasible = cand;
                found = true;
            }
        }
        if (found) {
            double low_infeasible = lb;
            double high_feasible = best_feasible;
            for (int it = 0; it < 10; ++it) {
                const double mid = 0.5 * (low_infeasible + high_feasible);
                if (t_sync - mid < 1e-12 || mid <= lb + 1e-12) break;
                if (all_feasible_at(mid)) high_feasible = mid;
                else low_infeasible = mid;
            }
            const double gap = t_sync - high_feasible;
            if (gap > max_gap) max_gap = gap;
            if (gap > std::max(1e-3, 1e-3 * t_sync)) {
                ++probe_smaller;
                if (probe_smaller <= 3) {
                    std::printf("OVER-BLOCK t_sync=%.9g feasible-tf=%.9g lb=%.9g\n", t_sync, high_feasible, lb);
                    for (size_t d = 0; d < DOFs; ++d) {
                        std::printf("  dof %zu: v0=%.17g a0=%.17g vf=%.17g af=%.17g p0=%.17g pf=%.17g vmax=%.17g amax=%.17g jmax=%.17g tmin=%.9g\n",
                            d, sp[d].v0, sp[d].a0, sp[d].vf, sp[d].af, sp[d].p0, sp[d].pf,
                            sp[d].v_max, sp[d].a_max, sp[d].j_max,
                            traj.get_independent_min_durations()[d]);
                    }
                }
            }
        }
    }

    std::printf("sync sweep (%zu DoF): %d inputs | rejected=%d errors=%d violation-inputs=%d brake-domain=%d | non-tight=%d smaller-tf-found=%d max-gap=%.6g\n",
                static_cast<size_t>(DOFs), total, rejected, errors, violation_inputs,
                brake_domain, non_tight, probe_smaller, max_gap);
    for (const auto& [code, n] : err_codes) {
        std::printf("  err code %d: %d\n", code, n);
    }
    std::printf("  error attribution: common-tf-exists=%d all-solve-no-common-tf=%d partial-ref=%d consistent-refusal=%d\n",
                err_all_ref, err_no_common_tf, err_partial_ref, err_consistent);
    return violation_inputs == 0 ? 0 : 1;
}

int run_sync_sweep(int count, unsigned seed, int dofs) {
    if (dofs == 2) return run_sync_sweep_t<2>(count, seed);
    if (dofs == 3) return run_sync_sweep_t<3>(count, seed);
    std::printf("unsupported DOFS %d\n", dofs);
    return 1;
}


int main(int argc, char* argv[]) {
    if (argc >= 2 && std::strcmp(argv[1], "--sweep-open") == 0) {
        const int count = (argc >= 3) ? std::atoi(argv[2]) : 200;
        const unsigned sd = (argc >= 4) ? static_cast<unsigned>(std::atoi(argv[3])) : 42u;
        return run_open_sweep(count, sd);
    }

    if (argc >= 2 && std::strcmp(argv[1], "--case") == 0 && argc >= 9) {
        return run_case(atof(argv[2]), atof(argv[3]), atof(argv[4]), atof(argv[5]),
                        atof(argv[6]), atof(argv[7]), atof(argv[8]));
    }
    if (argc >= 2 && std::strcmp(argv[1], "--deep-case") == 0 && argc >= 9) {
        return run_deep_case(atof(argv[2]), atof(argv[3]), atof(argv[4]), atof(argv[5]),
                             atof(argv[6]), atof(argv[7]), atof(argv[8]));
    }

    if (argc >= 2 && std::strcmp(argv[1], "--entry-case") == 0) {
        return run_entry_case();
    }
    if (argc >= 2 && std::strcmp(argv[1], "--sweep-sync") == 0) {
        const int count = (argc >= 3) ? std::atoi(argv[2]) : 500;
        const unsigned seed = (argc >= 4) ? static_cast<unsigned>(std::atoi(argv[3])) : 42u;
        const int dofs = (argc >= 5) ? std::atoi(argv[4]) : 2;
        return run_sync_sweep(count, seed, dofs);
    }
    if (argc >= 2 && std::strcmp(argv[1], "--sweep-position2-ref") == 0) {
        const int count = (argc >= 3) ? std::atoi(argv[2]) : 1000;
        const unsigned seed = (argc >= 4) ? static_cast<unsigned>(std::atoi(argv[3])) : 42u;
        return run_position_second_ref_sweep(count, seed);
    }
    if (argc >= 2 && std::strcmp(argv[1], "--sweep-position-ref") == 0) {
        const int count = (argc >= 3) ? std::atoi(argv[2]) : 1000;
        const unsigned seed = (argc >= 4) ? static_cast<unsigned>(std::atoi(argv[3])) : 42u;
        return run_position_ref_sweep(count, seed);
    }
    if (argc >= 2 && std::strcmp(argv[1], "--sweep") == 0) {
        const int count = (argc >= 3) ? std::atoi(argv[2]) : 200;
        const unsigned sd = (argc >= 4) ? static_cast<unsigned>(std::atoi(argv[3])) : 42u;
        return run_sweep(count, sd);
    }
    std::printf("usage:\n  reference-enumerator --sweep N SEED\n  reference-enumerator --sweep-position-ref N SEED\n  reference-enumerator --case v0 a0 vf af vmax amax jmax\n");
    return 0;
}
