// Latency benchmark for the closed control loop.
//
// `benchmark_target.cpp` measures `calculate()` on sampled inputs. That is one
// of the two regimes the library runs in, and not the one a robot spends its
// time in: a controller calls `update()` once per cycle, and a motion is one
// calculation followed by thousands of cycles that only sample the trajectory
// already in hand. Which regime a caller is in is decided by how often the
// target changes, so both are covered here -- following waypoints to
// completion, and re-issuing a target every cycle.
//
// The limits are the real Franka joint and Cartesian limits, where jerk stands
// 300 to 500 times above acceleration and every profile runs into both the
// acceleration and the velocity limit. That is a different corner of the
// parameter space from log-uniform random limits, and the two do not rank the
// library's hot spots the same way.
//
// Latency is reported as percentiles rather than a mean and a maximum: the mean
// hides which regime a cycle was in, and the per-run maximum is dominated by
// scheduler noise. Correctness is asserted by `test_control_loop.cpp`, which
// drives the same loop; what is printed here beside the timings is only enough
// to confirm the loop did what it was supposed to.
//
// Usage: benchmark-control-loop [runs] [seed], with LOOP_ONLY set to a
// comma-separated list of workload names to restrict the run.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include <ruckig/ruckig.hpp>

using namespace ruckig;

constexpr size_t DOFs = 7;
constexpr double control_rate = 0.001;

using Vec = std::array<double, DOFs>;

// Franka Emika Panda joint limits, as franky defaults them.
const Vec panda_v {2.62, 2.62, 2.62, 2.62, 5.26, 4.18, 5.26};
const Vec panda_a {10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0};
const Vec panda_j {5000.0, 5000.0, 5000.0, 5000.0, 5000.0, 5000.0, 5000.0};

// Franka Research 3.
const Vec fer_v {2.175, 2.175, 2.175, 2.175, 2.61, 2.61, 2.61};
const Vec fer_a {15.0, 7.5, 10.0, 12.5, 15.0, 20.0, 20.0};
const Vec fer_j {7500.0, 3750.0, 5000.0, 6250.0, 7500.0, 10000.0, 10000.0};

// Cartesian: x y z, then rx ry rz, then the elbow.
const Vec cart_v {3.0, 3.0, 3.0, 2.5, 2.5, 2.5, 2.62};
const Vec cart_a {9.0, 9.0, 9.0, 17.0, 17.0, 17.0, 10.0};
const Vec cart_j {4500.0, 4500.0, 4500.0, 8500.0, 8500.0, 8500.0, 5000.0};

// Panda joint position limits, for keeping the sampled waypoints reachable.
const Vec q_min {-2.8973, -1.7628, -2.8973, -3.0718, -2.8973, -0.0175, -2.8973};
const Vec q_max { 2.8973,  1.7628,  2.8973, -0.0698,  2.8973,  3.7525,  2.8973};

struct Latency {
    std::vector<float> us;
    void add(double v) { us.push_back((float) v); }
    double pct(double p) {
        if (us.empty()) return 0.0;
        std::sort(us.begin(), us.end());
        const size_t i = std::min(us.size() - 1, (size_t) (p * us.size()));
        return us[i];
    }
    double mean() const {
        double s = 0.0;
        for (float v: us) s += v;
        return us.empty() ? 0.0 : s / us.size();
    }
};

struct Stats {
    long ticks {0}, recalculations {0}, runs {0};
    long failures {0};          // result < 0 on a tick
    long unfinished {0};        // ran out of ticks before Finished
    long nonfinite {0};
    double worst_v_excess {0.0}, worst_a_excess {0.0}, worst_j_excess {0.0};
    double worst_realized_j {0.0};
    double worst_rest_error {0.0};   // |p - target| / travel, rest-to-rest waypoints
    Latency all, recalc, sample;
    std::vector<int> results;

    void record_result(Result r) {
        if (r == Result::Working || r == Result::Finished) return;
        ++failures;
        if (std::find(results.begin(), results.end(), (int) r) == results.end()) {
            results.push_back((int) r);
        }
    }
};

static volatile unsigned char sink;

struct Waypoint {
    Vec target_position, target_velocity;
    double dynamics_factor;
};

struct Motion {
    Vec start_position, start_velocity, start_acceleration;
    std::vector<Waypoint> waypoints;
    Vec vmax, amax, jmax;
    //! Ticks between retargets; 0 means "follow each waypoint to completion".
    int retarget_period {0};
};

//! Drive one motion through ruckig, one control tick at a time.
void run_motion(const Motion& m, Stats& s, int max_ticks) {
    Ruckig<DOFs> otg {control_rate};
    InputParameter<DOFs> input;
    OutputParameter<DOFs> output;

    input.current_position = m.start_position;
    input.current_velocity = m.start_velocity;
    input.current_acceleration = m.start_acceleration;

    Vec prev_acceleration = m.start_acceleration;
    // Envelope: a lowered limit does not make the state the robot is already in
    // a violation, so the bound to test against is the larger of the two.
    Vec env_v = m.start_velocity, env_a = m.start_acceleration;
    for (size_t d = 0; d < DOFs; ++d) {
        env_v[d] = std::abs(env_v[d]);
        env_a[d] = std::abs(env_a[d]);
    }

    size_t waypoint = 0;
    int ticks = 0, since_retarget = 0;
    bool finished_all = false;

    while (ticks < max_ticks) {
        const Waypoint* wp = &m.waypoints[waypoint];
        input.target_position = wp->target_position;
        input.target_velocity = wp->target_velocity;
        input.target_acceleration = Vec {};
        for (size_t d = 0; d < DOFs; ++d) {
            input.max_velocity[d] = wp->dynamics_factor * m.vmax[d];
            input.max_acceleration[d] = wp->dynamics_factor * m.amax[d];
            input.max_jerk[d] = wp->dynamics_factor * m.jmax[d];
            env_v[d] = std::max(env_v[d], input.max_velocity[d]);
            env_a[d] = std::max(env_a[d], input.max_acceleration[d]);
        }

        const auto start = std::chrono::steady_clock::now();
        const Result result = otg.update(input, output);
        const auto stop = std::chrono::steady_clock::now();
        const double us = std::chrono::duration<double, std::micro>(stop - start).count();

        ++ticks;
        ++s.ticks;
        s.all.add(us);
        if (output.new_calculation) {
            ++s.recalculations;
            s.recalc.add(us);
        } else {
            s.sample.add(us);
        }

        s.record_result(result);
        if (result < 0) {
            ++s.runs;
            ++s.unfinished;
            return;  // franky throws here, so the motion is over
        }

        for (size_t d = 0; d < DOFs; ++d) {
            if (!std::isfinite(output.new_position[d]) || !std::isfinite(output.new_velocity[d])
                || !std::isfinite(output.new_acceleration[d]) || !std::isfinite(output.new_jerk[d])) {
                ++s.nonfinite;
                continue;
            }
            const double jmax = wp->dynamics_factor * m.jmax[d];
            s.worst_v_excess = std::max(s.worst_v_excess, (std::abs(output.new_velocity[d]) - env_v[d]) / env_v[d]);
            s.worst_a_excess = std::max(s.worst_a_excess, (std::abs(output.new_acceleration[d]) - env_a[d]) / env_a[d]);
            s.worst_j_excess = std::max(s.worst_j_excess, (std::abs(output.new_jerk[d]) - jmax) / jmax);
            const double realized = std::abs(output.new_acceleration[d] - prev_acceleration[d]) / control_rate;
            s.worst_realized_j = std::max(s.worst_realized_j, (realized - jmax) / jmax);
        }
        prev_acceleration = output.new_acceleration;

        output.pass_to_input(input);
        sink ^= (unsigned char) (long long) output.new_position[0];

        ++since_retarget;
        const bool retarget = m.retarget_period > 0 && since_retarget >= m.retarget_period;
        if (result == Result::Finished || retarget) {
            if (result == Result::Finished) {
                bool at_rest = true;
                for (size_t d = 0; d < DOFs; ++d) {
                    if (wp->target_velocity[d] != 0.0) at_rest = false;
                }
                if (at_rest) {
                    double travel = 0.0, err = 0.0;
                    for (size_t d = 0; d < DOFs; ++d) {
                        travel = std::max(travel, std::abs(wp->target_position[d] - m.start_position[d]));
                        err = std::max(err, std::abs(output.new_position[d] - wp->target_position[d]));
                    }
                    s.worst_rest_error = std::max(s.worst_rest_error, err / std::max(travel, 1e-3));
                }
            }
            since_retarget = 0;
            ++waypoint;
            if (waypoint == m.waypoints.size()) {
                if (result == Result::Finished) {
                    finished_all = true;
                    break;
                }
                waypoint = 0;  // retargeting: cycle through the waypoints
            }
        }
    }

    ++s.runs;
    if (!finished_all) ++s.unfinished;
}

enum class Kind { JointPanda, JointFer, Cartesian };

Motion sample_motion(std::mt19937& gen, Kind kind, int waypoints, bool vary_dynamics,
                     bool start_in_motion, int retarget_period, double over_limit = 0.5) {
    Motion m;
    std::uniform_real_distribution<double> u01 {0.0, 1.0};

    switch (kind) {
        case Kind::JointPanda: m.vmax = panda_v; m.amax = panda_a; m.jmax = panda_j; break;
        case Kind::JointFer:   m.vmax = fer_v;   m.amax = fer_a;   m.jmax = fer_j;   break;
        case Kind::Cartesian:  m.vmax = cart_v;  m.amax = cart_a;  m.jmax = cart_j;  break;
    }
    m.retarget_period = retarget_period;

    const bool joint = (kind != Kind::Cartesian);
    auto sample_position = [&](size_t d) {
        if (joint) {
            return q_min[d] + u01(gen) * (q_max[d] - q_min[d]);
        }
        const double range = (d < 3) ? 0.8 : 3.0;
        return -0.5 * range + u01(gen) * range;
    };

    for (size_t d = 0; d < DOFs; ++d) {
        m.start_position[d] = sample_position(d);
        m.start_velocity[d] = start_in_motion ? (2.0 * u01(gen) - 1.0) * over_limit * m.vmax[d] : 0.0;
        m.start_acceleration[d] = start_in_motion ? (2.0 * u01(gen) - 1.0) * over_limit * m.amax[d] : 0.0;
    }

    for (int w = 0; w < waypoints; ++w) {
        Waypoint wp;
        wp.dynamics_factor = vary_dynamics ? (0.02 + 0.98 * u01(gen)) : 1.0;
        for (size_t d = 0; d < DOFs; ++d) {
            wp.target_position[d] = sample_position(d);
            wp.target_velocity[d] = 0.0;
        }
        // Intermediate waypoints are sometimes flown through at speed. The
        // target has to respect the waypoint's own reduced limits, or ruckig
        // rightly refuses the input.
        if (w + 1 < waypoints && u01(gen) < 0.5) {
            for (size_t d = 0; d < DOFs; ++d) {
                wp.target_velocity[d] = (2.0 * u01(gen) - 1.0) * 0.3 * wp.dynamics_factor * m.vmax[d];
            }
        }
        m.waypoints.push_back(wp);
    }
    return m;
}

void report(const char* name, Stats& s) {
    std::printf("%-22s runs %6ld  ticks %9ld  recalc %8ld  fail %5ld  unfinished %4ld  nonfinite %5ld\n",
                name, s.runs, s.ticks, s.recalculations, s.failures, s.unfinished, s.nonfinite);
    std::printf("%-22s  excess: v %+.3e  a %+.3e  j %+.3e  realized-j %+.3e   rest-pos err %.3e\n",
                "", s.worst_v_excess, s.worst_a_excess, s.worst_j_excess, s.worst_realized_j,
                s.worst_rest_error);
    std::printf("%-22s  us: all mean %.3f p99 %.3f p99.9 %.3f max %.3f | recalc mean %.3f p99 %.3f max %.3f"
                " | sample mean %.3f p99.9 %.3f max %.3f\n",
                "", s.all.mean(), s.all.pct(0.99), s.all.pct(0.999), s.all.pct(1.0),
                s.recalc.mean(), s.recalc.pct(0.99), s.recalc.pct(1.0),
                s.sample.mean(), s.sample.pct(0.999), s.sample.pct(1.0));
    if (!s.results.empty()) {
        std::printf("%-22s  bad results:", "");
        for (int r: s.results) std::printf(" %d", r);
        std::printf("\n");
    }
}

int main(int argc, char** argv) {
    const int runs = (argc > 1) ? std::atoi(argv[1]) : 200;
    const uint32_t seed = (argc > 2) ? (uint32_t) std::atol(argv[2]) : 42;
    const char* only = std::getenv("LOOP_ONLY");   // comma-separated list
    const int max_ticks = 60000;

    struct Case { const char* name; Kind kind; int waypoints; bool vary; bool moving; int retarget; double over; };
    const Case cases[] = {
        {"joint-panda",        Kind::JointPanda, 3, false, false, 0, 0.5},
        {"joint-fer",          Kind::JointFer,   3, false, false, 0, 0.5},
        {"cartesian",          Kind::Cartesian,  3, false, false, 0, 0.5},
        {"joint-fer-dynamics", Kind::JointFer,   4, true,  false, 0, 0.5},
        {"joint-fer-moving",   Kind::JointFer,   3, false, true,  0, 0.5},
        {"cartesian-dynamics", Kind::Cartesian,  4, true,  true,  0, 0.5},
        // Retargeting while in motion: franky's asynchronous move, and any
        // teleoperation or visual-servoing loop that re-issues a target.
        {"retarget-1ms",       Kind::JointFer,   8, false, false, 1, 0.5},
        {"retarget-20ms",      Kind::JointFer,   8, false, false, 20, 0.5},
        {"retarget-cart-1ms",  Kind::Cartesian,  8, false, false, 1, 0.5},
        {"retarget-dyn-1ms",   Kind::JointFer,   8, true,  true,  1, 0.5},
        // Starting a motion while the arm is already moving faster than the
        // limits it is now given: franky's asynchronous move, and any drop of
        // the relative dynamics factor. Ruckig has to brake into the envelope
        // first, and validate_input does not reject these.
        {"over-limit-start",   Kind::JointFer,   3, false, true,  0, 3.0},
        {"over-limit-cart",    Kind::Cartesian,  3, false, true,  0, 3.0},
        {"over-limit-dyn",     Kind::JointFer,   4, true,  true,  0, 3.0},
        {"over-limit-retarget",Kind::JointFer,   8, true,  true,  1, 3.0},
        {"over-limit-extreme", Kind::JointFer,   3, false, true,  0, 20.0},
    };

    for (const auto& c: cases) {
        if (only) {
            const char* hit = std::strstr(only, c.name);
            const size_t len = std::strlen(c.name);
            const bool exact = hit && (hit == only || hit[-1] == ',') && (hit[len] == '\0' || hit[len] == ',');
            if (!exact) continue;
        }
        std::mt19937 gen {seed};
        Stats s;
        const int n = (c.retarget > 0) ? std::max(1, runs / 10) : runs;
        for (int i = 0; i < n; ++i) {
            const Motion m = sample_motion(gen, c.kind, c.waypoints, c.vary, c.moving, c.retarget, c.over);
            run_motion(m, s, c.retarget > 0 ? 20000 : max_ticks);
        }
        report(c.name, s);
    }
    return 0;
}
