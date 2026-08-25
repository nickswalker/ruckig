// Closed-loop tests: ruckig driven the way a robot controller drives it.
//
// The other suites call `calculate()` once on an input and check the trajectory
// that comes back. That is not how the library is used in a control loop. A
// controller calls `update()` once per cycle, feeds the commanded state of one
// cycle back as the current state of the next, switches target when the call
// reports Finished, and changes the limits between targets. Franky
// (github.com/TimSchneider42/franky), which drives `Ruckig<7>` inside
// libfranka's 1 kHz callback, does exactly that, and throws out of the
// real-time thread on any result other than Working or Finished.
//
// Feeding the output back is what makes this worth testing separately: every
// cycle's input is the exact output of a profile the library itself produced,
// so the loop spends its time on states that sit precisely on a phase boundary
// or against a limit -- inputs random sampling almost never generates. The
// properties asserted here are the ones a controller depends on:
//
//   * Every cycle returns Working or Finished. Anything else stops the robot.
//   * The commanded state is finite, and within the limits, allowing for the
//     state the motion started from: a limit lowered mid-flight cannot be
//     honoured before the library has braked into it.
//   * The commanded acceleration moves by no more than the jerk limit allows
//     between one cycle and the next, so the signal a robot integrates is
//     continuous.
//   * A target at rest is reached, and held.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include <ruckig/ruckig.hpp>


using namespace ruckig;

namespace {

constexpr size_t DOFs = 7;
constexpr double control_rate = 0.001;

using Vec = std::array<double, DOFs>;

// Joint limits as franky defaults them for the two Franka arms, and the
// Cartesian limits it uses for pose motions (translation, rotation, elbow).
// Real limits matter here: jerk stands 300 to 500 times above acceleration, so
// the jerk phases last a couple of control cycles and every profile runs into
// both the acceleration and the velocity limit. That is a different corner of
// the parameter space from log-uniform random limits.
const Vec panda_v {2.62, 2.62, 2.62, 2.62, 5.26, 4.18, 5.26};
const Vec panda_a {10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0};
const Vec panda_j {5000.0, 5000.0, 5000.0, 5000.0, 5000.0, 5000.0, 5000.0};

const Vec fer_v {2.175, 2.175, 2.175, 2.175, 2.61, 2.61, 2.61};
const Vec fer_a {15.0, 7.5, 10.0, 12.5, 15.0, 20.0, 20.0};
const Vec fer_j {7500.0, 3750.0, 5000.0, 6250.0, 7500.0, 10000.0, 10000.0};

const Vec cart_v {3.0, 3.0, 3.0, 2.5, 2.5, 2.5, 2.62};
const Vec cart_a {9.0, 9.0, 9.0, 17.0, 17.0, 17.0, 10.0};
const Vec cart_j {4500.0, 4500.0, 4500.0, 8500.0, 8500.0, 8500.0, 5000.0};

// Panda joint range, so that sampled waypoints stay inside a reachable box.
const Vec q_min {-2.8973, -1.7628, -2.8973, -3.0718, -2.8973, -0.0175, -2.8973};
const Vec q_max { 2.8973,  1.7628,  2.8973, -0.0698,  2.8973,  3.7525,  2.8973};

enum class Kind { JointPanda, JointFer, Cartesian };

struct Waypoint {
    Vec target_position {}, target_velocity {};
    //! Franky scales all three limits of a waypoint by a relative dynamics factor.
    double dynamics_factor {1.0};
};

struct Motion {
    Vec start_position {}, start_velocity {}, start_acceleration {};
    std::vector<Waypoint> waypoints;
    Vec vmax {}, amax {}, jmax {};
    //! Cycles between re-issued targets, or zero to follow each to completion.
    int retarget_period {0};
};

//! What one run of the loop found. Everything is a worst case over the run, so
//! that a failure reports the size of the violation and not just its existence.
struct Outcome {
    long ticks {0};
    long recalculations {0};
    int bad_result {0};                //!< the first result that was not Working/Finished
    bool nonfinite {false};
    double v_excess {0.0};             //!< (|v| - bound) / bound, worst over the run
    double a_excess {0.0};
    double j_excess {0.0};
    double realized_j_excess {0.0};    //!< the same for (a[k] - a[k-1]) / delta_time
    double rest_error {0.0};           //!< |p - target| at a target at rest, absolute
    bool reached_all {false};
};

//! Run one motion through `update()`, one control cycle at a time.
Outcome run_motion(const Motion& m, int max_ticks) {
    Ruckig<DOFs> otg {control_rate};
    InputParameter<DOFs> input;
    OutputParameter<DOFs> output;
    Outcome out;

    input.current_position = m.start_position;
    input.current_velocity = m.start_velocity;
    input.current_acceleration = m.start_acceleration;

    Vec previous_acceleration = m.start_acceleration;

    // A limit the caller lowers while the arm is already moving faster than it
    // cannot be honoured until the library has braked into it. Bringing an
    // acceleration a to zero at the jerk limit j costs a further a^2 / (2 j) of
    // velocity, so from a state (v, a) nothing above |v| + a^2 / (2 j) is
    // reachable, and the limit itself bounds everything after that. Both are
    // recomputed whenever the limits change and held fixed in between, which is
    // what makes the test below say something: within a segment the bound does
    // not follow the state.
    Vec bound_v {}, bound_a {};
    Vec segment_v = m.start_velocity, segment_a = m.start_acceleration;
    double segment_factor = -1.0;

    size_t waypoint = 0;
    int ticks = 0, since_retarget = 0;

    while (ticks < max_ticks) {
        const Waypoint& wp = m.waypoints[waypoint];
        input.target_position = wp.target_position;
        input.target_velocity = wp.target_velocity;
        input.target_acceleration = Vec {};
        for (size_t d = 0; d < DOFs; ++d) {
            input.max_velocity[d] = wp.dynamics_factor * m.vmax[d];
            input.max_acceleration[d] = wp.dynamics_factor * m.amax[d];
            input.max_jerk[d] = wp.dynamics_factor * m.jmax[d];
        }
        if (wp.dynamics_factor != segment_factor) {
            segment_factor = wp.dynamics_factor;
            for (size_t d = 0; d < DOFs; ++d) {
                const double a = std::abs(segment_a[d]);
                bound_a[d] = std::max(input.max_acceleration[d], a);
                bound_v[d] = std::max(input.max_velocity[d],
                                      std::abs(segment_v[d]) + a * a / (2.0 * input.max_jerk[d]));
            }
        }

        const Result result = otg.update(input, output);
        ++ticks;
        ++out.ticks;
        if (output.new_calculation) {
            ++out.recalculations;
        }

        if (result != Result::Working && result != Result::Finished) {
            out.bad_result = (int) result;
            return out;
        }

        for (size_t d = 0; d < DOFs; ++d) {
            if (!std::isfinite(output.new_position[d]) || !std::isfinite(output.new_velocity[d])
                || !std::isfinite(output.new_acceleration[d]) || !std::isfinite(output.new_jerk[d])) {
                out.nonfinite = true;
                return out;
            }
            const double jmax = wp.dynamics_factor * m.jmax[d];
            out.v_excess = std::max(out.v_excess, (std::abs(output.new_velocity[d]) - bound_v[d]) / bound_v[d]);
            out.a_excess = std::max(out.a_excess, (std::abs(output.new_acceleration[d]) - bound_a[d]) / bound_a[d]);
            out.j_excess = std::max(out.j_excess, (std::abs(output.new_jerk[d]) - jmax) / jmax);
            const double realized = std::abs(output.new_acceleration[d] - previous_acceleration[d]) / control_rate;
            out.realized_j_excess = std::max(out.realized_j_excess, (realized - jmax) / jmax);
        }
        previous_acceleration = output.new_acceleration;
        segment_v = output.new_velocity;
        segment_a = output.new_acceleration;

        output.pass_to_input(input);

        ++since_retarget;
        const bool retarget = m.retarget_period > 0 && since_retarget >= m.retarget_period;
        if (result == Result::Finished || retarget) {
            if (result == Result::Finished) {
                bool at_rest = true;
                for (size_t d = 0; d < DOFs; ++d) {
                    if (wp.target_velocity[d] != 0.0) at_rest = false;
                }
                if (at_rest) {
                    for (size_t d = 0; d < DOFs; ++d) {
                        out.rest_error = std::max(out.rest_error,
                                                  std::abs(output.new_position[d] - wp.target_position[d]));
                    }
                }
            }
            since_retarget = 0;
            ++waypoint;
            if (waypoint == m.waypoints.size()) {
                if (result == Result::Finished) {
                    out.reached_all = true;
                    return out;
                }
                waypoint = 0;  // when retargeting, cycle through the waypoints
            }
        }
    }
    return out;
}

Motion sample_motion(std::mt19937& gen, Kind kind, int waypoints, bool vary_dynamics,
                     double initial_state_factor, int retarget_period) {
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
        const double range = (d < 3) ? 0.8 : 3.0;  // metres, then radians
        return -0.5 * range + u01(gen) * range;
    };

    for (size_t d = 0; d < DOFs; ++d) {
        m.start_position[d] = sample_position(d);
        m.start_velocity[d] = (2.0 * u01(gen) - 1.0) * initial_state_factor * m.vmax[d];
        m.start_acceleration[d] = (2.0 * u01(gen) - 1.0) * initial_state_factor * m.amax[d];
    }

    for (int w = 0; w < waypoints; ++w) {
        Waypoint wp;
        wp.dynamics_factor = vary_dynamics ? (0.05 + 0.95 * u01(gen)) : 1.0;
        for (size_t d = 0; d < DOFs; ++d) {
            wp.target_position[d] = sample_position(d);
        }
        // Intermediate waypoints are sometimes flown through at speed. The
        // target has to respect that waypoint's own reduced limits, or the
        // input is rightly rejected before any of this is exercised.
        if (w + 1 < waypoints && u01(gen) < 0.5) {
            for (size_t d = 0; d < DOFs; ++d) {
                wp.target_velocity[d] = (2.0 * u01(gen) - 1.0) * 0.3 * wp.dynamics_factor * m.vmax[d];
            }
        }
        m.waypoints.push_back(wp);
    }
    return m;
}

struct Scenario {
    const char* name;
    Kind kind;
    int waypoints;
    bool vary_dynamics;
    //! Size of the initial velocity and acceleration as a fraction of the limit.
    //! Above one the motion starts outside the envelope it is given, which is
    //! what a caller does by starting a motion while the arm is still moving,
    //! or by lowering the dynamics factor.
    double initial_state_factor;
    int retarget_period;
    int runs;
    int max_ticks;
};

void check(const Scenario& sc) {
    std::mt19937 gen {20240821u};
    long ticks = 0, recalculations = 0, not_reached = 0;
    double v_excess = 0.0, a_excess = 0.0, j_excess = 0.0, realized = 0.0, rest_error = 0.0;

    for (int i = 0; i < sc.runs; ++i) {
        const Motion m = sample_motion(gen, sc.kind, sc.waypoints, sc.vary_dynamics,
                                       sc.initial_state_factor, sc.retarget_period);
        const Outcome out = run_motion(m, sc.max_ticks);

        // Hard invariants. A controller cannot recover from any of these.
        CHECK_MESSAGE(out.bad_result == 0, sc.name << " run " << i << " returned " << out.bad_result);
        CHECK_MESSAGE(!out.nonfinite, sc.name << " run " << i << " commanded a non-finite state");
        if (out.bad_result != 0 || out.nonfinite) {
            return;
        }

        ticks += out.ticks;
        recalculations += out.recalculations;
        if (sc.retarget_period == 0 && !out.reached_all) ++not_reached;

        v_excess = std::max(v_excess, out.v_excess);
        a_excess = std::max(a_excess, out.a_excess);
        j_excess = std::max(j_excess, out.j_excess);
        realized = std::max(realized, out.realized_j_excess);
        rest_error = std::max(rest_error, out.rest_error);
    }

    // Round-off in the phase times leaves the commanded signal a few ULP over a
    // limit. The thresholds sit well above what this tree delivers -- the worst
    // limit excess over every scenario is 4.4e-16 relative, the worst realized
    // jerk 4.8e-12, the worst miss of a target at rest 7.9e-14 -- and far
    // enough below a real defect to name one. For scale, v0.19.4 stops 5.6e-09
    // short of a target at rest.
    CHECK_MESSAGE(v_excess < 1e-12, sc.name << " exceeded its velocity bound by " << v_excess);
    CHECK_MESSAGE(a_excess < 1e-12, sc.name << " exceeded its acceleration bound by " << a_excess);
    CHECK_MESSAGE(j_excess < 1e-12, sc.name << " exceeded its jerk limit by " << j_excess);
    CHECK_MESSAGE(realized < 1e-10, sc.name << " stepped its acceleration by " << realized
                                            << " more than its jerk limit allows");
    CHECK_MESSAGE(rest_error < 1e-11, sc.name << " stopped " << rest_error << " short of a target at rest");
    if (sc.retarget_period == 0) {
        CHECK_MESSAGE(not_reached == 0, sc.name << " failed to reach its last waypoint in "
                                                << not_reached << " of " << sc.runs << " runs");
    }

    std::printf("  %-22s runs %5d  cycles %9ld  recalc %7ld  worst excess v %.2e a %.2e j %.2e"
                "  realized-j %.2e  rest %.2e\n",
                sc.name, sc.runs, ticks, recalculations, v_excess, a_excess, j_excess,
                realized, rest_error);
}

} // namespace


TEST_CASE("control loop: following waypoints to completion") {
    // The ordinary case: a motion from standstill through a few waypoints, one
    // calculation per waypoint and a sampling cycle for every millisecond after.
    check({"joint-panda",   Kind::JointPanda, 3, false, 0.0, 0, 60, 60000});
    check({"joint-fer",     Kind::JointFer,   3, false, 0.0, 0, 60, 60000});
    check({"cartesian",     Kind::Cartesian,  3, false, 0.0, 0, 60, 60000});
    check({"joint-moving",  Kind::JointFer,   3, false, 0.5, 0, 60, 60000});
}

TEST_CASE("control loop: limits lowered between waypoints") {
    // Franky gives each waypoint its own relative dynamics factor, so the limits
    // can drop by a factor of fifty while the arm is at speed. Ruckig has to
    // brake into the new envelope before it can honour it.
    check({"varying-dynamics",  Kind::JointFer,  4, true, 0.0, 0, 40, 400000});
    check({"varying-cartesian", Kind::Cartesian, 4, true, 0.5, 0, 40, 400000});
}

TEST_CASE("control loop: starting outside the limits") {
    // Starting a motion while the arm is moving faster than the motion's own
    // limits allow. `validate_input` does not reject this -- checking the
    // current state against the limits is off by default -- so the brake
    // trajectory is what has to cope.
    check({"over-limit-3x",   Kind::JointFer,  3, false,  3.0, 0, 60, 200000});
    check({"over-limit-cart", Kind::Cartesian, 3, false,  3.0, 0, 60, 200000});
    check({"over-limit-20x",  Kind::JointFer,  3, false, 20.0, 0, 60, 400000});
    check({"over-limit-dyn",  Kind::JointFer,  4, true,   3.0, 0, 40, 400000});
}

TEST_CASE("control loop: retargeting while in motion") {
    // Re-issuing a target without waiting for the previous one, which is what an
    // asynchronous motion, a teleoperation loop or visual servoing does. Every
    // cycle recalculates from a state in mid-flight.
    check({"retarget-1ms",      Kind::JointFer,  8, false, 0.0, 1,  6, 20000});
    check({"retarget-20ms",     Kind::JointFer,  8, false, 0.0, 20, 6, 20000});
    check({"retarget-cart-1ms", Kind::Cartesian, 8, false, 0.0, 1,  6, 20000});
    check({"retarget-dyn-1ms",  Kind::JointFer,  8, true,  3.0, 1,  6, 20000});
}
