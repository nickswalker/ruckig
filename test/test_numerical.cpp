// Regression tests for numerical stability.
//
// Every case here is either taken verbatim from a reported issue or constructed
// to exercise a regime where the closed-form profile equations lose relative
// precision. Each generated trajectory is validated independently of the
// solver's own accept/reject decision: the end state must match the requested
// target, the limits must hold along the way, and the profile must be
// continuous across its phase boundaries.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include <array>
#include <type_traits>
#include <cmath>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include <ruckig/ruckig.hpp>


using namespace ruckig;


//! A single-DoF state-to-state problem.
struct Problem {
    double p0, v0, a0;
    double pf, vf, af;
    double vmax, amax, jmax;

    InputParameter<1> to_input() const {
        InputParameter<1> input;
        input.current_position = {p0};
        input.current_velocity = {v0};
        input.current_acceleration = {a0};
        input.target_position = {pf};
        input.target_velocity = {vf};
        input.target_acceleration = {af};
        input.max_velocity = {vmax};
        input.max_acceleration = {amax};
        input.max_jerk = {jmax};
        return input;
    }

    std::string describe() const {
        auto g = [](double v) { char b[32]; std::snprintf(b, sizeof(b), "%.17g", v); return std::string(b); };
        return "p0=" + g(p0) + " v0=" + g(v0) + " a0=" + g(a0)
             + " pf=" + g(pf) + " vf=" + g(vf) + " af=" + g(af)
             + " vmax=" + g(vmax) + " amax=" + g(amax) + " jmax=" + g(jmax);
    }
};


//! Tolerances are relative to the scale of the quantity being compared: an
//! absolute tolerance is meaningless when limits span many orders of magnitude.
static bool close(double got, double want, double scale, double rel = 1e-7) {
    return std::abs(got - want) <= rel * std::max(1.0, std::abs(scale));
}


//! Validate a trajectory without consulting the solver: does it actually go
//! where it was asked to go, without exceeding the limits it was given?
static void check_trajectory(const Problem& p, const Trajectory<1>& trajectory) {
    CAPTURE( p.describe() );

    const double duration = trajectory.get_duration();
    REQUIRE( std::isfinite(duration) );
    REQUIRE( duration >= 0.0 );

    // The end state must be the requested target state.
    double p_end {0}, v_end {0}, a_end {0};
    trajectory.at_time(duration, p_end, v_end, a_end);
    CHECK( close(p_end, p.pf, std::max(std::abs(p.pf), std::abs(p.p0))) );
    CHECK( close(v_end, p.vf, p.vmax) );
    CHECK( close(a_end, p.af, p.amax) );

    // The limits must hold along the whole trajectory -- except that the
    // velocity limit can be unavoidably broken at the start. Jerk is bounded,
    // so an initial acceleration can only be brought to zero over
    // |a0| / jmax seconds, during which the velocity changes by a further
    // sign(a0) * a0^2 / (2 * jmax) whatever the solver does. If that carries
    // the velocity past its limit, no trajectory can respect the limit and the
    // excursion is not a defect.
    const double unavoidable_velocity = p.v0 + std::copysign(p.a0 * p.a0 / (2 * p.jmax), p.a0);
    const bool velocity_limit_reachable = std::abs(p.v0) <= p.vmax * (1 + 1e-12)
                                       && std::abs(unavoidable_velocity) <= p.vmax * (1 + 1e-12);
    const bool acceleration_limit_reachable = std::abs(p.a0) <= p.amax * (1 + 1e-12);

    constexpr int samples = 1024;
    double previous_p = 0, previous_v = 0, previous_a = 0;
    for (int i = 0; i <= samples; ++i) {
        const double t = duration * i / samples;
        double pos {0}, vel {0}, acc {0}, jerk {0};
        size_t section {0};
        trajectory.at_time(t, pos, vel, acc, jerk, section);

        REQUIRE( std::isfinite(pos) );
        REQUIRE( std::isfinite(vel) );
        REQUIRE( std::isfinite(acc) );
        REQUIRE( std::isfinite(jerk) );

        if (velocity_limit_reachable) {
            CHECK( std::abs(vel) <= p.vmax * (1 + 1e-7) + 1e-12 );
        }
        if (acceleration_limit_reachable) {
            CHECK( std::abs(acc) <= p.amax * (1 + 1e-7) + 1e-12 );
        }
        CHECK( std::abs(jerk) <= p.jmax * (1 + 1e-7) + 1e-12 );

        // The state must be continuous: over one sampling step nothing may
        // change by more than the applicable rate allows, with a generous
        // margin so that this only catches genuine discontinuities.
        if (i > 0) {
            const double dt = duration / samples;
            const double slack = 1e-6 * std::max(1.0, std::abs(previous_p)) + 1e-9;
            CHECK( std::abs(pos - previous_p) <= (std::abs(previous_v) + p.vmax) * dt + slack );
            CHECK( std::abs(vel - previous_v) <= (std::abs(previous_a) + p.amax) * dt + slack );
            CHECK( std::abs(acc - previous_a) <= p.jmax * dt + slack );
        }
        previous_p = pos;
        previous_v = vel;
        previous_a = acc;
    }
}


//! Solve `p` and validate the result. Reports a failure if the solver declines
//! an input it is contractually required to solve.
static void check_solvable(const Problem& p) {
    CAPTURE( p.describe() );

    Ruckig<1> otg {0.001};
    auto input = p.to_input();

    // Only hold the solver to inputs it accepts as valid in the first place.
    if (!otg.validate_input<false>(input, false, true)) {
        return;
    }

    Trajectory<1> trajectory;
    Result result;
    REQUIRE_NOTHROW( result = otg.calculate(input, trajectory) );
    // A duration beyond the numerical range of the algorithm is a documented
    // outcome rather than a stability failure.
    if (result == Result::ErrorTrajectoryDuration) {
        return;
    }
    REQUIRE( result >= 0 );

    check_trajectory(p, trajectory);
}


//! Walk `value` `n` ULPs towards `direction`.
static double nudge(double value, int n, double direction) {
    for (int i = 0; i < n; ++i) {
        value = std::nextafter(value, direction);
    }
    return value;
}


//! Whether an input is solvable must not depend on its last bits. Sweep each
//! state variable through its ULP neighbourhood and require every neighbour to
//! be solved, not just the one that happens to be reported in an issue.
static void check_ulp_neighbourhood(const Problem& p, int radius = 6) {
    constexpr double up = std::numeric_limits<double>::infinity();
    constexpr double down = -std::numeric_limits<double>::infinity();

    for (int n = 0; n <= radius; ++n) {
        for (const double direction: {up, down}) {
            Problem q;

            q = p; q.p0 = nudge(p.p0, n, direction); check_solvable(q);
            q = p; q.pf = nudge(p.pf, n, direction); check_solvable(q);
            q = p; q.v0 = nudge(p.v0, n, direction); check_solvable(q);
            q = p; q.vf = nudge(p.vf, n, direction); check_solvable(q);
            q = p; q.a0 = nudge(p.a0, n, direction); check_solvable(q);
            q = p; q.af = nudge(p.af, n, direction); check_solvable(q);
        }
    }
}


TEST_CASE("issue-255-stack-smashing") {
    // https://github.com/pantor/ruckig/issues/255
    // The same physical profile was found by four different Step 1 equation
    // branches. The duplicates walked the `valid_profiles` iterator past the
    // end of its array and wrote there (a stack buffer overflow), and the even
    // profile count was reported as "error in step 1".
    const Problem reported {
        1.1032599505208334, 0.36337812500000005, 0.8525,
        2.9033375720687795, 0.3477303818980908, -0.833942902,
        1.0, 1.0, 1.0,
    };
    check_solvable(reported);

    // The variant that used to smash the stack: one ULP down on p0.
    Problem crashing = reported;
    crashing.p0 = 1.103259950520833;
    check_solvable(crashing);

    check_ulp_neighbourhood(reported);
}


TEST_CASE("issue-240-ulp-sensitivity") {
    // https://github.com/pantor/ruckig/issues/240
    // Two targets one ULP apart: one was solved, the other threw.
    Ruckig<4> otg {0.001};
    InputParameter<4> input;
    input.current_position = {0.0, 0.0, 0.0, 1.0};
    input.current_velocity = {0.0, 0.0, 0.0, 0.0};
    input.current_acceleration = {0.0, 0.0, 0.0, 0.0};
    input.target_velocity = {0.0, 0.0, 0.0, 0.0};
    input.target_acceleration = {0.0, 0.0, 0.0, 0.0};
    input.max_velocity = {0.25, 0.25, 0.25, 1.0};
    input.max_acceleration = {0.5, 0.5, 0.5, 0.5};
    input.max_jerk = {10.0, 10.0, 10.0, 0.5};

    // Sweep the last DoF's target through the ULP neighbourhood of 1.0, which
    // is also the current position of that DoF.
    for (int n = 0; n <= 8; ++n) {
        for (const double direction: {std::numeric_limits<double>::infinity(),
                                      -std::numeric_limits<double>::infinity()}) {
            input.target_position = {0.69, 1.867e-06, 0.667, nudge(1.0, n, direction)};
            CAPTURE( n );
            CAPTURE( direction );

            Trajectory<4> trajectory;
            Result result;
            REQUIRE_NOTHROW( result = otg.calculate(input, trajectory) );
            CHECK( result >= 0 );
            CHECK( trajectory.get_duration() > 0.0 );
        }
    }
}


TEST_CASE("issue-228-negative-phase-time") {
    // https://github.com/pantor/ruckig/issues/228
    // A valid VEL profile was rejected because one of its phase times came out
    // as -5.55e-17 instead of exactly zero.
    const Problem reported {
        -3.446, 0.551, 2.159,
        1.382, 2.516, -2.2,
        3.0, 4.0, 5.0,
    };
    check_solvable(reported);
    check_ulp_neighbourhood(reported);
}


TEST_CASE("issue-141-high-jerk") {
    // https://github.com/pantor/ruckig/issues/141
    // ErrorExecutionTimeCalculation for one specific current_position with a
    // jerk limit of 2000: the absolute acceptance tolerances in Profile::check
    // are tighter than the achievable precision at that scale.
    const Problem reported {
        0.0049921875, 0.0, 0.0,
        0.005, 0.0, 0.0,
        0.1, 2.5, 2000.0,
    };
    check_solvable(reported);
    check_ulp_neighbourhood(reported);
}


TEST_CASE("high-jerk-scaling") {
    // A move that is trivially feasible must stay feasible as the jerk and
    // acceleration limits are scaled up. Only the units change here, so any
    // failure is purely a loss of relative precision.
    for (double scale = 1.0; scale <= 1e8; scale *= 10.0) {
        CAPTURE( scale );
        check_solvable({
            0.0, 0.0, 0.0,
            1.0, 0.0, 0.0,
            1.0, scale, scale * scale,
        });
        // Same problem in scaled units: distance 1e-4, limits scaled to match.
        check_solvable({
            0.0, 0.0, 0.0,
            1e-4, 0.0, 0.0,
            0.1, 2.5, scale,
        });
    }
}


TEST_CASE("tiny-displacement") {
    // Displacements far smaller than one jerk phase covers: the profile times
    // become tiny and the polynomial coefficients badly scaled.
    for (double distance = 1e-3; distance >= 1e-14; distance /= 10.0) {
        CAPTURE( distance );
        check_solvable({0.0, 0.0, 0.0, distance, 0.0, 0.0, 1.0, 10.0, 1000.0});
        check_solvable({1.0, 0.0, 0.0, 1.0 + distance, 0.0, 0.0, 1.0, 10.0, 1000.0});
        check_solvable({1e6, 0.0, 0.0, 1e6 + distance, 0.0, 0.0, 1.0, 10.0, 1000.0});
    }
}


TEST_CASE("start-at-limits") {
    // Start and end states sitting exactly on a limit, where the feasibility
    // test has no margin to work with.
    for (const double sign: {1.0, -1.0}) {
        CAPTURE( sign );
        check_solvable({0.0, sign * 1.0, 0.0, 2.0, 0.0, 0.0, 1.0, 2.0, 10.0});
        check_solvable({0.0, 0.0, sign * 2.0, 2.0, 0.0, 0.0, 1.0, 2.0, 10.0});
        check_solvable({0.0, 0.0, 0.0, 2.0, sign * 1.0, 0.0, 1.0, 2.0, 10.0});
        check_solvable({0.0, 0.0, 0.0, 2.0, 0.0, sign * 2.0, 1.0, 2.0, 10.0});
        check_solvable({0.0, sign * 1.0, sign * 2.0, 2.0, 0.0, 0.0, 1.0, 2.0, 10.0});
    }
}

//! Compare `get_position_extrema()` against dense sampling of the trajectory.
//!
//! Sampling can only ever under-estimate how far the trajectory travels, so the
//! reported bound must be at least as extreme as every sampled point, and --
//! since the reported bound is supposed to be exact -- no more extreme than the
//! sampled one by more than sampling error.
static void check_position_extrema(const Problem& p, ControlInterface interface) {
    CAPTURE( p.describe() );

    Ruckig<1> otg {0.001};
    auto input = p.to_input();
    input.control_interface = interface;
    if (!otg.validate_input<false>(input, false, true)) {
        return;
    }

    Trajectory<1> trajectory;
    Result result;
    REQUIRE_NOTHROW( result = otg.calculate(input, trajectory) );
    if (result < 0) {
        return;
    }

    StandardVector<Bound, 1> reported;
    trajectory.get_position_extrema(reported);

    const double duration = trajectory.get_duration();
    double sampled_min = std::numeric_limits<double>::infinity();
    double sampled_max = -std::numeric_limits<double>::infinity();
    constexpr int samples = 20000;
    for (int i = 0; i <= samples; ++i) {
        double position {0};
        trajectory.at_time(duration * i / samples, position);
        sampled_min = std::min(sampled_min, position);
        sampled_max = std::max(sampled_max, position);
    }

    // A quadratic maximum sampled on a grid of `samples` steps is under-shot by
    // O((duration/samples)^2) in time, so allow a slack proportional to that.
    const double span = std::max(sampled_max - sampled_min, 1e-12);
    const double slack = 1e-4 * span;

    CHECK( reported[0].min <= sampled_min + slack );
    CHECK( reported[0].max >= sampled_max - slack );
    CHECK( reported[0].min >= sampled_min - slack );
    CHECK( reported[0].max <= sampled_max + slack );
}


TEST_CASE("issue-215-position-extrema") {
    // https://github.com/pantor/ruckig/issues/215
    // get_position_extrema() searched for an interior extremum only where the
    // jerk is non-zero. The velocity also crosses zero during the constant-
    // acceleration plateau of a third-order profile, and during *every* phase
    // of a second-order profile, where the jerk is zero throughout. Those
    // extrema were missed and the phase boundary was reported instead -- off by
    // half the travelled distance.
    const Problem overshoot {0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.5, 100.0};
    for (const auto interface: {ControlInterface::Position, ControlInterface::Velocity}) {
        check_position_extrema(overshoot, interface);
    }

    // The shape reported in the issue: a move that returns to where it started
    // while a large initial velocity carries it far past.
    check_position_extrema({760.0, -40.0, 0.0, 760.0, 0.0, 0.0, 50.0, 5.0, 10000.0},
                           ControlInterface::Position);

    // Sweep the ratio between the limits so that the velocity zero-crossing
    // lands in a jerk phase, a plateau, and everywhere in between.
    for (double jmax = 0.1; jmax <= 1e5; jmax *= 3.0) {
        CAPTURE( jmax );
        check_position_extrema({0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.5, jmax},
                               ControlInterface::Position);
        check_position_extrema({0.0, 1.0, 0.0, -0.5, 0.0, 0.0, 1.0, 0.5, jmax},
                               ControlInterface::Position);
    }
}

TEST_CASE("velocity-interface-position-extrema-unset-target") {
    // The velocity interface has no target position, so Profile::pf keeps its
    // 0.0 default. get_position_extrema() used to fold that unset value into
    // the result and reported a bogus maximum of 0 at t = duration whenever
    // the whole trajectory runs below the origin (~24% of velocity-interface
    // inputs). The reported extrema must instead describe the trajectory
    // itself: contained in nothing narrower than it and covering its sampled
    // range.
    Ruckig<1> otg;
    InputParameter<1> input;
    input.control_interface = ControlInterface::Velocity;
    input.current_position[0] = -0.30568729337042161;
    input.current_velocity[0] = -0.85742004147302309;
    input.current_acceleration[0] = -0.47731938065476776;
    input.target_velocity[0] = 0.39170060545114072;
    input.target_acceleration[0] = -0.13518794773477039;
    input.max_velocity[0] = 1.0027256818660677;
    input.min_velocity = {-1.3014871456524642};
    input.max_acceleration[0] = 0.75291240429717521;
    input.min_acceleration = {-1.2166655593274494};
    input.max_jerk[0] = 4.9717274425988993;

    Trajectory<1> trajectory;
    REQUIRE( otg.calculate(input, trajectory) == Result::Working );

    StandardVector<Bound, 1> reported;
    trajectory.get_position_extrema(reported);

    const double duration = trajectory.get_duration();
    double sampled_min = std::numeric_limits<double>::infinity();
    double sampled_max = -std::numeric_limits<double>::infinity();
    constexpr int samples = 100000;
    for (int i = 0; i <= samples; ++i) {
        double position {0};
        trajectory.at_time(duration * i / samples, position);
        sampled_min = std::min(sampled_min, position);
        sampled_max = std::max(sampled_max, position);
    }

    // Reported extrema must lie inside the sampled range (up to numerical
    // dust) and cover it (up to the sampling grid's own undershoot).
    const double scale = std::max({1.0, std::abs(sampled_min), std::abs(sampled_max)});
    const double span = sampled_max - sampled_min;
    CHECK( reported[0].min <= sampled_min + 1e-9 * scale );
    CHECK( reported[0].max >= sampled_max - 1e-9 * scale );
    CHECK( reported[0].min >= sampled_min - 1e-4 * span );
    CHECK( reported[0].max <= sampled_max + 1e-4 * span );
}

TEST_CASE("independent-min-durations-zeroed-for-disabled-dofs") {
    // A DoF that is disabled contributes nothing, so its independent minimum
    // duration must read 0 -- not the value a previous solve on the same
    // trajectory object left behind for it while enabled.
    Ruckig<3> otg;
    InputParameter<3> input;
    for (int dof = 0; dof < 3; ++dof) {
        input.current_velocity[dof] = 0.0;
        input.current_acceleration[dof] = 0.0;
        input.target_position[dof] = (dof == 0 ? 10.0 : 0.001 * dof);
        input.max_velocity[dof] = 5.0;
        input.max_acceleration[dof] = 10.0;
        input.max_jerk[dof] = 50.0;
    }
    input.min_velocity = {-5.0, -5.0, -5.0};
    input.min_acceleration = {-10.0, -10.0, -10.0};

    Trajectory<3> trajectory;
    REQUIRE( otg.calculate(input, trajectory) == Result::Working );
    const auto independent_first = trajectory.get_independent_min_durations();
    CHECK( independent_first[0] > 0.0 );  // the disabled solve below must differ

    input.enabled[0] = false;
    REQUIRE( otg.calculate(input, trajectory) == Result::Working );
    const auto independent_second = trajectory.get_independent_min_durations();
    CHECK( independent_second[0] == 0.0 );
    CHECK( independent_second[1] == doctest::Approx(independent_first[1]) );
    CHECK( independent_second[2] == doctest::Approx(independent_first[2]) );
}


TEST_CASE("position-extrema-random") {
    // The extrema must be exact for arbitrary states, not just for the shapes
    // that happen to have been reported.
    std::mt19937 gen {7};
    std::normal_distribution<double> state {0.0, 1.5};
    std::uniform_real_distribution<double> limit {0.1, 8.0};

    for (int i = 0; i < 3000; ++i) {
        CAPTURE( i );
        const double vmax = limit(gen);
        const double amax = limit(gen);
        const double jmax = limit(gen) * 10.0;
        check_position_extrema({
            state(gen), vmax * 0.6 * state(gen), amax * 0.6 * state(gen),
            state(gen), vmax * 0.6 * state(gen), amax * 0.6 * state(gen),
            vmax, amax, jmax,
        }, ControlInterface::Position);
    }
}

TEST_CASE("large-coordinates") {
    // One ULP of a position of 1.3e7 is 1.9e-9, so the fixed 1e-8 tolerance on
    // the reached target position is only five of them, and a profile that is
    // as accurate as doubles allow gets rejected for missing its target. The
    // best candidate for the first case below missed by 1.5e-8, which is
    // 1.1e-15 relative -- about five ULP -- and Step 1 reported no solution.
    check_solvable({
        -13098853.100147799, -512.52001893151623, -0.015391083007625065,
        7226333.2135014366, -780.037421922004, 0.015076216960501761,
        783.7210843167727, 0.035895524050781738, 12.987904274030004,
    });

    // The same move expressed at a range of coordinate offsets. Only the origin
    // changes, so every one of these must behave identically.
    for (double offset = 0.0; offset <= 1e9; offset = (offset == 0.0) ? 1.0 : offset * 10.0) {
        CAPTURE( offset );
        check_solvable({offset, 0.0, 0.0, offset + 1.0, 0.0, 0.0, 1.0, 2.0, 10.0});
        check_solvable({offset, 0.5, 0.2, offset + 3.0, -0.5, -0.2, 1.0, 2.0, 10.0});
        check_solvable({-offset, 0.0, 0.0, -offset - 1.0, 0.0, 0.0, 1.0, 2.0, 10.0});
    }

    // Limits far from unit scale, with the state scaled to match, so that the
    // problem is the same one in different units.
    for (double scale = 1e-3; scale <= 1e6; scale *= 10.0) {
        CAPTURE( scale );
        check_solvable({0.0, 0.0, 0.0, scale, 0.0, 0.0, scale, scale, scale});
        check_solvable({0.0, 0.0, 0.0, 100 * scale, 0.0, 0.0, scale, scale, scale});
    }
}


TEST_CASE("even-candidate-count-from-flat-extremum") {
    // States sampled off the solver's own trajectories and replanned from.
    // Every one of these is comfortably inside its own box -- |v0| below a
    // seventh of vmax, |a0| at or under amax -- and every one was refused with
    // ErrorExecutionTimeCalculation.
    //
    // Step 1 finds the minimum-time profile under two parameterizations at
    // once: one direct, one carrying a vanishing initial jerk pulse. The pulse
    // is the family parameter, and duration is stationary in it at the
    // extremum, so a pulse the root search cannot resolve below ~3e-7 -- the
    // square root of machine precision, as it must be for a root that is
    // double at the family boundary -- still shifts the duration by only its
    // square, 2e-13. Both survive as separate candidates, the count turns even,
    // and the block structure, which is read off that count, has nothing to do
    // with it.
    //
    // See Block::merge_closest_until_odd.
    check_solvable({2.1129567763279566, -0.058519516999922416, 10.0,
                    2.7893308549822002, 2.5672799511503186, 1.7570439825427755, 5.0, 10.0, 20.0});
    check_solvable({0.98051164722647755, 0.6779303693334866, -6.0841505094147497,
                    -0.40520594678257105, -3.2280171032966827, 1.0858567702486877, 5.0, 10.0, 20.0});
    check_solvable({5.1432675005721222, 0.50376837861080737, -4.6759858738160265,
                    4.0856712528982282, -2.8576987299028147, 0.37606004878041333, 5.0, 10.0, 20.0});
    check_solvable({-1.7614434929904783, 0.5136547990620004, -3.977043392849966,
                    -2.180647171743705, -2.2649165310103641, -3.43690783099904, 5.0, 10.0, 20.0});
    check_solvable({-8.4607042274163167, -0.060678475872875115, 10.0,
                    -7.7044060651364026, 2.6273672006001121, 1.2075745748292075, 5.0, 10.0, 20.0});
    check_solvable({-3.9804495641540121, -0.39647548784743558, 5.5667971766310842,
                    -3.7697735533814631, 1.2746156499165844, 1.5359234480470736, 5.0, 10.0, 20.0});
}

//! Degrees of freedom of a `Trajectory<N>`, for generic sampling below.
template<class T> struct trajectory_dofs;
template<size_t N> struct trajectory_dofs<Trajectory<N>> { static constexpr size_t value {N}; };
template<class T> constexpr size_t DOFs_of = trajectory_dofs<typename std::decay<T>::type>::value;

TEST_CASE("inevitable-excursion-is-not-a-synchronization-defect") {
    // Reducing |a| to zero at the jerk limit costs at least a^2 / (2 jMax) of
    // velocity, so a DoF starting well inside its box is still forced out of it
    // when the jerk limit is tight relative to the acceleration it carries.
    // With a0 = -2.4931 and jMax = 0.02 the velocity has to reach -151.72
    // against a limit of 5, and no plan can avoid it.
    //
    // The point of the test is that the two answers agree: the DoF must behave
    // the same whether it is solved alone or alongside another DoF whose jerk
    // limit is a thousand times larger. A check that refuses the excursion in
    // company while emitting it alone is reporting the ratio, not the plan.
    constexpr double v0 {3.6696229531615172};
    constexpr double a0 {-2.4930818474290728};
    constexpr double j_tight {0.02};
    const double descent_bound = v0 - a0 * a0 / (2 * j_tight);
    REQUIRE( descent_bound < -5.0 );

    const auto worst_speed_of_last_dof = [](const auto& trajectory) {
        double worst = 0.0;
        for (int k = 0; k <= 2000; ++k) {
            std::array<double, DOFs_of<decltype(trajectory)>> p {}, v {}, a {}, j {};
            size_t section;
            trajectory.at_time(trajectory.get_duration() * k / 2000.0, p, v, a, j, section);
            worst = std::max(worst, std::abs(v.back()));
        }
        return worst;
    };

    // Alone.
    InputParameter<1> alone;
    alone.current_position = {3.5164520945989848};
    alone.current_velocity = {v0};
    alone.current_acceleration = {a0};
    alone.target_position = {-1.1026546478071202};
    alone.target_velocity = {-1.2656942647217548};
    alone.target_acceleration = {-0.014024257820896668};
    alone.max_velocity = {5.0};
    alone.max_acceleration = {10.0};
    alone.max_jerk = {j_tight};

    Ruckig<1> otg_alone {0.01};
    Trajectory<1> traj_alone;
    REQUIRE( otg_alone.calculate(alone, traj_alone) == Result::Working );
    const double worst_alone = worst_speed_of_last_dof(traj_alone);
    CHECK( worst_alone == doctest::Approx(std::abs(descent_bound)).epsilon(1e-4) );

    // In company, under a jerk ratio of 1000:1.
    InputParameter<2> together;
    together.current_position = {1.7817979125290861, 3.5164520945989848};
    together.current_velocity = {-2.0836264882537376, v0};
    together.current_acceleration = {-4.3491900843734106, a0};
    together.target_position = {-3.2258220589241486, -1.1026546478071202};
    together.target_velocity = {-1.6770904262005493, -1.2656942647217548};
    together.target_acceleration = {2.6661542419149882, -0.014024257820896668};
    together.max_velocity = {5.0, 5.0};
    together.max_acceleration = {10.0, 10.0};
    together.max_jerk = {20.0, j_tight};
    together.synchronization = Synchronization::Time;

    Ruckig<2> otg_together {0.01};
    Trajectory<2> traj_together;
    REQUIRE( otg_together.calculate(together, traj_together) == Result::Working );
    CHECK( worst_speed_of_last_dof(traj_together) == doctest::Approx(worst_alone).epsilon(1e-4) );
}
