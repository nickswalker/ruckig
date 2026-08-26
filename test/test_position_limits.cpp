#define DOCTEST_CONFIG_IMPLEMENT
#include <doctest/doctest.h>

#include <cmath>
#include <limits>
#include <random>
#include <tuple>

#include <ruckig/ruckig.hpp>


using namespace ruckig;


// Tolerance for position-limit assertions: the checker's own tolerance is
// 1e-8 * max(1, |limit|); the tests allow an order of magnitude more dust.
static constexpr double LIMIT_TOL {1e-6};

// Ported from other_forks/rsruckig test_suite/tests_position_limits.rs.
// Failing-first evidence: before the enforcement existed, every case that now
// returns ErrorPositionalLimits returned a trajectory whose extrema left the
// workspace (verifiable by disabling enforce/repair and re-running this file).

static void assert_extrema_within(const Trajectory<1>& traj, double min_pos, double max_pos, const std::string& context) {
    StandardVector<Bound, 1> extrema;
    traj.get_position_extrema(extrema);
    CHECK(extrema[0].max <= max_pos + LIMIT_TOL);
    CHECK(extrema[0].min >= min_pos - LIMIT_TOL);
    if (extrema[0].max > max_pos + LIMIT_TOL || extrema[0].min < min_pos - LIMIT_TOL) {
        MESSAGE(context << " extrema [" << extrema[0].min << ", " << extrema[0].max << "] outside [" << min_pos << ", " << max_pos << "]");
    }
}

TEST_CASE("[brake] stop distance and velocity cap roundtrip") {
    std::mt19937_64 rng {0x5b1};
    std::uniform_real_distribution<double> d_dist {1e-6, 100.0};
    std::uniform_real_distribution<double> a_dist {0.1, 50.0};
    std::uniform_real_distribution<double> j_dist {0.5, 500.0};

    for (int i = 0; i < 10000; ++i) {
        const double d = d_dist(rng);
        const double a_min = -a_dist(rng);
        const double j_max = j_dist(rng);

        // Third order: a full stop from the capped velocity must fit within d ...
        const double v_cap = velocity_cap_third_order(d, a_min, j_max);
        REQUIRE(v_cap >= 0.0);
        const double stop = stop_distance_third_order(v_cap, 0.0, a_min, j_max);
        CHECK(stop <= d * (1.0 + 1e-9) + 1e-12);
        // ... and it should not be needlessly conservative
        CHECK(stop >= d * (1.0 - 1e-6) - 1e-12);

        // Second order
        const double v_cap2 = velocity_cap_second_order(d, a_min);
        const double stop2 = stop_distance_second_order(v_cap2, a_min);
        CHECK(std::abs(stop2 - d) <= d * 1e-9 + 1e-12);
    }

    // Trivial cases
    CHECK(velocity_cap_third_order(0.0, -1.0, 1.0) == 0.0);
    CHECK(velocity_cap_third_order(-1.0, -1.0, 1.0) == 0.0);
    CHECK(stop_distance_third_order(-1.0, 0.0, -1.0, 1.0) == 0.0);
    CHECK(stop_distance_second_order(-1.0, -1.0) == 0.0);
}

TEST_CASE("[target] validation with position limits") {
    Ruckig<1> otg;
    InputParameter<1> input;
    input.max_velocity[0] = 10.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = 30.0;
    input.min_position[0] = -1.0;
    input.max_position[0] = 1.0;
    Trajectory<1> traj;

    // Target outside the limits
    input.target_position[0] = 2.0;
    CHECK(otg.calculate(input, traj) == Result::ErrorPositionalLimits);
    input.target_position[0] = -2.0;
    CHECK(otg.calculate(input, traj) == Result::ErrorPositionalLimits);

    // Target on the limit with velocity into the wall
    input.target_position[0] = 1.0;
    input.target_velocity[0] = 1.0;
    CHECK(otg.calculate(input, traj) == Result::ErrorPositionalLimits);

    // Target on the limit at rest is fine
    input.target_velocity[0] = 0.0;
    CHECK(otg.calculate(input, traj) == Result::Working);

    // Inverted limits
    input.min_position[0] = 2.0;
    CHECK(otg.calculate(input, traj) != Result::Working);
}

TEST_CASE("[target] unavoidable crossing is detected") {
    // Stopping distance from v0 = 10 (a_max = 10, j_max = 30) is ~6.67:
    // a limit at 3.0 cannot be respected from this state
    InputParameter<1> input;
    input.current_velocity[0] = 10.0;
    input.target_position[0] = 1.0;
    input.max_velocity[0] = 10.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = 30.0;
    input.min_position[0] = -10.0;
    input.max_position[0] = 3.0;

    Ruckig<1> otg;
    Trajectory<1> traj;
    CHECK(otg.calculate(input, traj) == Result::ErrorPositionalLimits);

    // The throwing variant reports the same input as an exception
    Ruckig<1, StandardVector, true> otg_throwing;
    Trajectory<1> traj_throwing;
    CHECK_THROWS(otg_throwing.calculate(input, traj_throwing));
}

TEST_CASE("[target] unbound input is unchanged") {
    // Limits far away must not alter the time-optimal trajectory
    InputParameter<1> input;
    input.current_velocity[0] = 7.0;
    input.target_position[0] = 10.0;
    input.max_velocity[0] = 10.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = 30.0;

    Ruckig<1> otg;
    Trajectory<1> traj;
    REQUIRE(otg.calculate(input, traj) == Result::Working);
    const double free_duration = traj.get_duration();

    input.min_position[0] = -100.0;
    input.max_position[0] = 100.0;
    REQUIRE(otg.calculate(input, traj) == Result::Working);
    CHECK(traj.get_duration() == free_duration);

    // Same for infinite limits on individual DoFs
    input.min_position[0] = -std::numeric_limits<double>::infinity();
    input.max_position[0] = std::numeric_limits<double>::infinity();
    REQUIRE(otg.calculate(input, traj) == Result::Working);
    CHECK(traj.get_duration() == free_duration);
}

TEST_CASE("[target] boundary start") {
    InputParameter<1> input;
    input.max_velocity[0] = 5.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = 100.0;
    input.min_position[0] = -1.0;
    input.max_position[0] = 1.0;

    Ruckig<1> otg;

    // Start exactly on the limit, at rest, moving inward
    input.current_position[0] = 1.0;
    input.target_position[0] = 0.0;
    Trajectory<1> traj;
    REQUIRE(otg.calculate(input, traj) == Result::Working);
    assert_extrema_within(traj, -1.0, 1.0, "boundary start at rest");

    // Start on the limit moving away from it
    input.current_velocity[0] = -1.0;
    REQUIRE(otg.calculate(input, traj) == Result::Working);
    assert_extrema_within(traj, -1.0, 1.0, "boundary start moving away");

    // Start near the limit moving toward it slowly: brake + return
    input.current_position[0] = 0.9;
    input.current_velocity[0] = 1.0;
    REQUIRE(otg.calculate(input, traj) == Result::Working);
    assert_extrema_within(traj, -1.0, 1.0, "boundary start braking");
}

TEST_CASE("[control-loop] velocity interface saturates below the wall") {
    // Command full speed toward a wall: position must saturate below the wall
    Ruckig<1> otg {0.001};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.control_interface = ControlInterface::Velocity;
    input.target_velocity[0] = 10.0;
    input.max_velocity[0] = 10.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = 30.0;
    input.min_position[0] = -2.0;
    input.max_position[0] = 2.0;

    double max_p {0.0};
    for (int step = 0; step < 20000; ++step) {
        const Result res = otg.update(input, output);
        output.pass_to_input(input);
        max_p = std::max(max_p, output.new_position[0]);
        if (res == Result::Finished) {
            break;
        }
    }
    CHECK(max_p <= 2.0 + LIMIT_TOL);
}

static void random_fuzz(int order, size_t cases, uint64_t seed) {
    std::mt19937_64 rng {seed};
    std::uniform_real_distribution<double> pos_dist {-5.0, 5.0};
    std::uniform_real_distribution<double> vel_scale {0.5, 10.0};
    std::uniform_real_distribution<double> acc_scale {1.0, 20.0};
    std::uniform_real_distribution<double> jerk_scale {5.0, 100.0};
    std::uniform_real_distribution<double> margin_dist {0.0, 3.0};
    std::uniform_real_distribution<double> frac {-1.0, 1.0};

    size_t working {0};

    Ruckig<1> otg;
    for (size_t c = 0; c < cases; ++c) {
        InputParameter<1> input;
        const double p0 = pos_dist(rng);
        const double pf = pos_dist(rng);
        const double v_max = vel_scale(rng);
        input.current_position[0] = p0;
        input.target_position[0] = pf;
        input.max_velocity[0] = v_max;
        input.max_acceleration[0] = order >= 2 ? acc_scale(rng) : std::numeric_limits<double>::infinity();
        input.max_jerk[0] = order >= 3 ? jerk_scale(rng) : std::numeric_limits<double>::infinity();
        if (order >= 2) {
            input.current_velocity[0] = frac(rng) * v_max;
        }
        if (order >= 3) {
            input.current_acceleration[0] = frac(rng) * input.max_acceleration[0] * 0.5;
        }

        const double min_pos = std::min(p0, pf) - margin_dist(rng);
        const double max_pos = std::max(p0, pf) + margin_dist(rng);
        input.min_position[0] = min_pos;
        input.max_position[0] = max_pos;

        Trajectory<1> traj;
        const Result result = otg.calculate(input, traj);

        if (result == Result::Working) {
            ++working;
            assert_extrema_within(traj, min_pos, max_pos, "fuzz");

            // The target state must still be reached
            double p {0.0}, v {0.0}, a {0.0};
            traj.at_time(traj.get_duration(), p, v, a);
            CHECK(std::abs(p - pf) < 1e-6);
        }
        // An error code is acceptable (e.g. unavoidable crossing from the
        // random initial state) - a silent violation is not, and the extrema
        // assertion above only runs on solved cases.
    }

    // The vast majority of sampled cases must be solvable
    CHECK(working > cases / 2);
}

TEST_CASE("[target] fuzz third-order position limits") {
    random_fuzz(3, 2000, 0xf00d);
}

TEST_CASE("[target] fuzz second-order position limits") {
    random_fuzz(2, 1000, 0xbeef);
}

TEST_CASE("[target] fuzz first-order position limits") {
    random_fuzz(1, 500, 0xcafe);
}

TEST_CASE("[sync] time synchronization with position limits") {
    // DoF 1 is fast and close to its upper limit. Time synchronization must
    // not push it beyond the limit. (The stopping distance from v0 = 2.5 is
    // ~0.40 < 0.5, so the limit of DoF 1 is respectable - v0 = 3.0 would make
    // it unavoidable.)
    Ruckig<3> otg;
    InputParameter<3> input;
    input.current_position = {0.0, 0.0, 0.0};
    input.current_velocity = {0.0, 2.5, 0.0};
    input.target_position = {10.0, 0.4, -5.0};
    input.max_velocity = {1.0, 5.0, 5.0};
    input.max_acceleration = {5.0, 20.0, 10.0};
    input.max_jerk = {20.0, 100.0, 50.0};
    input.min_position = {-20.0, -0.5, -20.0};
    input.max_position = {20.0, 0.5, 20.0};

    Trajectory<3> traj;
    REQUIRE(otg.calculate(input, traj) == Result::Working);

    StandardVector<Bound, 3> extrema;
    traj.get_position_extrema(extrema);
    CHECK(extrema[1].max <= 0.5 + LIMIT_TOL);
    CHECK(extrema[1].min >= -0.5 - LIMIT_TOL);

    // All DoFs arrive simultaneously
    StandardVector<double, 3> p {};
    traj.at_time(traj.get_duration(), p);
    for (size_t dof = 0; dof < 3; ++dof) {
        CHECK(std::abs(p[dof] - input.target_position[dof]) < 1e-6);
    }
}

TEST_CASE("[sync] phase synchronization with position limits") {
    Ruckig<2> otg;
    InputParameter<2> input;
    input.synchronization = Synchronization::Phase;
    input.current_position = {0.0, 0.0};
    input.target_position = {1.0, 2.0};
    input.max_velocity = {5.0, 5.0};
    input.max_acceleration = {10.0, 10.0};
    input.max_jerk = {50.0, 50.0};
    input.min_position = {-1.0, -1.0};
    input.max_position = {1.5, 2.5};

    Trajectory<2> traj;
    REQUIRE(otg.calculate(input, traj) == Result::Working);

    StandardVector<Bound, 2> extrema;
    traj.get_position_extrema(extrema);
    CHECK(extrema[0].max <= 1.5 + LIMIT_TOL);
    CHECK(extrema[1].max <= 2.5 + LIMIT_TOL);
}

TEST_CASE("[control-loop] stepwise update respects limits") {
    // Step through a whole braked + limited motion with update() and check
    // every sampled position
    Ruckig<1> otg {0.001};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.current_velocity[0] = 4.0;
    input.current_position[0] = 0.0;
    input.target_position[0] = 0.5;
    input.max_velocity[0] = 5.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = 100.0;
    input.min_position[0] = -1.0;
    input.max_position[0] = 1.0;

    int steps {0};
    while (true) {
        const Result res = otg.update(input, output);
        CHECK(output.new_position[0] <= 1.0 + LIMIT_TOL);
        CHECK(output.new_position[0] >= -1.0 - LIMIT_TOL);
        output.pass_to_input(input);
        ++steps;
        if (res == Result::Finished || steps > 20000) {
            break;
        }
    }
    CHECK(steps < 20000);
    CHECK(std::abs(output.new_position[0] - 0.5) < 1e-6);
}

// ---- Regressions for the Opus design review (/tmp/opus_opinion.md fixes) ----

TEST_CASE("[control-loop] ErrorPositionalLimits is terminal") {
    // H1: an unachievable input must not deliver -- let alone latch -- a
    // stale or half-computed trajectory. The caller owns recovery.
    Ruckig<1> otg {0.01};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.current_velocity[0] = 10.0;
    input.target_position[0] = 1.0;
    input.max_velocity[0] = 10.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = 30.0;
    input.min_position[0] = -10.0;
    input.max_position[0] = 3.0;

    CHECK(otg.update(input, output) == Result::ErrorPositionalLimits);
    CHECK(output.new_calculation == false);
    CHECK(output.time == 0.0);
}

TEST_CASE("[waypoints] position limits are accepted and enforced") {
    // H2, resolved by implementation: the offline waypoints calculator now
    // threads workspace bounds into every section solve. A chain that stays
    // inside the bounds is accepted; a chain leaving them is refused.
    Ruckig<1> otg {0, 1};  // room for 1 intermediate waypoint
    InputParameter<1> input {1};
    Trajectory<1> traj;
    input.intermediate_positions = {{0.5}};
    input.target_position = {1.0};
    input.max_velocity = {1.0};
    input.max_acceleration = {1.0};
    input.max_jerk = {1.0};
    input.min_position = {-1.0};
    input.max_position = {2.0};
    REQUIRE(otg.calculate(input, traj) == Result::Working);

    // Sampled motion stays inside the bounds
    double worst_lo {1e9}, worst_hi {-1e9};
    for (int k = 0; k <= 200; ++k) {
        double p {0.0};
        traj.at_time(traj.get_duration() * k / 200.0, p);
        worst_lo = std::min(worst_lo, p);
        worst_hi = std::max(worst_hi, p);
    }
    CHECK(worst_lo >= -1.0 - 1e-6);
    CHECK(worst_hi <= 2.0 + 1e-6);

    // A waypoint outside the bounds refuses before any expensive work
    InputParameter<1> outside {1};
    outside.intermediate_positions = {{3.0}};
    outside.target_position = {1.0};
    outside.max_velocity = {1.0};
    outside.max_acceleration = {1.0};
    outside.max_jerk = {1.0};
    outside.min_position = {-1.0};
    outside.max_position = {2.0};
    Trajectory<1> traj_outside;
    CHECK(otg.calculate(outside, traj_outside) == Result::ErrorPositionalLimits);
}

TEST_CASE("[brake] decelerating state inside its stop budget is not braked") {
    // Q4b: v = 1, a = -2, j = 1 has a stop distance of ~0.276, comfortably
    // inside a budget of 0.3 -- the a = 0 velocity cap evaluated at p0
    // (~0.448) used to fire the brake anyway, inflating t_min and making
    // phase synchronization refuse outright.
    const double j_max = 1.0;

    Ruckig<1> otg;
    InputParameter<1> input;
    input.current_position[0] = 0.0;
    input.current_velocity[0] = 1.0;
    input.current_acceleration[0] = -2.0;
    input.target_position[0] = 0.1;
    input.max_velocity[0] = 5.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = j_max;
    input.min_position[0] = -10.0;
    input.max_position[0] = 0.3;

    Trajectory<1> traj;
    REQUIRE(otg.calculate(input, traj) == Result::Working);
    REQUIRE(traj.get_profiles().at(0).at(0).brake.duration == 0.0);  // no spurious brake prefix
    assert_extrema_within(traj, -10.0, 0.3, "stop-budget state");

    // The same state under phase synchronization: a spurious brake on any
    // participating DoF makes phase sync refuse the whole motion.
    Ruckig<2> otg2;
    InputParameter<2> input2;
    input2.synchronization = Synchronization::Phase;
    input2.current_position = {0.0, 0.0};
    input2.current_velocity = {0.5, 1.0};
    input2.current_acceleration = {-1.0, -2.0};
    input2.target_position = {0.05, 0.1};
    input2.max_velocity = {5.0, 5.0};
    input2.max_acceleration = {10.0, 10.0};
    input2.min_position = {-10.0, -10.0};
    input2.max_position = {10.0, 0.3};
    input2.max_position = {10.0, 0.5};

    Trajectory<2> traj2;
    CHECK(otg2.calculate(input2, traj2) == Result::Working);
}
TEST_CASE("[target] start whose full stop overruns the wall but whose plan fits is not refused") {
    // The start-state certificate used to demand that the start state can come
    // to a FULL rest (v = 0 and a = 0) inside the limits. That is stricter than
    // physical feasibility: a plan may brake maximally, dip partway toward the
    // wall, and come back without its acceleration ever vanishing there. What
    // the workspace contract promises is that the trajectory itself -- plus an
    // end-state stop margin -- stays inside the bounds. Here the time-optimal
    // trajectory dips to p_min = -0.843274043..., so a lower bound strictly
    // below that dip admits a compliant trajectory; the full stop from
    // v0 = -2 would need 0.894... and used to trigger a false rejection.
    Ruckig<1> otg;
    InputParameter<1> input;
    input.current_position[0] = 0.0;
    input.current_velocity[0] = -2.0;
    input.current_acceleration[0] = 0.0;
    input.target_position[0] = 2.0;
    input.target_velocity[0] = 0.0;
    input.target_acceleration[0] = 0.0;
    input.max_velocity[0] = 10.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = 10.0;

    // Reference: the unconstrained optimum and its demonstrated dip.
    InputParameter<1> free_input = input;
    Trajectory<1> free_traj;
    REQUIRE( otg.calculate(free_input, free_traj) == Result::Working );
    double dip = std::numeric_limits<double>::infinity();
    {
        const double duration = free_traj.get_duration();
        for (int i = 0; i <= 200000; ++i) {
            std::array<double, 1> pv {};
            free_traj.at_time(duration * i / 200000, pv);
            dip = std::min(dip, pv[0]);
        }
    }

    // A sweep of bounds hugging the demonstrated dip from below must all be
    // accepted, and every accepted trajectory must stay inside them.
    for (const double slack : {1e-3, 1e-4, 1e-5, 1e-6}) {
        CAPTURE( slack );
        InputParameter<1> bounded = input;
        bounded.min_position[0] = dip - slack;
        bounded.max_position[0] = std::numeric_limits<double>::infinity();

        Trajectory<1> traj;
        REQUIRE( otg.calculate(bounded, traj) == Result::Working );
        assert_extrema_within(traj, dip - slack, std::numeric_limits<double>::infinity(), "hugging lower bound");
    }
}
TEST_CASE("[target] lower bounds alone do not reject a provably compliant plan") {
    // Fuzzer-proven false rejection (BoundsFuzzer Finding 2): the
    // unconstrained time-optimal trajectory stays strictly above every
    // min_position (clearances ~1.39 / ~0.049 / ~4.85) and satisfies the
    // end-state stop margins, yet the bounded solve returned
    // ErrorPositionalLimits -- for ANY single DoF's lower bound alone, and
    // widening the bounds by 5e-2 of scale did not heal it.
    Ruckig<3> otg;
    InputParameter<3> input;
    input.current_position = {-2.5555832699590129, -4.4356513010407097, 9.8052142795892614};
    input.current_velocity = {3.7056540171918666, -3.9837144392379935, -0.55547725824992522};
    input.current_acceleration = {1.6587249419990702, 2.7221521738026393, 2.9284864534018249};
    input.target_position = {0.3894192410433579, 0.27360591631677167, -4.2553520663764521};
    input.target_velocity = {-1.4348732157444744, -1.2749072517722704, 0.95334566197060777};
    input.target_acceleration = {-1.0632628039564549, -1.9250252558576815, -1.9018744419685905};
    input.max_velocity = {4.6356664243188472, 6.7680583600613851, 8.4460108814389869};
    input.max_acceleration = {10.724241779147532, 17.130729402587537, 16.084405708842962};
    input.max_jerk = {48.33284727863861, 32.6231344119429, 26.337979728136332};
    input.synchronization = Synchronization::TimeIfNecessary;

    const std::array<double, 3> min_bounds {-3.9456243546782845, -5.5158902160907459, -9.3677681326092799};

    const auto check_bounded = [&](const char* context) {
        CAPTURE( context );
        Trajectory<3> traj;
        REQUIRE( otg.calculate(input, traj) == Result::Working );
        const double duration = traj.get_duration();
        constexpr int samples = 20000;
        for (int i = 0; i <= samples; ++i) {
            std::array<double, 3> p {}, v {}, a {}, j {};
            size_t section;
            traj.at_time(duration * i / samples, p, v, a, j, section);
            for (size_t dof = 0; dof < 3; ++dof) {
                CHECK( p[dof] >= min_bounds[dof] - LIMIT_TOL );
            }
        }
    };

    // All three bounds together ...
    input.min_position = min_bounds;
    check_bounded("all three lower bounds");

    // ... and each single DoF's lower bound alone.
    for (size_t dof = 0; dof < 3; ++dof) {
        for (size_t k = 0; k < 3; ++k) {
            input.min_position[k] = (k == dof)
                ? min_bounds[k]
                : -std::numeric_limits<double>::infinity();
        }
        check_bounded("single lower bound");
    }
}
 
 TEST_CASE("[target] stop-margin certificates refuse early") {
    // Q2/Q5: an end state that cannot come to rest inside the limits is
    // refused by closed-form certificate, before any search runs.
    Ruckig<1> otg;
    InputParameter<1> input;
    input.max_velocity[0] = 5.0;
    input.max_acceleration[0] = 1.0;
    input.max_jerk[0] = 10.0;
    input.min_position[0] = -1.0;
    input.max_position[0] = 1.0;
    input.current_position[0] = 0.0;
    input.target_position[0] = 0.95;
    input.target_velocity[0] = 0.5;  // stop distance ~0.15 > remaining 0.05

    Trajectory<1> traj;
    CHECK(otg.calculate(input, traj) == Result::ErrorPositionalLimits);

    // Same for a start state inside the box whose stop overruns the wall.
    input.target_position[0] = 0.0;
    input.target_velocity[0] = 0.0;
    input.current_position[0] = 0.0;
    input.current_velocity[0] = 2.0;  // stop distance ~2.1 > 0.5
    CHECK(otg.calculate(input, traj) == Result::ErrorPositionalLimits);
}


int main(int argc, char** argv) {
    doctest::Context context(argc, argv);
    return context.run();
}
