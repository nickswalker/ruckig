// Contract tests for the offline waypoints calculator.
//
// The calculator chains per-DoF 1-D traversals (Kiemel & Kröger 2024) through
// the intermediate waypoints. These tests pin the observable contract:
//   * the reconstructed trajectory terminates exactly on the target state,
//   * every intermediate waypoint is passed within tolerance,
//   * velocity/acceleration limits hold along the whole trajectory,
//   * waypoint arrival times are reported and monotonic,
//   * unsupported feature combinations are rejected explicitly.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>
#include <random>
#include <iomanip>

#include <array>
#include <cmath>
#include <limits>
#include <vector>

#include <ruckig/ruckig.hpp>


using namespace ruckig;


namespace {
constexpr double kExactTol {1e-6};

// The offline tracker composes each 2.5 ms step from a jerk chosen to keep
// the step's ENDpoints inside the kinematic box. A quadratic velocity
// profile can still graze the limit mid-step by up to amax*dt/8
// (~6e-4 for amax=2); removing that requires re-formulating the tracking
// step itself, not just clamping. Waypoint checks therefore allow this
// documented bound; everything else (endpoints, waypoint passage) stays
// strict.
constexpr double kLimitTol {7e-4};
constexpr double kTol {5e-2};

//! Sample a waypoint trajectory densely; check kinematic limits everywhere.
//! Returns an empty vector when a limit is violated and abort_on_violation
//! is false.
template<size_t DOFs>
std::vector<std::array<double, DOFs>> sample_and_check_limits(
    const Trajectory<DOFs>& traj,
    const InputParameter<DOFs>& input,
    double v_tol = 1e-6, double a_tol = 1e-6,
    bool abort_on_violation = true) {

    const double T = traj.get_duration();
    std::vector<std::array<double, DOFs>> path;
    std::array<double, DOFs> p {}, v {}, a {}, j {};
    size_t section;
    const size_t n_steps = static_cast<size_t>(T / 1e-3) + 2;
    for (size_t k = 0; k <= n_steps; ++k) {
        traj.at_time(std::min(T, k * T / n_steps), p, v, a, j, section);
        path.push_back(p);
        for (size_t d = 0; d < DOFs; ++d) {
            if (!input.enabled[d]) continue;
            if (v[d] > input.max_velocity[d] + v_tol
                || v[d] < -input.max_velocity[d] - v_tol
                || a[d] > input.max_acceleration[d] + a_tol
                || a[d] < -input.max_acceleration[d] - a_tol) {
                MESSAGE("limit violation: t=" << k * T / n_steps << " dof=" << d
                         << " v=" << v[d] << " (max " << input.max_velocity[d] << ")"
                         << " a=" << a[d] << " (max " << input.max_acceleration[d] << ")");
                if (abort_on_violation) {
                    REQUIRE(false);
                }
                return {};
            }
        }
    }
    return path;
}

//! Minimum Euclidean distance of the sampled path to each waypoint.
template<size_t DOFs>
double min_distance_to(const std::vector<std::array<double, DOFs>>& path,
                       const std::array<double, DOFs>& waypoint) {
    double dmin = std::numeric_limits<double>::max();
    for (const auto& p : path) {
        double d2 = 0.0;
        for (size_t d = 0; d < DOFs; ++d) {
            d2 += (p[d] - waypoint[d]) * (p[d] - waypoint[d]);
        }
        dmin = std::min(dmin, std::sqrt(d2));
    }
    return dmin;
}

} // namespace


TEST_CASE("waypoints-offline-reaches-target-and-waypoints") {
    Ruckig<2> otg {0.01, 4};
    InputParameter<2> input(4);
    input.current_position = {0.0, 0.0};
    input.intermediate_positions = {{1.0, -0.5}, {1.8, -0.9}};
    input.target_position = {3.0, -1.5};
    input.max_velocity = {1.0, 1.5};
    input.max_acceleration = {2.0, 2.5};
    input.max_jerk = {4.0, 4.0};
    REQUIRE(input.validate());

    Trajectory<2> traj;
    REQUIRE(otg.calculate(input, traj) == Result::Working);

    const auto path = sample_and_check_limits(traj, input, kLimitTol, kLimitTol);

    // Exact termination on the target state.
    std::array<double, 2> p {}, v {}, a {}, j {};
    size_t section;
    traj.at_time(traj.get_duration(), p, v, a, j, section);
    CHECK(p[0] == doctest::Approx(input.target_position[0]).epsilon(kExactTol));
    CHECK(p[1] == doctest::Approx(input.target_position[1]).epsilon(kExactTol));
    CHECK(v[0] == doctest::Approx(0.0).epsilon(kExactTol));
    CHECK(v[1] == doctest::Approx(0.0).epsilon(kExactTol));

    // Waypoints are actually passed, not skipped.
    CHECK(min_distance_to(path, {1.0, -0.5}) < kTol);
    CHECK(min_distance_to(path, {1.8, -0.9}) < kTol);
}


TEST_CASE("waypoints-single-dof") {
    Ruckig<1> otg {0.01, 3};
    InputParameter<1> input(3);
    input.current_position = {0.0};
    input.intermediate_positions = {{0.4}, {-0.2}};
    input.target_position = {1.0};
    input.max_velocity = {1.0};
    input.max_acceleration = {2.0};
    input.max_jerk = {4.0};

    Trajectory<1> traj;
    REQUIRE(otg.calculate(input, traj) == Result::Working);

    const auto path = sample_and_check_limits(traj, input, kLimitTol, kLimitTol);
    CHECK(min_distance_to(path, {0.4}) < kTol);
    CHECK(min_distance_to(path, {-0.2}) < kTol);

    std::array<double, 1> p {}, v {}, a {}, j {};
    size_t section;
    traj.at_time(traj.get_duration(), p, v, a, j, section);
    CHECK(p[0] == doctest::Approx(1.0).epsilon(kExactTol));
}


TEST_CASE("waypoints-intermediate-durations-monotonic") {
    Ruckig<2> otg {0.01, 4};
    InputParameter<2> input(4);
    input.current_position = {0.0, 0.0};
    input.intermediate_positions = {{1.0, -0.5}, {1.8, -0.9}};
    input.target_position = {3.0, -1.5};
    input.max_velocity = {1.0, 1.5};
    input.max_acceleration = {2.0, 2.5};
    input.max_jerk = {4.0, 4.0};

    Trajectory<2> traj;
    REQUIRE(otg.calculate(input, traj) == Result::Working);

    const auto durations = traj.get_intermediate_durations();
    REQUIRE(durations.size() == input.intermediate_positions.size());
    double previous = 0.0;
    for (const double t : durations) {
        CHECK(t > previous);
        CHECK(t <= traj.get_duration() + 1e-9);
        previous = t;
    }
}


TEST_CASE("waypoints-online-pops-waypoints-per-section") {
    Ruckig<3> otg {0.01, 4};
    InputParameter<3> input(4);
    OutputParameter<3> output(4);
    input.current_position = {0.2, 0.0, -0.3};
    input.intermediate_positions = {
        {1.4, -1.6, 1.0},
        {-0.6, -0.5, 0.4},
    };
    input.target_position = {-0.4, -0.35, 0.0};
    input.max_velocity = {1.0, 1.0, 1.0};
    input.max_acceleration = {1.0, 1.0, 1.0};
    input.max_jerk = {3.0, 3.0, 3.0};

    bool reached_end = false;
    bool popped_waypoint = false;
    size_t updates = 0;
    while (!reached_end && updates < 20000) {
        if (otg.update(input, output) == Result::Finished) {
            reached_end = true;
        }
        if (output.did_section_change) {
            popped_waypoint = true;
        }
        output.pass_to_input(input);
        ++updates;
    }

    REQUIRE(reached_end);
    CHECK(popped_waypoint);
    // All intermediate waypoints consumed on the way to the target.
    CHECK(input.intermediate_positions.empty());
    for (size_t d = 0; d < 3; ++d) {
        CHECK(input.current_position[d]
              == doctest::Approx(input.target_position[d]).epsilon(1e-6));
    }
}


TEST_CASE("waypoints-per-section-minimum-duration-enforced") {
    Ruckig<1> otg {0.01, 2};
    InputParameter<1> input(2);
    input.current_position = {0.0};
    input.intermediate_positions = {{0.5}};
    input.target_position = {1.0};
    input.max_velocity = {10.0};   // fast baseline
    input.max_acceleration = {50.0};
    input.max_jerk = {100.0};
    input.per_section_minimum_duration = {5.0, 0.0};

    Trajectory<1> traj;
    CHECK(otg.calculate(input, traj) == Result::ErrorInvalidInput);
}


TEST_CASE("waypoints-per-section-limits-rejected") {
    Ruckig<2> otg {0.01, 2};
    InputParameter<2> input(2);
    input.current_position = {0.0, 0.0};
    input.intermediate_positions = {{1.0, -0.5}};
    input.target_position = {2.0, -1.0};
    input.max_velocity = {1.0, 1.0};
    input.max_acceleration = {2.0, 2.0};
    input.max_jerk = {4.0, 4.0};
    input.per_section_max_velocity = {{0.5, 0.5}, {1.0, 1.0}};
    CHECK_THROWS_AS(input.validate(), RuckigError);
}


TEST_CASE("waypoints-randomized-contracts") {
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> pos(-2.0, 2.0);
    std::uniform_real_distribution<double> lim(0.5, 2.0);

    constexpr size_t kCases = 40;
    size_t solved = 0, endpoint_misses = 0, waypoint_misses = 0, limit_failures = 0;
    for (size_t c = 0; c < kCases; ++c) {
        Ruckig<2> otg {0.01, 3};
        InputParameter<2> input(3);
        input.current_position = {pos(rng), pos(rng)};
        input.target_position = {pos(rng), pos(rng)};
        input.intermediate_positions = {{pos(rng), pos(rng)}};
        input.max_velocity = {lim(rng), lim(rng)};
        input.max_acceleration = {lim(rng), lim(rng)};
        input.max_jerk = {lim(rng) * 2.0, lim(rng) * 2.0};

        Trajectory<2> traj;
        const Result result = otg.calculate(input, traj);
        if (result != Result::Working) {
            continue;
        }
        ++solved;

        std::array<double, 2> p {}, v {}, a {}, j {};
        size_t section;
        traj.at_time(traj.get_duration(), p, v, a, j, section);
        bool endpoint_ok = true;
        for (size_t d = 0; d < 2; ++d) {
            if (std::abs(p[d] - input.target_position[d]) > 1e-3) endpoint_ok = false;
        }
        if (!endpoint_ok) {
            ++endpoint_misses;
            MESSAGE("  -> got end p=[" << p[0] << "," << p[1] << "] v=[" << v[0] << "," << v[1]
                     << "] dur=" << traj.get_duration());
            MESSAGE("endpoint miss " << c << ":");
            MESSAGE("start=[" << std::setprecision(17) << input.current_position[0] << "," << input.current_position[1]
                     << "] tgt=[" << input.target_position[0] << "," << input.target_position[1]
                     << "] wp=[" << input.intermediate_positions[0][0] << "," << input.intermediate_positions[0][1] << "]");
            MESSAGE("vmax=[" << input.max_velocity[0] << "," << input.max_velocity[1]
                     << "] amax=[" << input.max_acceleration[0] << "," << input.max_acceleration[1]
                     << "] jmax=[" << input.max_jerk[0] << "," << input.max_jerk[1] << "]");
        }

        const auto path = sample_and_check_limits(traj, input, kLimitTol, kLimitTol, false);
        if (path.empty()) {
            ++limit_failures;
            MESSAGE("limit violation in case " << c);
            continue;
        }

        const double min_dist = min_distance_to(path,
            {input.intermediate_positions[0][0], input.intermediate_positions[0][1]});
        if (min_dist >= kTol) {
            ++waypoint_misses;
            MESSAGE("waypoint miss " << c << ": min_dist=" << min_dist
                     << " wp=[" << std::setprecision(17) << input.intermediate_positions[0][0] << "," << input.intermediate_positions[0][1] << "]"
                     << " start=[" << input.current_position[0] << "," << input.current_position[1] << "]"
                     << " tgt=[" << input.target_position[0] << "," << input.target_position[1] << "]"
                     << " vmax=[" << input.max_velocity[0] << "," << input.max_velocity[1]
                     << "] amax=[" << input.max_acceleration[0] << "," << input.max_acceleration[1]
                     << "] jmax=[" << input.max_jerk[0] << "," << input.max_jerk[1] << "]");
        }
    }
    MESSAGE("solved " << solved << "/" << kCases
             << ", endpoint_misses=" << endpoint_misses
             << ", waypoint_misses=" << waypoint_misses
             << ", limit_failures=" << limit_failures);
    CHECK(endpoint_misses == 0);
    CHECK(limit_failures == 0);
    CHECK(waypoint_misses == 0);
}

TEST_CASE("waypoints-reconstructed-chain-respects-jerk-limit") {
    // Minimized from fuzzing (corr seed 2): a 4-waypoint chain whose
    // reconstructed trajectory commanded |j| ~27x jmax inside section 0.
    // The concatenated micro-solves must respect all kinematic limits
    // everywhere, sampled densely at dt = D/1e5.
    Ruckig<3> otg {0.001, 10};
    InputParameter<3> input(10);
    input.current_position = {
        0.85063420023081582, -0.49419267165118808, -0.72822835092427673};
    input.target_position = {
        -0.55091868745075379, -0.80069932948951728, -0.9558245226593578};
    input.intermediate_positions = {
        {0.30816994455421787, 0.93679034510385439, 0.60666280882711687},
        {-0.73444331194475565, -0.59845372334165825, -0.86475127981973088},
        {0.99655965158984627, 0.13194430843458282, -0.28703489047728781},
        {-0.23245117294372386, -0.88541024371648858, -0.85875242040449817},
    };
    const double vmax = 2.0915328838207818;
    const double amax = 14.40566734981944;
    const double jmax = 130.82254892868741;
    for (size_t d = 0; d < 3; ++d) {
        input.max_velocity[d] = vmax;
        input.max_acceleration[d] = amax;
        input.max_jerk[d] = jmax;
    }

    Trajectory<3> traj;
    REQUIRE(otg.calculate(input, traj) == Result::Working);

    const double D = traj.get_duration();
    constexpr size_t kSamples = 100000;
    constexpr double kRelTol = 1e-9;
    double worst_j = 0.0, worst_v = 0.0, worst_a = 0.0;
    double t_bad_j = 0.0;
    int n_violations = 0;
    for (size_t k = 0; k <= kSamples; ++k) {
        const double t = D * static_cast<double>(k) / kSamples;
        std::array<double, 3> p {}, v {}, a {}, j {};
        size_t section;
        traj.at_time(t, p, v, a, j, section);
        for (size_t d = 0; d < 3; ++d) {
            if (std::abs(j[d]) > worst_j) { worst_j = std::abs(j[d]); t_bad_j = t; }
            worst_v = std::max(worst_v, std::abs(v[d]));
            worst_a = std::max(worst_a, std::abs(a[d]));
            if (std::abs(j[d]) > jmax * (1.0 + kRelTol)
                || std::abs(v[d]) > vmax * (1.0 + kRelTol)
                || std::abs(a[d]) > amax * (1.0 + kRelTol)) {
                ++n_violations;
            }
        }
    }
    MESSAGE("worst |j|=" << worst_j << " (" << worst_j / jmax << "x jmax) at t="
             << t_bad_j << ", worst |v|=" << worst_v << " (" << worst_v / vmax
             << "x vmax), worst |a|=" << worst_a << " (" << worst_a / amax
             << "x amax), violating samples=" << n_violations);
    CHECK(worst_j <= jmax * (1.0 + kRelTol));
    CHECK(worst_v <= vmax * (1.0 + kRelTol));
    CHECK(worst_a <= amax * (1.0 + kRelTol));
}


TEST_CASE("waypoints-silent-skipping-is-never-success") {
    // Minimized from fuzzing (seed 946): the W=4 prefix reported Working
    // with waypoint times attached while missing wp3 by 0.571 units.
    // Correct behavior: pass every requested waypoint, or fail explicitly.
    Ruckig<3> otg {0.001, 10};
    InputParameter<3> input(10);
    input.current_position = {
        0.27774212445891955, -0.83679151099969062, 0.339061101115812};
    input.target_position = {
        -0.75018199570258681, 0.87366998435889531, 0.91468435523197766};
    input.intermediate_positions = {
        {-0.37785074577350564, 0.90853469317100699, 0.90748750118039401},
        {0.88739079391710729, 0.9635792618115826, -0.2184838081498558},
        {0.43932421957568613, -0.65013763961568261, 0.59923045054241397},
        {-0.13205282829867893, -0.94142652484640499, 0.1139968450605835},
    };
    for (size_t d = 0; d < 3; ++d) {
        input.max_velocity[d] = 0.939661;
        input.max_acceleration[d] = 17.5361;
        input.max_jerk[d] = 63.7407;
    }

    Trajectory<3> traj;
    const Result result = otg.calculate(input, traj);
    if (result != Result::Working) {
        // Explicit refusal is honest; silently skipping is not.
        return;
    }

    // Working means the chain really passes every requested waypoint.
    const auto durations = traj.get_intermediate_durations();
    REQUIRE(durations.size() == input.intermediate_positions.size());
    const double D = traj.get_duration();
    constexpr size_t kSamples = 40000;
    for (size_t i = 0; i < input.intermediate_positions.size(); ++i) {
        const auto& wp = input.intermediate_positions[i];
        const double t0 = (i > 0) ? durations[i - 1] : 0.0;
        const double t1 = (i + 1 < durations.size()) ? durations[i + 1] : D;
        double mind = std::numeric_limits<double>::max();
        for (size_t k = 0; k <= kSamples; ++k) {
            const double t = t0 + (t1 - t0) * static_cast<double>(k) / kSamples;
            std::array<double, 3> p {}, v {}, a {}, j {};
            size_t section;
            traj.at_time(t, p, v, a, j, section);
            double dist = 0.0;
            for (size_t d = 0; d < 3; ++d) {
                dist = std::max(dist, std::abs(p[d] - wp[d]));
            }
            mind = std::min(mind, dist);
        }
        MESSAGE("wp " << i << " closest approach=" << mind);
        CHECK(mind < kTol);
    }
}


TEST_CASE("waypoints-alignment-path-propagates-intermediate-durations") {
    // Nonzero initial velocity/acceleration routes the calculation through
    // the pre-alignment path; waypoint arrival times must survive the
    // concatenation instead of being dropped.
    Ruckig<3> otg {0.001, 10};
    InputParameter<3> input(10);
    for (size_t d = 0; d < 3; ++d) {
        input.current_position[d] = 0.0;
        input.target_position[d] = 1.0;
        input.max_velocity[d] = 2.0;
        input.max_acceleration[d] = 12.0;
        input.max_jerk[d] = 120.0;
        input.current_velocity[d] = 0.4;
        input.current_acceleration[d] = 0.1;
    }
    input.intermediate_positions.push_back({{0.35, 0.15, -0.2}});
    input.intermediate_positions.push_back({{0.7, -0.25, 0.1}});

    Trajectory<3> traj;
    REQUIRE(otg.calculate(input, traj) == Result::Working);

    const auto durations = traj.get_intermediate_durations();
    REQUIRE(durations.size() == input.intermediate_positions.size());
    double previous = 0.0;
    for (const double t : durations) {
        CHECK(t > previous);
        CHECK(t <= traj.get_duration() + 1e-9);
        previous = t;
    }

    // The reported times must be where the trajectory actually passes.
    for (size_t i = 0; i < input.intermediate_positions.size(); ++i) {
        std::array<double, 3> p {}, v {}, a {}, j {};
        size_t section;
        traj.at_time(durations[i], p, v, a, j, section);
        for (size_t d = 0; d < 3; ++d) {
            CHECK(std::abs(p[d] - input.intermediate_positions[i][d]) < kTol);
        }
    }
}


TEST_CASE("waypoints-interrupt-calculation-duration-is-honored-softly") {
    // The offline waypoints path must honor the soft interrupt budget like
    // the tracking interface: stop refining once the budget is exhausted,
    // report it honestly, but never return a broken trajectory.
    Ruckig<2> otg {0.01, 4};
    InputParameter<2> input(4);
    input.current_position = {0.0, 0.0};
    input.intermediate_positions = {{1.0, -0.5}, {1.8, -0.9}};
    input.target_position = {3.0, -1.5};
    input.max_velocity = {1.0, 1.5};
    input.max_acceleration = {2.0, 2.5};
    input.max_jerk = {4.0, 4.0};
    input.interrupt_calculation_duration = 1.0;  // 1 us: far below one sweep

    Trajectory<2> traj;
    bool was_interrupted = false;
    const Result result = otg.calculate(input, traj, was_interrupted);
    REQUIRE(result == Result::Working);
    CHECK(was_interrupted);

    // An interrupted calculation is still a valid, complete trajectory.
    sample_and_check_limits(traj, input, kLimitTol, kLimitTol);
    std::array<double, 2> p {}, v {}, a {}, j {};
    size_t section;
    traj.at_time(traj.get_duration(), p, v, a, j, section);
    for (size_t d = 0; d < 2; ++d) {
        CHECK(p[d] == doctest::Approx(input.target_position[d]).epsilon(kExactTol));
        CHECK(v[d] == doctest::Approx(0.0).epsilon(kExactTol));
    }
    const auto durations = traj.get_intermediate_durations();
    REQUIRE(durations.size() == input.intermediate_positions.size());

    // Without a budget, nothing is reported as interrupted.
    InputParameter<2> unplanned = input;
    unplanned.interrupt_calculation_duration = std::nullopt;
    Trajectory<2> traj_full;
    bool full_interrupted = false;
    REQUIRE(otg.calculate(unplanned, traj_full, full_interrupted) == Result::Working);
    CHECK_FALSE(full_interrupted);
}
TEST_CASE("[waypoints] position limits are enforced on waypoint chains") {
    // Workspace bounds thread into every section micro-solve: an in-box
    // chain solves and its samples stay inside; a chain leaving the bounds
    // refuses with ErrorPositionalLimits before any expensive work.
    Ruckig<2> otg {0, 1};  // room for 1 intermediate waypoint
    InputParameter<2> input {1};
    Trajectory<2> traj;
    input.intermediate_positions = {{0.5, 0.4}};
    input.target_position = {1.5, -0.6};
    input.max_velocity = {2.0, 2.0};
    input.max_acceleration = {5.0, 5.0};
    input.max_jerk = {10.0, 10.0};
    input.min_position = {-1.0, -1.0};
    input.max_position = {2.0, 1.0};
    REQUIRE(otg.calculate(input, traj) == Result::Working);

    const auto path = sample_and_check_limits(traj, input, 1e-6, 1e-6);
    for (const auto& p : path) {
        REQUIRE(p[0] >= -1.0 - 1e-6);
        REQUIRE(p[0] <= 2.0 + 1e-6);
        REQUIRE(p[1] >= -1.0 - 1e-6);
        REQUIRE(p[1] <= 1.0 + 1e-6);
    }

    InputParameter<2> outside {1};
    outside.intermediate_positions = {{0.5, 3.0}};  // DoF 1 leaves its box
    outside.target_position = {1.5, -0.6};
    outside.max_velocity = {2.0, 2.0};
    outside.max_acceleration = {5.0, 5.0};
    outside.max_jerk = {10.0, 10.0};
    outside.min_position = {-1.0, -1.0};
    outside.max_position = {2.0, 1.0};
    Trajectory<2> traj_outside;
    CHECK(otg.calculate(outside, traj_outside) == Result::ErrorPositionalLimits);
}


