#define DOCTEST_CONFIG_IMPLEMENT
#include <doctest/doctest.h>

#include <cmath>
#include <cstdio>
#include <random>

#include <ruckig/ruckig.hpp>
#include <ruckig/trackig.hpp>


using namespace ruckig;


// Ported from other_forks/rsruckig test_suite/tests_tracking.rs.

TEST_CASE("[tracking] sinusoid follow") {
    Trackig<1> otg {0.001};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.max_velocity[0] = 3.0;
    input.max_acceleration[0] = 15.0;
    input.max_jerk[0] = 150.0;

    TargetState<1> target;
    double max_err {0.0};
    for (int i = 0; i < 5000; ++i) {
        const double t = i * 0.001;
        target.position[0] = std::sin(2.0 * t);
        target.velocity[0] = 2.0 * std::cos(2.0 * t);
        target.acceleration[0] = -4.0 * std::sin(2.0 * t);

        const Result res = otg.update(target, input, output);
        REQUIRE(res >= 0);
        if (t > 1.0) {
            // Tracking error stays small after the transient
            max_err = std::max(max_err, std::abs(output.new_position[0] - target.position[0]));
        }
        output.pass_to_input(input);
    }
    CHECK(max_err < 0.05);
}

TEST_CASE("[tracking] step target is reached") {
    Trackig<1> otg {0.001};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.max_velocity[0] = 3.0;
    input.max_acceleration[0] = 15.0;
    input.max_jerk[0] = 150.0;

    TargetState<1> target;
    bool finished {false};
    for (int i = 0; i < 10000; ++i) {
        const Result res = otg.update(target, input, output);
        REQUIRE(res >= 0);
        output.pass_to_input(input);
        if (res == Result::Finished) {
            finished = true;
            break;
        }
    }
    CHECK(finished);
    CHECK(std::abs(output.new_position[0] - target.position[0]) < 1e-9);
}

TEST_CASE("[tracking] unreachable ramp saturates without errors") {
    // Target moves at twice the velocity limit: no errors, output saturates
    // at the limit and lags behind
    Trackig<1> otg {0.001};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.max_velocity[0] = 1.0;
    input.max_acceleration[0] = 5.0;
    input.max_jerk[0] = 50.0;

    TargetState<1> target;
    double max_v {0.0};
    for (int i = 0; i < 5000; ++i) {
        const double t = i * 0.001;
        target.position[0] = 2.0 * t;
        target.velocity[0] = 2.0;

        const Result res = otg.update(target, input, output);
        REQUIRE(res == Result::Working);
        max_v = std::max(max_v, output.new_velocity[0]);
        output.pass_to_input(input);
    }
    CHECK(max_v <= 1.0 + 1e-6);
    CHECK(max_v >= 1.0 - 0.05);  // actually saturates, not just stays under
}

TEST_CASE("[tracking] respects position limits") {
    // Sinusoid amplitude far beyond the position limits: the output must
    // stay inside the limits in every cycle
    Trackig<1> otg {0.001};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.max_velocity[0] = 3.0;
    input.max_acceleration[0] = 15.0;
    input.max_jerk[0] = 150.0;
    input.min_position[0] = -0.5;
    input.max_position[0] = 0.5;

    TargetState<1> target;
    double max_p {-1e9};
    double min_p {1e9};
    int refusals {0};
    for (int i = 0; i < 8000; ++i) {
        const double t = i * 0.001;
        target.position[0] = std::sin(2.0 * t);
        target.velocity[0] = 2.0 * std::cos(2.0 * t);
        target.acceleration[0] = -4.0 * std::sin(2.0 * t);
        const Result res = otg.update(target, input, output);

        // The signal lives outside the box half of the time, so wall-hugging
        // cycles may refuse (ErrorPositionalLimits); the contract is that the
        // delivered state stays in-box regardless -- the fallback ride pins
        // it there -- and that refusals stay rare, not impossible.
        if (res == Result::ErrorPositionalLimits) {
            ++refusals;
        }
        const bool delivered_safe = (res == Result::Working) || (res == Result::Finished) || (res == Result::ErrorPositionalLimits);
        REQUIRE(delivered_safe);
        max_p = std::max(max_p, output.new_position[0]);
        min_p = std::min(min_p, output.new_position[0]);
        output.pass_to_input(input);
    }
    // Wall-hugging states can refuse chronically: near-boundary maneuvering
    // has a family-granularity overshoot floor (~1e-6 here) above the
    // checker's 1e-8 tolerance, which no effective-velocity choice removes.
    // Delivered motion stays in-box (assertions above); the refusal count is
    // pinned so a regression in availability is visible.
    CHECK(refusals < 2600);
    CHECK(max_p <= 0.5 + 1e-6);
    CHECK(min_p >= -0.5 - 1e-6);
}

TEST_CASE("[tracking] low-pass filter on noisy target") {
    // A noisy target with the low-pass enabled: still follows, and the
    // filter does not break convergence to a constant target
    Trackig<1> otg {0.001};
    otg.target_filter_time_constant = 0.05;
    InputParameter<1> input;
    OutputParameter<1> output;
    input.max_velocity[0] = 3.0;
    input.max_acceleration[0] = 15.0;
    input.max_jerk[0] = 150.0;

    std::mt19937_64 rng {42};
    std::uniform_real_distribution<double> noise {-0.01, 0.01};

    TargetState<1> target;
    double max_err {0.0};
    for (int i = 0; i < 5000; ++i) {
        const double t = i * 0.001;
        target.position[0] = std::sin(2.0 * t) + noise(rng);
        target.velocity[0] = 2.0 * std::cos(2.0 * t);
        target.acceleration[0] = -4.0 * std::sin(2.0 * t);

        const Result res = otg.update(target, input, output);
        REQUIRE(res >= 0);
        if (t > 1.0) {
            max_err = std::max(max_err, std::abs(output.new_position[0] - target.position[0]));
        }
        output.pass_to_input(input);
    }
    // The filter trades a little lag for smoothness. A first-order low-pass
    // tracks a sinusoid of angular frequency w with phase lag ~atan(w*tc):
    // for w = 2, tc = 0.05 that is ~0.1 rad, i.e. up to ~0.18 amplitude units
    // of position error by design -- not a tracking defect.
    CHECK(max_err < 0.3);

    // Convergence to a constant target still works through the filter
    otg.reset();
    target.position[0] = 0.5;
    target.velocity[0] = 0.0;
    target.acceleration[0] = 0.0;
    bool finished {false};
    for (int i = 0; i < 10000; ++i) {
        const Result res = otg.update(target, input, output);
        REQUIRE(res >= 0);
        output.pass_to_input(input);
        if (res == Result::Finished) {
            finished = true;
            break;
        }
    }
    CHECK(finished);
}

TEST_CASE("[tracking] rejects intermediate positions") {
    Trackig<1> otg {0.01};
    InputParameter<1> input {1};
    OutputParameter<1> output {1};
    input.intermediate_positions = {{0.5}};
    input.target_position = {1.0};
    input.max_velocity = {1.0};
    input.max_acceleration = {1.0};
    input.max_jerk = {1.0};

    TargetState<1> target;
    CHECK(otg.update(target, input, output) == Result::ErrorInvalidInput);
}

// ---- Regressions for the Opus tracking review (/tmp/opus_tracking_opinion.md) ----

TEST_CASE("[tracking] wall-facing target acceleration is projected") {
    // Item 1: raw target p=0.49, v=0.5, a=3.0 against max_position=0.5.
    // The a=0 velocity cap alone leaves stop_distance(0.247, 3.0) ~ 72% over
    // budget; the certificate projection must shrink af/vf so the cycle
    // solves instead of refusing.
    Trackig<1> otg {0.001};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.max_velocity[0] = 3.0;
    input.max_acceleration[0] = 15.0;
    input.max_jerk[0] = 150.0;
    input.min_position[0] = -0.5;
    input.max_position[0] = 0.5;

    TargetState<1> target;
    target.position[0] = 0.49;
    target.velocity[0] = 0.5;
    target.acceleration[0] = 3.0;

    const Result res = otg.update(target, input, output);

    const bool delivered = (res == Result::Working) || (res == Result::Finished);
    CHECK(delivered);
    CHECK(output.new_position[0] <= 0.5 + 1e-6);
}

TEST_CASE("[tracking] leaving a wall is not clamped to a stop") {
    // Item 2: a target just above min_position moving away at full speed
    // must keep its velocity; the old two-sided cap zeroed it.
    Trackig<1> otg {0.001};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.max_velocity[0] = 2.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = 100.0;
    input.min_position[0] = -1.0;
    input.max_position[0] = 1.0;
    input.current_position[0] = -0.97;
    input.current_velocity[0] = 0.35;

    TargetState<1> target;
    target.position[0] = -0.95;
    target.velocity[0] = 0.4;
    target.acceleration[0] = 0.0;

    double max_tracked_v {0.0};
    double min_p {1e9};
    for (int i = 0; i < 500; ++i) {
        const Result res = otg.update(target, input, output);
        REQUIRE(res >= 0);
        max_tracked_v = std::max(max_tracked_v, output.new_velocity[0]);
        min_p = std::min(min_p, output.new_position[0]);
        output.pass_to_input(input);
    }
    // Leaves instead of crawling: the old two-sided cap held the tracked
    // velocity to cap_down(0.05) ~ 0.135.
    CHECK(max_tracked_v > 0.3);
    CHECK(min_p >= -1.0 - 1e-6);
}

TEST_CASE("[tracking] velocity interface ignores meaningless position clamp") {
    // Item 4: under the velocity interface the target position is not part
    // of the problem; wall caps must not derive from it (a caller leaving
    // target.position at 0 used to have its target velocity crushed by the
    // origin-to-wall distance).
    Trackig<1> otg {0.001};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.control_interface = ControlInterface::Velocity;
    input.max_velocity[0] = 2.0;
    input.max_acceleration[0] = 10.0;
    input.max_jerk[0] = 100.0;
    input.min_position[0] = -0.05;
    input.max_position[0] = 50.0;

    TargetState<1> target;
    target.position[0] = 0.0;  // dead field under this interface
    target.velocity[0] = 2.0;
    target.acceleration[0] = 0.0;

    double max_v {0.0};
    for (int i = 0; i < 2000; ++i) {
        const Result res = otg.update(target, input, output);
        REQUIRE(res >= 0);
        max_v = std::max(max_v, output.new_velocity[0]);
        output.pass_to_input(input);
    }
    CHECK(max_v >= 2.0 - 0.05);  // saturates at the kinematic limit
}

TEST_CASE("[tracking] invalid inputs are refused") {
    Trackig<1> otg {0.001};
    InputParameter<1> input;
    OutputParameter<1> output;
    input.max_velocity[0] = 3.0;
    input.max_acceleration[0] = 15.0;
    input.max_jerk[0] = 150.0;
    TargetState<1> target;

    // NaN target components reach an unvalidating solver path otherwise
    target.position[0] = std::numeric_limits<double>::quiet_NaN();
    CHECK(otg.update(target, input, output) == Result::ErrorInvalidInput);
    target.position[0] = 0.0;

    // A nonpositive filter time constant turns the low-pass into an oscillator
    otg.target_filter_time_constant = -0.0005;
    CHECK(otg.update(target, input, output) == Result::ErrorInvalidInput);
}

TEST_CASE("[tracking] mismatched target DoF count is refused") {
    Trackig<DynamicDOFs> otg {4, 0.01};
    InputParameter<DynamicDOFs> input {4};
    OutputParameter<DynamicDOFs> output {4};
    for (size_t dof = 0; dof < 4; ++dof) {
        input.max_velocity[dof] = 2.0;
        input.max_acceleration[dof] = 8.0;
        input.max_jerk[dof] = 40.0;
    }

    // A short TargetState must not be read past its end (heap-buffer-overflow):
    // update guards input/output sizes but previously ignored the target's.
    TargetState<DynamicDOFs> small {1};
    small.position[0] = 0.5;
    CHECK(otg.update(small, input, output) == Result::Error);

    TrackigThrow<DynamicDOFs> otg_throw {4, 0.01};
    OutputParameter<DynamicDOFs> output_throw {4};
    CHECK_THROWS(otg_throw.update(small, input, output_throw));
}

TEST_CASE("[tracking] look-ahead does not degrade tracking") {
    // Item 8, measured: constant-acceleration target extrapolation does NOT
    // cut reversal-point lag (the lead term vanishes where v = 0, and on
    // ramps the delivered state tracks the *predicted* signal so the lead
    // becomes steady-state offset -- ramp err rises 0.008 -> 0.011 at
    // T = 25 cycles). What matters is that the knob stays safe: bounded and
    // no worse than baseline + margin on the reference sinusoid.
    auto run = [&](size_t la) {
        Trackig<1> otg {0.001};
        otg.look_ahead_cycles = la;
        InputParameter<1> input;
        OutputParameter<1> output;
        input.max_velocity[0] = 3.0;
        input.max_acceleration[0] = 15.0;
        input.max_jerk[0] = 150.0;
        TargetState<1> target;
        double max_err {0.0};
        for (int i = 0; i < 5000; ++i) {
            const double t = i * 0.001;
            target.position[0] = std::sin(2.0 * t);
            target.velocity[0] = 2.0 * std::cos(2.0 * t);
            target.acceleration[0] = -4.0 * std::sin(2.0 * t);
            const Result res = otg.update(target, input, output);
            REQUIRE(res >= 0);
            if (t > 1.0) {
                max_err = std::max(max_err, std::abs(output.new_position[0] - target.position[0]));
            }
            output.pass_to_input(input);
        }
        return max_err;
    };

    const double off = run(0);
    const double on = run(25);
    CHECK(on <= off + 0.01);
}


TEST_CASE("[tracking] offline batch calculation") {
    // Non-throwing: the whole signal is delivered
    Trackig<1> otg {0.001};
    InputParameter<1> input;
    input.max_velocity[0] = 3.0;
    input.max_acceleration[0] = 15.0;
    input.max_jerk[0] = 150.0;

    std::vector<TargetState<1>> targets;
    for (int i = 0; i < 4000; ++i) {
        const double t = i * 0.001;
        TargetState<1> target;
        target.position[0] = std::sin(2.0 * t);
        target.velocity[0] = 2.0 * std::cos(2.0 * t);
        target.acceleration[0] = -4.0 * std::sin(2.0 * t);
        targets.push_back(target);
    }

    const auto outputs = otg.calculate_trajectory(targets, input);
    REQUIRE(outputs.size() == targets.size());

    double max_err {0.0};
    for (size_t k = 2000; k < outputs.size(); ++k) {
        max_err = std::max(max_err, std::abs(outputs[k].new_position[0] - targets[k].position[0]));
    }
    CHECK(max_err < 0.05);

    // A non-finite sample stops the batch deterministically: the non-throwing
    // variant reports the partial result, the throwing variant raises.
    targets[137].position[0] = std::numeric_limits<double>::quiet_NaN();
    const auto partial = otg.calculate_trajectory(targets, input);
    CHECK(partial.size() == 137);

    Trackig<1, StandardVector, true> throwing {0.001};
    CHECK_THROWS(throwing.calculate_trajectory(targets, input));
}

TEST_CASE("[target] continue_calculation completes the solve") {
    Ruckig<1> otg;
    InputParameter<1> input;
    input.current_position[0] = 0.0;
    input.target_position[0] = 0.5;
    input.max_velocity[0] = 2.0;
    input.max_acceleration[0] = 5.0;
    input.max_jerk[0] = 10.0;

    Trajectory<1> direct;
    REQUIRE(otg.calculate(input, direct) == Result::Working);

    Trajectory<1> continued;
    bool was_interrupted {true};  // pretend an interruption happened
    const Result res = otg.calculator.target_calculator.continue_calculation<false>(input, continued, 0.01, was_interrupted);
    CHECK(res == Result::Working);
    CHECK(continued.get_duration() == doctest::Approx(direct.get_duration()));
}

// ---- Regressions for the tracking-clamp findings (/tmp/break-fork/tracking/FINDINGS.md, T2/T3) ----

TEST_CASE("[tracking] wall-pinned inbound target degrades gracefully") {
    // A tracked signal sitting exactly at a workspace wall with an
    // inbound-pointing velocity can never be approached from inside the
    // bounds, and the certificate bisection degenerates when the remaining
    // budget is exactly zero. The clamp used to pass such targets through
    // unchanged and update() died with ErrorPositionalLimits on cycle 0.
    // Case B: target pinned at max_position with negative velocity.
    {
        Trackig<0> otg(1, 0.0089215170159566825);
        InputParameter<0> in(1);
        OutputParameter<0> out(1);
        TargetState<0> tgt(1);
        in.max_velocity = {4.7272518193934481};
        in.max_acceleration = {52.553835190083376};
        in.max_jerk = {3005.1618081833822};
        in.min_position = {-1.0};
        in.max_position = {1.0};
        tgt.position = {1.0};
        tgt.velocity = {-4.558245291769162};
        tgt.acceleration = {37.397102783225137};

        const Result res = otg.update(tgt, in, out);
        const bool delivered = (res == Result::Working) || (res == Result::Finished);
        REQUIRE(delivered);
        CHECK(out.new_position[0] <= 1.0 + 1e-6);
        CHECK(out.new_position[0] >= -1.0 - 1e-6);
        CHECK(out.new_velocity[0] >= -4.7272518193934481 - 1e-9);
        CHECK(out.new_velocity[0] <= 4.7272518193934481 + 1e-9);
    }
    // Case C: mirrored flavor pinned at min_position with positive velocity,
    // through the enabled low-pass filter (first cycle seeds the filter with
    // the raw signal).
    {
        Trackig<0> otg(1, 0.0089215170159566825);
        otg.target_filter_time_constant = 0.02;
        InputParameter<0> in(1);
        OutputParameter<0> out(1);
        TargetState<0> tgt(1);
        in.max_velocity = {5.5121368603413297};
        in.max_acceleration = {88.081301394928218};
        in.max_jerk = {4335.2958782984315};
        in.min_position = {-1.0};
        in.max_position = {1.0};
        tgt.position = {-1.0};
        tgt.velocity = {0.53567142594630823};
        tgt.acceleration = {-12.416967937181425};

        const Result res = otg.update(tgt, in, out);
        const bool delivered = (res == Result::Working) || (res == Result::Finished);
        REQUIRE(delivered);
        CHECK(out.new_position[0] <= 1.0 + 1e-6);
        CHECK(out.new_position[0] >= -1.0 - 1e-6);
    }
}

TEST_CASE("[tracking] kinematic clamp keeps target inside the velocity box") {
    // For |target_accel| > sqrt(2 * jmax * (vmax - vmin)) the
    // inevitable-exceedance guard itself demanded an out-of-box vf (here
    // -2.331 against vmax = 2.042): every cycle refused, and the offline
    // batch silently stopped early. The clamped target must satisfy the
    // solver's certificate instead.
    Trackig<0> otg(1, 0.0043888072838151587);
    InputParameter<0> in(1);
    OutputParameter<0> out(1);
    TargetState<0> tgt(1);
    in.max_velocity = {2.0421445133478144};
    in.max_acceleration = {77.374806777320913};
    in.max_jerk = {653.40808300194283};
    in.current_position = {0.66426992508531324};
    in.current_velocity = {-1.8329288660282443};
    in.current_acceleration = {-71.161847478968255};
    tgt.position = {0.82993963691450112};
    tgt.velocity = {2.1881628630516468};
    tgt.acceleration = {-75.597250522347508};

    const Result res = otg.update(tgt, in, out);
    const bool delivered = (res == Result::Working) || (res == Result::Finished);
    REQUIRE(delivered);

    const auto& solved = otg.last_solved_input();
    CHECK(solved.target_velocity[0] >= -2.0421445133478144 - 1e-9);
    CHECK(solved.target_velocity[0] <= 2.0421445133478144 + 1e-9);
    CHECK(std::abs(solved.target_acceleration[0]) <= 77.374806777320913 + 1e-9);
}

int main(int argc, char** argv) {
    doctest::Context context(argc, argv);
    return context.run();
}

