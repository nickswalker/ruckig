// BUG #5 (minimal, confirmed): validate_input ACCEPTS a first-order
// velocity-control input, but calculate() can never solve it -- the build has
// no velocity_first_step* solver path (see CMakeLists.txt source list).
// Every such input returns ErrorExecutionTimeCalculation (-110), i.e. an
// internal-failure code instead of "unsupported combination".
//
// validate_input's contract (README): "check that Ruckig is able to generate
// a trajectory before the actual calculation step" -> this is a false accept.
//
// Run: ./repro_05_first_order_velocity   (exit 1 = bug present)
#include <cstdio>

#include <ruckig/ruckig.hpp>

using namespace ruckig;

int main() {
    Ruckig<1> otg;
    InputParameter<1> in;
    in.current_position = {0.0};
    in.current_velocity = {2.0};
    in.current_acceleration = {0.0};
    in.target_position = {5.0};
    in.target_velocity = {-3.0};
    in.max_velocity = {5.0};
    in.max_acceleration = {std::numeric_limits<double>::infinity()};  // first order
    in.max_jerk = {std::numeric_limits<double>::infinity()};          // first order
    in.control_interface = ControlInterface::Velocity;

    // Bool-query form: the default template argument throws on invalid
    // input like every other validation failure; this repro asks for the
    // boolean contract.
    const bool accepted = otg.validate_input<false>(in, true, true);
    Trajectory<1> traj;
    const int r = otg.calculate(in, traj);

    std::printf("validate_input: %s\n", accepted ? "ACCEPT" : "reject");
    std::printf("calculate:      %d (%s)\n", r,
                r == Result::Working ? "Working" : r == Result::ErrorExecutionTimeCalculation
                                                          ? "ErrorExecutionTimeCalculation"
                                                          : "other");
    if (accepted && r != Result::Working) {
        std::printf("FAIL: input validated as generatable but calculation always fails\n");
        return 1;
    }
    std::printf("PASS (bug not triggered)\n");
    return 0;
}
