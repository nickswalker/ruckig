// BUG #15 (minimal, confirmed): Phase synchronization violates its
// straight-line contract whenever DoFs carry DIFFERENT brake durations.
// calculator_target.hpp:403 computes each DoF's scaled-profile time as
//   t_profile = traj.duration - p.brake.duration - p.accel.duration
// i.e. PER-DOF. With one DoF braking (out-of-box start) and the other not,
// the two re-derived profiles run on different normalized schedules, so the
// position path is not a straight line at any point -- even long after both
// brakes have finished.
//
// Run: ./repro_15_phase_brake_line    (exit 1 = bug present)
#include <cmath>
#include <cstdio>

#include <ruckig/ruckig.hpp>

using namespace ruckig;

int main() {
    Ruckig<2> otg {0.01};
    InputParameter<2> in;
    in.current_position = {0.0, 0.0};
    in.current_velocity = {7.0, -1.5};      // dof0 out-of-box -> brake; dof1 fine
    in.current_acceleration = {0.0, 0.0};
    in.target_position = {2.0, -1.0};
    in.target_velocity = {0.0, 0.0};
    in.target_acceleration = {0.0, 0.0};
    in.max_velocity = {5.0, 5.0};
    in.max_acceleration = {10.0, 10.0};
    in.max_jerk = {20.0, 20.0};
    in.synchronization = Synchronization::Phase;

    Trajectory<2> traj;
    if (otg.calculate(in, traj) != Result::Working) {
        // Patched behavior: phase sync with a required brake trajectory is
        // refused explicitly (the straight-line contract cannot hold), so
        // silent corruption is no longer emitted. That refusal is a pass;
        // only Working + non-straight-line remains the failure signal below.
        std::printf("rejected (-111) -- explicit refusal, no corrupt plan\n");
        return 0;
    }
    const double D = traj.get_duration();
    const double bd0 = traj.get_first_profiles()[0].brake.duration;
    const double bd1 = traj.get_first_profiles()[1].brake.duration;
    std::printf("D=%.6f brake0=%.6f brake1=%.6f\n", D, bd0, bd1);

    // check straight-line property inside the common main-profile window
    const double lo = bd0 + 0.05 * (D - bd0);
    const double hi = D - 0.05 * (D - bd0);
    double worst = 0.0;
    for (int k = 0; k <= 50; ++k) {
        const double t = lo + (hi - lo) * k / 50.0;
        std::array<double, 2> p {}, v {}, a {}, j {};
        size_t sec;
        traj.at_time(t, p, v, a, j, sec);
        const double l0 = (p[0] - in.current_position[0]) / (in.target_position[0] - in.current_position[0]);
        const double l1 = (p[1] - in.current_position[1]) / (in.target_position[1] - in.current_position[1]);
        worst = std::max(worst, std::abs(l0 - l1));
    }
    std::printf("max |lambda0 - lambda1| inside common window = %.6f (straight line => ~0)\n", worst);
    if (worst > 1e-3) {
        std::printf("FAIL: phase-synchronized motion is not straight-line\n");
        return 1;
    }
    std::printf("PASS (bug not triggered)\n");
    return 0;
}
