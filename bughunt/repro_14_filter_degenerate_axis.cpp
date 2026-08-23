// BUG #14 (minimal, confirmed): filter_intermediate_positions corrupts its
// corridor decision when ANY DoF has zero displacement between the anchor
// points: ruckig.hpp:138 divides by (pos_end - pos_start) = 0, producing
// inf/NaN that poisons std::max/std::min, so the threshold test silently
// degrades and OFF-LINE waypoints are dropped.
//
// Trigger: 2 DoF, motion purely along DoF 0 (DoF 1 constant), waypoint clearly
// off-line (distance 1.0 >> threshold 0.4). Expected: kept. Observed: dropped.
// Control without the degenerate axis: kept.
//
// Run: ./repro_14_filter_degenerate_axis    (exit 1 = bug present)
#include <cstdio>

#include <ruckig/ruckig.hpp>

using namespace ruckig;

int main() {
    Ruckig<2> otg;
    InputParameter<2> win;
    win.current_position = {0.0, 0.0};
    win.target_position = {2.0, 0.0};          // DoF 1 constant along the line
    win.intermediate_positions = {{1.0, 1.0}}; // distance to line = 1.0
    win.max_velocity = {5.0, 5.0};
    win.max_acceleration = {10.0, 10.0};
    win.max_jerk = {20.0, 20.0};
    std::array<double, 2> thr {0.4, 0.4};

    auto kept = otg.filter_intermediate_positions(win, thr);
    std::printf("degenerate-axis: kept=%zu (expected 1)\n", kept.size());

    // control: no zero-displacement axis
    InputParameter<2> w2;
    w2.current_position = {0.0, 0.3};
    w2.target_position = {2.0, -0.3};
    w2.intermediate_positions = {{1.0, 1.0}};
    w2.max_velocity = {5.0, 5.0};
    w2.max_acceleration = {10.0, 10.0};
    w2.max_jerk = {20.0, 20.0};
    auto kept2 = otg.filter_intermediate_positions(w2, thr);
    std::printf("control:          kept=%zu\n", kept2.size());

    if (kept.size() != 1 || kept2.size() != 1) {
        std::printf("FAIL: off-line waypoint dropped when a DoF has zero displacement\n");
        return 1;
    }
    std::printf("PASS (bug not triggered)\n");
    return 0;
}
