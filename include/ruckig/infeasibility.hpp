//! Machine-checkable infeasibility certificates for the third-order velocity
//! interface.
//!
//! These are *necessary* conditions: every limit-respecting trajectory must
//! satisfy them, so a violation of a rule proves that no admissible
//! trajectory exists for the input. They are deliberately conservative --
//! they never fire on an input merely because the solver cannot find a
//! solution. Soundness is checked empirically by the reference-enumerator
//! sweeps (a certificate firing on an input with a known valid solution is a
//! cert-conflict and fails the sweep).
//!
//! All rules are instances of the descent-bound argument used in the #213
//! infeasibility proof (doc/profile-strategy-audit.md). Writing g = -a
//! (dv/dt = -g), any trajectory reaching a descending target (af < 0) passes
//! through an interior instant whose velocity is at least
//! vf + (af^2 - M^2) / (2*jMax):
//!   - M = 0 when an acceleration zero-crossing before that instant is
//!     guaranteed by the acceleration signs or by the velocity delta;
//!   - otherwise the one-signed transition requires at least
//!     |af^2-a0^2|/(2*jMax) net velocity change, and a requested smaller delta
//!     itself proves that a zero-crossing must occur, again giving M = 0;
//!   - otherwise the never-crossing extremum weakens the bound by the
//!     endpoint acceleration closest to zero.
//! The mirrored rules cover ascending targets and, via time reversal, the
//! start state. When the forced value leaves the box, no admissible trajectory
//! exists (#213-body: 4 + (9-1)/6 = 5.33 > vMax = 5).
//!
//! All rules are gated on both endpoint states lying fully inside the
//! kinematic box -- velocity *and* acceleration. Entry latching keys on the
//! full state: a state whose acceleration starts outside its limits is
//! pre-entry until the brake recovers it, and every excursion on that way,
//! however large, is legal by contract. A certificate can only speak once
//! entry has happened at t = 0, i.e. when the start state is fully in-box;
//! the mirrored (time-reversed) rules require the same of the target.

#pragma once

#include <cmath>
#include <cstdlib>
#include <limits>

namespace ruckig::infeasibility {

//! Which rule fired; None means the input resists certification (its
//! refusal -- if any -- stays an open problem rather than a proven
//! infeasibility).
enum class Kind {
    None,
    StartUpwardDoom,
    StartDownwardDoom,
    StartUpwardAscent,
    StartDownwardAscent,
    TargetUpwardAscent,
    TargetDownwardAscent,
};

//! A fired certificate: which rule, the forced velocity extremum, and the box
//! edge it necessarily leaves.
struct Certificate {
    Kind kind{Kind::None};
    double bound{0.0};  //!< forced velocity extremum
    double limit{0.0};  //!< exceeded box edge (vMax or vMin)
};

//! The kinematic box a certificate speaks about.
struct Box {
    double v_min, v_max, a_min, a_max;
};

inline bool valid_jerk(double jMax) {
    return std::isfinite(jMax) && jMax > 0.0;
}

//! Slack matching the enumerator's classification tolerance: closed-form
//! duration dust sits far below this, genuine headroom far above.
constexpr double kSlack {1e-9};

inline bool endpoints_in_box(double v0, double a0, double vf, double af, const Box& box) {
    return v0 <= box.v_max + kSlack && v0 >= box.v_min - kSlack &&
        vf <= box.v_max + kSlack && vf >= box.v_min - kSlack &&
        a0 <= box.a_max + kSlack && a0 >= box.a_min - kSlack &&
        af <= box.a_max + kSlack && af >= box.a_min - kSlack;
}

//! Rules driven by the start state's own momentum: some interior instant's
//! velocity must lie above (upward) / below (downward) what the start alone
//! forces.
inline Certificate evaluate_velocity_start(double v0, double a0, double vf, double af, const Box& box, double jMax) {
    if (!valid_jerk(jMax) || !endpoints_in_box(v0, a0, vf, af, box)) {
        return {};
    }
    // A zero-duration same-state request is always feasible; a certificate
    // must not reject it merely because the state sits on a boundary.
    if (v0 == vf && a0 == af) {
        return {};
    }

    // Pinned at the box edge with acceleration still pointing out of it:
    // v'(0) = a0 leaves the box immediately, and no jerk budget acts fast
    // enough to prevent it. Require the exact boundary, not tolerance-sized
    // proximity: a short trajectory from vMax - epsilon can be feasible.
    if (a0 > 0.0 && v0 >= box.v_max && v0 <= box.v_max + kSlack) {
        return {Kind::StartUpwardDoom, v0, box.v_max};
    }
    if (a0 < 0.0 && v0 <= box.v_min && v0 >= box.v_min - kSlack) {
        return {Kind::StartDownwardDoom, v0, box.v_min};
    }

    // Time-reversed last-ascent: reversal negates accelerations and swaps
    // the endpoint roles, so the crossing guarantee reads off (af, v0 - vf)
    // instead of (a0, vf - v0), and the never-crossing reduction is supplied
    // by whichever endpoint acceleration is closest to zero. Note the
    // asymmetry between the two directions -- reversal flips which endpoint
    // supplies the reduction.
    if (a0 > 0.0) {
        const double one_signed_delta = std::abs(a0 * a0 - af * af) / (2.0 * jMax);
        const bool crossing_forced = (af < 0.0) || (vf < v0)
            || (vf - v0 < one_signed_delta - kSlack);
        const double M = crossing_forced ? 0.0 : std::min(std::abs(af), a0);
        const double bound = v0 + (a0 * a0 - M * M) / (2.0 * jMax);
        if (bound > box.v_max + kSlack) {
            return {Kind::StartUpwardAscent, bound, box.v_max};
        }
    }
    if (a0 < 0.0) {
        const double one_signed_delta = std::abs(a0 * a0 - af * af) / (2.0 * jMax);
        const bool crossing_forced = (af > 0.0) || (vf > v0)
            || (v0 - vf < one_signed_delta - kSlack);
        const double M = crossing_forced ? 0.0 : std::max(std::abs(af), -a0);
        const double bound = v0 - (a0 * a0 - M * M) / (2.0 * jMax);
        if (bound < box.v_min - kSlack) {
            return {Kind::StartDownwardAscent, bound, box.v_min};
        }
    }

    return {};
}

//! Rules about the velocity history any trajectory into the target must have
//! had.
inline Certificate evaluate_velocity_target(double v0, double a0, double vf, double af, const Box& box, double jMax) {
    if (!valid_jerk(jMax) || !endpoints_in_box(v0, a0, vf, af, box)) {
        return {};
    }

    if (af < 0.0) {
        const double one_signed_delta = std::abs(af * af - a0 * a0) / (2.0 * jMax);
        const bool crossing_forced = (a0 > 0.0) || (vf > v0)
            || (v0 - vf < one_signed_delta - kSlack);
        const double M = crossing_forced ? 0.0 : std::max(a0, af);
        const double bound = vf + (af * af - M * M) / (2.0 * jMax);
        if (bound > box.v_max + kSlack) {
            return {Kind::TargetUpwardAscent, bound, box.v_max};
        }
    }
    if (af > 0.0) {
        const double one_signed_delta = std::abs(af * af - a0 * a0) / (2.0 * jMax);
        const bool crossing_forced = (a0 < 0.0) || (vf < v0)
            || (vf - v0 < one_signed_delta - kSlack);
        const double M = crossing_forced ? 0.0 : std::min(a0, af);
        const double bound = vf - (af * af - M * M) / (2.0 * jMax);
        if (bound < box.v_min - kSlack) {
            return {Kind::TargetDownwardAscent, bound, box.v_min};
        }
    }

    return {};
}

//! First firing certificate across both rule sides.
inline Certificate evaluate_velocity(double v0, double a0, double vf, double af, const Box& box, double jMax) {
    const Certificate start = evaluate_velocity_start(v0, a0, vf, af, box, jMax);
    if (start.kind != Kind::None) {
        return start;
    }
    return evaluate_velocity_target(v0, a0, vf, af, box, jMax);
}

inline const char* kind_name(Kind kind) {
    switch (kind) {
        case Kind::StartUpwardDoom: return "start-upward-doom";
        case Kind::StartDownwardDoom: return "start-downward-doom";
        case Kind::StartUpwardAscent: return "start-upward-ascent";
        case Kind::StartDownwardAscent: return "start-downward-ascent";
        case Kind::TargetUpwardAscent: return "target-upward-ascent";
        case Kind::TargetDownwardAscent: return "target-downward-ascent";
        default: return "none";
    }
}

} // namespace ruckig::infeasibility
