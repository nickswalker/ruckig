#pragma once

#include <array>
#include <cmath>
#include <iostream>

#include <ruckig/utils.hpp>


namespace ruckig {

//! Exact distance traveled until a full stop (v = 0, a = 0) from state (v, a),
//! decelerating with peak acceleration bounded by `aMin` (<= 0) and jerk bounded
//! by `jMax` (> 0, finite). Returns 0.0 if the state never moves forward.
//!
//! The stop profile is the time- and distance-optimal three-phase profile:
//! jerk -jMax until the peak deceleration, optional hold, jerk +jMax back to zero
//! so that v reaches 0 exactly when a reaches 0.
double stop_distance_third_order(double v, double a, double aMin, double jMax);

//! Distance traveled until a full stop from velocity `v` with acceleration bounded
//! by `aMin` (< 0), for the second-order case (infinite jerk).
inline double stop_distance_second_order(double v, double aMin) {
    if (v <= 0.0) {
        return 0.0;
    }
    return v * v / (2.0 * std::abs(aMin));
}

//! Maximum velocity (with a = 0) from which a full jerk-limited stop covers a
//! distance of at most `d`, with peak deceleration `|aMin|` and jerk `jMax`.
//! Inverse of stop_distance_third_order for a = 0.
double velocity_cap_third_order(double d, double aMin, double jMax);

//! Maximum velocity from which a stop with acceleration `|aMin|` covers at most `d`
//! (second-order case, infinite jerk).
inline double velocity_cap_second_order(double d, double aMin) {
    if (d <= 0.0) {
        return 0.0;
    }
    return std::sqrt(2.0 * std::abs(aMin) * d);
}


//! Calculates (pre- or post-) profile to get current or final state below the limits
class BrakeProfile {
    static constexpr double eps {2.2e-14};

    void acceleration_brake(double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax);
    void velocity_brake(double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax);

public:
    //! Overall duration
    double duration {0.0};

    //! Profile information for a two-step profile
    std::array<double, 2> t {}, j {}, a {}, v {}, p {};

    //! Calculate brake trajectory for third-order position interface
    void get_position_brake_trajectory(double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax);

    //! Calculate brake trajectory for second-order position interface
    void get_second_order_position_brake_trajectory(double v0, double vMax, double vMin, double aMax, double aMin);
    //! Position-limit-aware variant of get_position_brake_trajectory: additionally
    //! brakes when the current velocity exceeds the largest velocity from which a
    //! full stop still fits inside the position limits.
    void get_position_brake_trajectory_with_position_limits(double p0, double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax, double minPosition, double maxPosition);

    //! Position-limit-aware variant of get_second_order_position_brake_trajectory.
    void get_second_order_position_brake_trajectory_with_position_limits(double p0, double v0, double vMax, double vMin, double aMax, double aMin, double minPosition, double maxPosition);

    //! Calculate brake trajectory for third-order velocity interface
    void get_velocity_brake_trajectory(double a0, double aMax, double aMin, double jMax);

    //! Calculate brake trajectory for second-order velocity interface
    void get_second_order_velocity_brake_trajectory();

    //! Finalize third-order braking by integrating along kinematic state
    void finalize(double& ps, double& vs, double& as) {
        if (t[0] <= 0.0 && t[1] <= 0.0) {
            duration = 0.0;
            return;
        }

        duration = t[0];
        p[0] = ps;
        v[0] = vs;
        a[0] = as;
        std::tie(ps, vs, as) = integrate(t[0], ps, vs, as, j[0]);

        if (t[1] > 0.0) {
            duration += t[1];
            p[1] = ps;
            v[1] = vs;
            a[1] = as;
            std::tie(ps, vs, as) = integrate(t[1], ps, vs, as, j[1]);
        }
    }

    //! Finalize second-order braking by integrating along kinematic state
    void finalize_second_order(double& ps, double& vs, double& as) {
        if (t[0] <= 0.0) {
            duration = 0.0;
            return;
        }

        duration = t[0];
        p[0] = ps;
        v[0] = vs;
        std::tie(ps, vs, as) = integrate(t[0], ps, vs, a[0], 0.0);
    }
};

} // namespace ruckig
