#include <ruckig/brake.hpp>


namespace ruckig {

inline double v_at_t(double v0, double a0, double j, double t) {
    return v0 + t * (a0 + j * t / 2);
}

inline double v_at_a_zero(double v0, double a0, double j) {
    return v0 + (a0 * a0)/(2 * j);
}

double stop_distance_third_order(double v, double a, double aMin, double jMax) {
    const double a_stop = std::abs(aMin);
    // Peak deceleration (squared) of the triangular stop profile
    const double s = jMax * v + 0.5 * a * a;
    if (s <= 0.0) {
        // Velocity never becomes positive: no forward travel
        return 0.0;
    }

    if (a < 0.0 && s <= a * a) {
        // Already decelerating harder than the triangular peak: v hits 0 while
        // ramping a back to zero with jerk +jMax. Distance until v = 0.
        const double disc = a * a - 2.0 * jMax * v;
        const double t_stop = std::max((-a - std::sqrt(std::max(disc, 0.0))) / jMax, 0.0);
        return std::max(v * t_stop + 0.5 * a * t_stop * t_stop + jMax * t_stop * t_stop * t_stop / 6.0, 0.0);
    }

    const double a_pk_tri = std::sqrt(s);
    const bool triangular = a_pk_tri <= a_stop;
    const double a_pk = triangular ? a_pk_tri : a_stop;
    const double t_hold = triangular ? 0.0 : std::max((v + 0.5 * a * a / jMax) / a_stop - a_stop / jMax, 0.0);

    const double t_ramp_down = std::max((a + a_pk) / jMax, 0.0);
    const double t_ramp_up = a_pk / jMax;

    const auto [p1, v1, a1] = integrate(t_ramp_down, 0.0, v, a, -jMax);
    const auto [p2, v2, a2] = integrate(t_hold, p1, v1, a1, 0.0);
    const auto [p3, v3, a3] = integrate(t_ramp_up, p2, v2, a2, jMax);
    (void)v3;
    (void)a3;
    return std::max(p3, 0.0);
}

double velocity_cap_third_order(double d, double aMin, double jMax) {
    if (d <= 0.0) {
        return 0.0;
    }
    const double a_stop = std::abs(aMin);
    // Triangular stop: peak deceleration sqrt(v * jMax), so d = v^2/(2A) + v*A/(2J)
    // collapses to d^2 * j = v^3 => v = cbrt(d^2 * j)
    const double v_tri = std::cbrt(d * d * jMax);
    if (v_tri * jMax <= a_stop * a_stop || std::isinf(a_stop)) {
        // Peak deceleration sqrt(v * jMax) stays below a_stop
        return v_tri;
    }
    // Trapezoidal stop: d = v^2/(2A) + v*A/(2J)
    const double half_a2_j = 0.5 * a_stop * a_stop / jMax;
    return -half_a2_j + std::sqrt(half_a2_j * half_a2_j + 2.0 * a_stop * d);
}

void BrakeProfile::acceleration_brake(double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax) {
    j[0] = -jMax;

    const double t_to_a_max = (a0 - aMax) / jMax;
    const double t_to_a_zero = a0 / jMax;

    const double v_at_a_max = v_at_t(v0, a0, -jMax, t_to_a_max);
    const double v_at_a_zero = v_at_t(v0, a0, -jMax, t_to_a_zero);

    if ((v_at_a_zero > vMax && jMax > 0) || (v_at_a_zero < vMax && jMax < 0)) {
        velocity_brake(v0, a0, vMax, vMin, aMax, aMin, jMax);

    } else if ((v_at_a_max < vMin && jMax > 0) || (v_at_a_max > vMin && jMax < 0)) {
        const double t_to_v_min = -(v_at_a_max - vMin)/aMax;
        const double t_to_v_max = -aMax/(2*jMax) - (v_at_a_max - vMax)/aMax;

        t[0] = t_to_a_max + eps;
        t[1] = std::max(std::min(t_to_v_min, t_to_v_max - eps), 0.0);

    } else {
        t[0] = t_to_a_max + eps;
    }
}

void BrakeProfile::velocity_brake(double v0, double a0, double vMax, double vMin, double, double aMin, double jMax) {
    j[0] = -jMax;
    const double t_to_a_min = (a0 - aMin)/jMax;
    const double t_to_v_max = a0/jMax + std::sqrt(a0*a0 + 2 * jMax * (v0 - vMax)) / std::abs(jMax);
    const double t_to_v_min = a0/jMax + std::sqrt(a0*a0 / 2 + jMax * (v0 - vMin)) / std::abs(jMax);
    const double t_min_to_v_max = std::min(t_to_v_max, t_to_v_min);

    if (t_to_a_min < t_min_to_v_max) {
        const double v_at_a_min = v_at_t(v0, a0, -jMax, t_to_a_min);
        const double t_to_v_max_with_constant = -(v_at_a_min - vMax)/aMin;
        const double t_to_v_min_with_constant = aMin/(2*jMax) - (v_at_a_min - vMin)/aMin;

        t[0] = std::max(t_to_a_min - eps, 0.0);
        t[1] = std::max(std::min(t_to_v_max_with_constant, t_to_v_min_with_constant), 0.0);

    } else {
        t[0] = std::max(t_min_to_v_max - eps, 0.0);
    }
}

void BrakeProfile::get_position_brake_trajectory(double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax) {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;

    if (jMax == 0.0 || aMax == 0.0 || aMin == 0.0) {
        return; // Ignore braking for zero-limits
    }

    if (a0 > aMax) {
        acceleration_brake(v0, a0, vMax, vMin, aMax, aMin, jMax);

    } else if (a0 < aMin) {
        acceleration_brake(v0, a0, vMin, vMax, aMin, aMax, -jMax);

    } else if ((v0 > vMax && v_at_a_zero(v0, a0, -jMax) > vMin) || (a0 > 0 && v_at_a_zero(v0, a0, jMax) > vMax)) {
        velocity_brake(v0, a0, vMax, vMin, aMax, aMin, jMax);

    } else if ((v0 < vMin && v_at_a_zero(v0, a0, jMax) < vMax) || (a0 < 0 && v_at_a_zero(v0, a0, -jMax) < vMin)) {
        velocity_brake(v0, a0, vMin, vMax, aMin, aMax, -jMax);
    }
}

void BrakeProfile::get_second_order_position_brake_trajectory(double v0, double vMax, double vMin, double aMax, double aMin) {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;
    a[0] = 0.0;
    a[1] = 0.0;

    if (aMax == 0.0 || aMin == 0.0) {
        return; // Ignore braking for zero-limits
    }

    if (v0 > vMax) {
        a[0] = aMin;
        t[0] = (vMax - v0)/aMin + eps;

    } else if (v0 < vMin) {
        a[0] = aMax;
        t[0] = (vMin - v0)/aMax + eps;
    }
}

void BrakeProfile::get_position_brake_trajectory_with_position_limits(double p0, double v0, double a0, double vMax, double vMin, double aMax, double aMin, double jMax, double minPosition, double maxPosition) {
    // Only brake on account of the position limits when the state genuinely
    // cannot come to rest inside them. The velocity cap below is the a = 0
    // section of the viability surface evaluated at p0, so it also fires on
    // feasible states that are already decelerating (a0 < 0); a spurious
    // brake prefix there inflates t_min -- and with it every synchronized
    // duration -- and disqualifies phase synchronization outright.
    if (stop_distance_third_order(v0, a0, aMin, jMax) <= maxPosition - p0
        && stop_distance_third_order(-v0, -a0, aMax, jMax) <= p0 - minPosition) {
        get_position_brake_trajectory(v0, a0, vMax, vMin, aMax, aMin, jMax);
        return;
    }

    // The state cannot stay in the workspace under any plan: cap the effective
    // velocity box so the unavoidable excursion stays as shallow as possible.
    const double v_cap_up = velocity_cap_third_order(maxPosition - p0, aMin, jMax);
    const double v_cap_down = velocity_cap_third_order(p0 - minPosition, aMax, jMax);
    get_position_brake_trajectory(v0, a0, std::min(vMax, v_cap_up), std::max(vMin, -v_cap_down), aMax, aMin, jMax);
}

void BrakeProfile::get_second_order_position_brake_trajectory_with_position_limits(double p0, double v0, double vMax, double vMin, double aMax, double aMin, double minPosition, double maxPosition) {
    if (stop_distance_second_order(v0, aMin) <= maxPosition - p0
        && stop_distance_second_order(-v0, aMax) <= p0 - minPosition) {
        get_second_order_position_brake_trajectory(v0, vMax, vMin, aMax, aMin);
        return;
    }

    const double v_cap_up = velocity_cap_second_order(maxPosition - p0, aMin);
    const double v_cap_down = velocity_cap_second_order(p0 - minPosition, aMax);
    get_second_order_position_brake_trajectory(v0, std::min(vMax, v_cap_up), std::max(vMin, -v_cap_down), aMax, aMin);
}

void BrakeProfile::get_velocity_brake_trajectory(double a0, double aMax, double aMin, double jMax) {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;

    if (jMax == 0.0) {
        return; // Ignore braking for zero-limits
    }

    if (a0 > aMax) {
        j[0] = -jMax;
        t[0] = (a0 - aMax)/jMax + eps;

    } else if (a0 < aMin) {
        j[0] = jMax;
        t[0] = -(a0 - aMin)/jMax + eps;
    }
}

void BrakeProfile::get_second_order_velocity_brake_trajectory() {
    t[0] = 0.0;
    t[1] = 0.0;
    j[0] = 0.0;
    j[1] = 0.0;
}

} // namespace ruckig
