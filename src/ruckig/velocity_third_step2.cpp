#include <ruckig/block.hpp>
#include <ruckig/velocity.hpp>
#include <ruckig/profile.hpp>
#include <ruckig/roots.hpp>


namespace ruckig {

VelocityThirdOrderStep2::VelocityThirdOrderStep2(double tf, double v0, double a0, double vf, double af, double vMax, double vMin, double aMax, double aMin, double jMax): v0(v0), a0(a0), tf(tf), af(af), _vMax(vMax), _vMin(vMin), _aMax(aMax), _aMin(aMin), _jMax(jMax) {
    vd = vf - v0;
    ad = af - a0;
}

bool VelocityThirdOrderStep2::time_acc0(Profile& profile, double aMax, double aMin, double jMax) {
    // UD Solution 1/2
    {
        const double h1 = std::sqrt((-ad*ad + 2*jMax*((a0 + af)*tf - 2*vd))/(jMax*jMax) + tf*tf);

        profile.t[0] = ad/(2*jMax) + (tf - h1)/2;
        profile.t[1] = h1;
        profile.t[2] = tf - (profile.t[0] + h1);
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = 0;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, aMax, aMin, _vMax, _vMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    // UU Solution
    {
        const double h1 = (-ad + jMax*tf);

        profile.t[0] = -ad*ad/(2*jMax*h1) + (vd - a0*tf)/h1;
        profile.t[1] = -ad/jMax + tf;
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = tf - (profile.t[0] + profile.t[1]);

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, aMax, aMin, _vMax, _vMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    // UU Solution - 2 step
    {
        profile.t[0] = 0;
        profile.t[1] = -ad/jMax + tf;
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = ad/jMax;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, aMax, aMin, _vMax, _vMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    return false;
}

bool VelocityThirdOrderStep2::time_none(Profile& profile, double aMax, double aMin, double jMax) {
    if (std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON && std::abs(vd) < DBL_EPSILON) {
        profile.t[0] = 0;
        profile.t[1] = tf;
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = 0;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, aMax, aMin, _vMax, _vMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    // UD Solution 1/2
    {
        const double h1 = 2*(af*tf - vd);

        profile.t[0] = h1/ad;
        profile.t[1] = tf - profile.t[0];
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = 0;

        const double jf = ad*ad/h1;

        if (std::abs(jf) < std::abs(jMax) + 1e-12 && profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, aMax, aMin, _vMax, _vMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    return false;
}

bool VelocityThirdOrderStep2::time_acc0_acc1(Profile& profile, double aMax, double aMin, double jMax) {
    // Both acceleration plateaus without touching a velocity bound. The jerk
    // phases are fixed; the remaining durations lie on the line
    //   aMax*t1 + aMin*t5 = R,  t1 + t5 + t3 = S,
    // so any of the three segment endpoints gives a valid candidate.
    const double t0 = (-a0 + aMax)/jMax;
    const double t2 = aMax/jMax;
    const double t4 = -aMin/jMax;
    const double t6 = t4 + af/jMax;
    const double C = t0 + t2 + t4 + t6;
    const double S = tf - C;

    const double K = a0*t0 + jMax*(t0*t0)/2
        + (aMax*aMax)/(2*jMax) - (aMin*aMin)/(2*jMax)
        + aMin*t6 + jMax*(t6*t6)/2;
    const double R = vd - K;

    // Endpoint 1: no cruise (extends the Step 1 optimum with slack)
    if (S >= 0.0) {
        const double t5 = (S*aMax - R)/(aMax - aMin);
        const double t1 = S - t5;

        profile.t[0] = t0;
        profile.t[1] = t1;
        profile.t[2] = t2;
        profile.t[3] = 0;
        profile.t[4] = t4;
        profile.t[5] = t5;
        profile.t[6] = t6;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jMax, aMax, aMin, _vMax, _vMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    // Endpoint 2: plateau only on the aMax side
    {
        const double t1 = R/aMax;
        const double t3 = S - t1;

        profile.t[0] = t0;
        profile.t[1] = t1;
        profile.t[2] = t2;
        profile.t[3] = t3;
        profile.t[4] = t4;
        profile.t[5] = 0;
        profile.t[6] = t6;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jMax, aMax, aMin, _vMax, _vMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    // Endpoint 3: plateau only on the aMin side
    {
        const double t5 = R/aMin;
        const double t3 = S - t5;

        profile.t[0] = t0;
        profile.t[1] = 0;
        profile.t[2] = t2;
        profile.t[3] = t3;
        profile.t[4] = t4;
        profile.t[5] = t5;
        profile.t[6] = t6;

        if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jMax, aMax, aMin, _vMax, _vMin)) {
            profile.pf = profile.p.back();
            return true;
        }
    }

    return false;
}

bool VelocityThirdOrderStep2::time_all_vel(Profile& profile, double aMax, double aMin, double jMax) {
    // Touch the binding velocity bound exactly at the end of the second jerk
    // phase; the touch pins t1, delta-v pins t5, and the remaining time goes
    // into the cruise.
    const double v_bound = (aMax > 0) ? _vMax : _vMin;

    const double t0 = (-a0 + aMax)/jMax;
    const double t2 = aMax/jMax;
    const double t4 = -aMin/jMax;
    const double t6 = t4 + af/jMax;
    const double C = t0 + t2 + t4 + t6;

    const double v_reach = v0 + a0*t0 + jMax*(t0*t0)/2 + (aMax*aMax)/(2*jMax);
    const double t1 = (v_bound - v_reach)/aMax;

    const double K = a0*t0 + jMax*(t0*t0)/2
        + (aMax*aMax)/(2*jMax) - (aMin*aMin)/(2*jMax)
        + aMin*t6 + jMax*(t6*t6)/2;
    const double t5 = (vd - K - aMax*t1)/aMin;
    const double t3 = tf - C - t1 - t5;

    profile.t[0] = t0;
    profile.t[1] = t1;
    profile.t[2] = t2;
    profile.t[3] = t3;
    profile.t[4] = t4;
    profile.t[5] = t5;
    profile.t[6] = t6;

    if (profile.check_for_velocity_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_VEL>(tf, jMax, aMax, aMin, _vMax, _vMin)) {
        profile.pf = profile.p.back();
        return true;
    }

    return false;
}

bool VelocityThirdOrderStep2::get_profile(Profile& profile) {
    // Test all cases to get ones that match
    // However we should guess which one is correct and try them first...
    if (vd > 0) {
        return check_all(profile, _aMax, _aMin, _jMax) || check_all(profile, _aMin, _aMax, -_jMax)
            || time_acc0_acc1(profile, _aMax, _aMin, _jMax) || time_acc0_acc1(profile, _aMin, _aMax, -_jMax)
            || time_all_vel(profile, _aMax, _aMin, _jMax) || time_all_vel(profile, _aMin, _aMax, -_jMax);
    }

    return check_all(profile, _aMin, _aMax, -_jMax) || check_all(profile, _aMax, _aMin, _jMax)
        || time_acc0_acc1(profile, _aMin, _aMax, -_jMax) || time_acc0_acc1(profile, _aMax, _aMin, _jMax)
        || time_all_vel(profile, _aMin, _aMax, -_jMax) || time_all_vel(profile, _aMax, _aMin, _jMax);

}

} // namespace ruckig
