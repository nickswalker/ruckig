#include <ruckig/block.hpp>
#include <ruckig/position.hpp>
#include <ruckig/profile.hpp>
#include <ruckig/roots.hpp>


namespace ruckig {

PositionThirdOrderStep2::PositionThirdOrderStep2(double tf, double p0, double v0, double a0, double pf, double vf, double af, double vMax, double vMin, double aMax, double aMin, double jMax): v0(v0), a0(a0), tf(tf), vf(vf), af(af), _vMax(vMax), _vMin(vMin), _aMax(aMax), _aMin(aMin), _jMax(jMax) {
    pd = pf - p0;
    tf_tf = tf * tf;
    tf_p3 = tf_tf * tf;
    tf_p4 = tf_tf * tf_tf;

    vd = vf - v0;
    vd_vd = vd * vd;
    v0_v0 = v0 * v0;
    vf_vf = vf * vf;

    ad = af - a0;
    ad_ad = ad * ad;
    a0_a0 = a0 * a0;
    af_af = af * af;

    a0_p3 = a0 * a0_a0;
    a0_p4 = a0_a0 * a0_a0;
    a0_p5 = a0_p3 * a0_a0;
    a0_p6 = a0_p4 * a0_a0;
    af_p3 = af * af_af;
    af_p4 = af_af * af_af;
    af_p5 = af_p3 * af_af;
    af_p6 = af_p4 * af_af;

    // max values needs to be invariant to plus minus sign change
    jMax_jMax = jMax * jMax;

    g1 = -pd + tf*v0;
    g2 = -2*pd + tf*(v0 + vf);
}

bool PositionThirdOrderStep2::time_acc0_acc1_vel(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    const double ij = 1.0/jMax;
    const double t0 = (aMax - a0)*ij;
    const double t2 = aMax*ij;
    const double t4 = -aMin*ij;
    const double t6 = (af - aMin)*ij;

    // Profile UDDU, Solution 1
    //
    // Four of the seven phase times are fixed by the acceleration limits: the
    // profile jerks up to aMax, holds it, jerks to zero, holds zero
    // acceleration, jerks to aMin, holds it, and jerks to af. Only the three
    // plateau lengths t1, t3 and t5 are free, and two of the three constraints
    // are linear in them -- the total time, and the total velocity change, whose
    // only dependence is aMax*t1 + aMin*t5. So parameterising by u = aMax*t1
    // makes t5 and t3 linear in u and leaves one quadratic for the position.
    //
    // Solving that quadratic is what the single square root below is. Ruckig
    // used to clear the root out of the position equation instead, which raises
    // the coefficients to the fourth power of the accelerations and needs the
    // pre-computed a0^3, a0^4, af^3 and af^4; the form here needs none of them.
    // Taking u rather than the plateau velocity as the unknown also keeps t1
    // proportional to the root, so a short plateau does not arrive as the
    // difference of two nearly equal velocities.
    if (t0 + t2 + t4 + t6 < tf) {
        const double half_ij = 0.5*ij;
        const double sixth_j = jMax/6;

        const double v1 = v0 + (aMax*aMax - a0_a0)*half_ij;  // velocity entering the aMax plateau
        const double zu = aMax*aMax*half_ij;                 // velocity gained shedding aMax
        const double w = aMin*aMin*half_ij;                  // velocity lost reaching aMin
        const double vp1 = v1 + zu;                          // plateau velocity if t1 were zero
        const double vp2 = vf - (af_af*half_ij - 2*w);       // plateau velocity if t5 were zero

        // Distance covered by the two jerk-limited ramps with their plateaus empty,
        // and the rate at which the aMin plateau adds to it.
        const double pu = t0*(v0 + t0*(0.5*a0 + t0*sixth_j)) + t2*(v1 + t2*(0.5*aMax - t2*sixth_j));
        const double rd = t6*(t6*(0.5*aMin + t6*sixth_j) - w) - t4*t4*t4*sixth_j;
        const double sd = aMin*t6 - w;

        const double ia = 1.0/aMax;
        const double ib = 1.0/aMin;
        const double vpd = vp2 - vp1;
        const double td = (tf - t0 - t2);  // = T + t4 + t6, the time not spent jerking up

        const double A = 0.5*(ib - ia);
        const double B = td + ia*zu - ib*(sd + vpd);
        const double C = pu + rd + vp1*td + ib*vpd*(sd + 0.5*vpd) - pd;

        const double disc = B*B - 4*A*C;
        if (disc >= 0.0) {
            // The stable pair of roots, neither of which subtracts nearly equal
            // terms. Of the two, the branch this profile wants is the one with
            // the longer zero-acceleration phase, hence the smaller u, and the
            // sign of B says which of the pair that is.
            const double q = -0.5*(B + std::copysign(std::sqrt(disc), B));
            const double u = (q == 0.0) ? 0.0 : ((B < 0.0) ? q/A : C/q);

            profile.t[0] = t0;
            profile.t[1] = u*ia;
            profile.t[2] = t2;
            profile.t[4] = t4;
            profile.t[5] = (vpd - u)*ib;
            profile.t[6] = t6;
            profile.t[3] = tf - (t0 + t2 + t4 + t6 + profile.t[1] + profile.t[5]);

            if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1_VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }
    }

    // Profile UDUD
    if ((-a0 + 4*aMax - af)/jMax < tf) {
        profile.t[0] = (-a0 + aMax)/jMax;
        profile.t[1] = (3*(a0_p4 + af_p4) - 4*(a0_p3 + af_p3)*aMax - 4*af_p3*aMax + 24*(a0 + af)*aMax*aMax*aMax - 6*(af_af + a0_a0)*(aMax*aMax - 2*jMax*vd) + 6*a0_a0*(af_af - 2*af*aMax - 2*aMax*jMax*tf) - 12*aMax*aMax*(2*aMax*aMax - 2*aMax*jMax*tf + jMax*vd) - 24*af*aMax*jMax*vd + 12*jMax_jMax*(2*aMax*g1 + vd_vd))/(12*aMax*jMax*(a0_a0 + af_af - 2*(a0 + af)*aMax + 2*(aMax*aMax - aMax*jMax*tf + jMax*vd)));
        profile.t[2] = aMax/jMax;
        profile.t[3] = (-a0_a0 - af_af + 2*aMax*(a0 + af - 2*aMax) - 2*jMax*vd)/(2*aMax*jMax) + tf;
        profile.t[4] = profile.t[2];
        profile.t[5] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + profile.t[3] + 2*profile.t[4] - af/jMax);
        profile.t[6] = profile.t[4] - af/jMax;

        if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::ACC0_ACC1_VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_acc1_vel(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    // Profile UDDU
    {
        const double ph1 = a0_a0 + af_af - aMin*(a0 + 2*af - aMin) - 2*jMax*(vd - aMin*tf);
        const double ph2 = 2*aMin*(jMax*g1 + af*vd) - aMin*aMin*vd + jMax*vd_vd;
        const double ph3 = af_af + aMin*(aMin - 2*af) - 2*jMax*(vd - aMin*tf);

        std::array<double, 4> polynom;
        polynom[0] = (2*(2*a0 - aMin))/jMax;
        polynom[1] = (4*a0_a0 + ph1 - 3*a0*aMin)/jMax_jMax;
        polynom[2] = (2*a0*ph1)/(jMax_jMax*jMax);
        polynom[3] = (3*(a0_p4 + af_p4) - 4*(a0_p3 + 2*af_p3)*aMin + 6*af_af*(aMin*aMin - 2*jMax*vd) + 12*jMax*ph2 + 6*a0_a0*ph3)/(12*jMax_jMax*jMax_jMax);

        const double t_min = -a0/jMax;
        const double t_max = std::min((tf + 2*aMin/jMax - (a0 + af)/jMax)/2, (aMax - a0)/jMax);

        auto roots = roots::solve_quart_monic(polynom);
        for (double t: roots) {
            if (t < t_min || t > t_max) {
                continue;
            }

            // Single Newton step (regarding pd)
            if (std::abs(a0 + jMax*t) > 16*DBL_EPSILON) {
                const double h0 = jMax*t*t;
                const double orig = -pd + (3*(a0_p4 + af_p4) - 8*af_p3*aMin - 4*a0_p3*aMin + 6*af_af*(aMin*aMin + 2*jMax*(h0 - vd)) + 6*a0_a0*(af_af - 2*af*aMin + aMin*aMin + 2*aMin*jMax*(-2*t + tf) + 2*jMax*(5*h0 - vd)) + 24*a0*jMax*t*(a0_a0 + af_af - 2*af*aMin + aMin*aMin + 2*jMax*(aMin*(-t + tf) + h0 - vd)) - 24*af*aMin*jMax*(h0 - vd) + 12*jMax*(aMin*aMin*(h0 - vd) + jMax*(h0 - vd)*(h0 - vd)))/(24*aMin*jMax_jMax) + h0*(tf - t) + tf*v0;
                const double deriv = (a0 + jMax*t)*((a0_a0 + af_af)/(aMin*jMax) + (aMin - a0 - 2*af)/jMax + (4*a0*t + 2*h0 - 2*vd)/aMin + 2*tf - 3*t);

                t -= orig / deriv;
            }

            const double h1 = -((a0_a0 + af_af)/2 + jMax*(-vd + 2*a0*t + jMax*t*t))/aMin;

            profile.t[0] = t;
            profile.t[1] = 0;
            profile.t[2] = a0/jMax + t;
            profile.t[3] = tf - (h1 - aMin + a0 + af)/jMax - 2*t;
            profile.t[4] = -aMin/jMax;
            profile.t[5] = (h1 + aMin)/jMax;
            profile.t[6] = profile.t[4] + af/jMax;

            if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC1_VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }
    }

    // Profile UDUD
    {
        const double ph1 = a0_a0 - af_af + (2*af - a0)*aMax - aMax*aMax - 2*jMax*(vd - aMax*tf);
        const double ph2 = aMax*aMax + 2*jMax*vd;
        const double ph3 = af_af + ph2 - 2*aMax*(af + jMax*tf);
        const double ph4 = 2*aMax*jMax*g1 + aMax*aMax*vd + jMax*vd_vd;

        std::array<double, 4> polynom;
        polynom[0] = (4*a0 - 2*aMax)/jMax;
        polynom[1] = (4*a0_a0 - 3*a0*aMax + ph1)/jMax_jMax;
        polynom[2] = (2*a0*ph1)/(jMax_jMax*jMax);
        polynom[3] = (3*(a0_p4 + af_p4) - 4*(a0_p3 + 2*af_p3)*aMax - 24*af*aMax*jMax*vd + 12*jMax*ph4 - 6*a0_a0*ph3 + 6*af_af*ph2)/(12*jMax_jMax*jMax_jMax);

        const double t_min = -a0/jMax;
        const double t_max = std::min((tf + ad/jMax - 2*aMax/jMax)/2, (aMax - a0)/jMax);

        auto roots = roots::solve_quart_monic(polynom);
        for (double t: roots) {
            if (t > t_max || t < t_min) {
                continue;
            }

            // One Newton step on the position, as the UDDU branch above takes.
            //
            // The quartic solved here is that residual up to a constant factor
            // -- nothing was squared to build it, since `h1` is rational in `t`
            // -- but its constant coefficient is a difference of fourth powers
            // of the accelerations over jMax^4, so the root it delivers carries
            // a relative error the residual itself does not. Evaluating the
            // residual from the profile and stepping once recovers it, and this
            // branch is the one that answers almost every problem Step 2
            // otherwise declines.
            //
            // The derivative factors. With A = a0 + jMax*t the peak
            // acceleration of the first ramp, every dependence on the aMax
            // plateau cancels and R'(t) = A*((A + aMax)/jMax + 2*t3). A is zero
            // only at the left end of the search interval, where the profile
            // degenerates.
            const double A = a0 + jMax*t;
            if (std::abs(A) > 16*DBL_EPSILON) {
                const double h1 = ((a0_a0 - af_af)/2 + jMax_jMax*t*t - jMax*(vd - 2*a0*t))/aMax;
                const double t2 = A/jMax;
                const double t3 = tf + (h1 + ad - aMax)/jMax - 2*t;
                const double t4 = aMax/jMax;
                const double t5 = -(h1 + aMax)/jMax;
                const double t6 = t4 - af/jMax;

                const double v1 = v0 + t*(a0 + jMax*t/2);
                const double vp = v1 + A*A/(2*jMax);
                const double v5 = vp + aMax*aMax/(2*jMax);
                const double v6 = v5 + aMax*t5;

                const double orig = t*(v0 + t*(a0/2 + t*jMax/6))
                                  + t2*(v1 + t2*(A/2 - t2*jMax/6))
                                  + vp*t3
                                  + t4*(vp + t4*t4*jMax/6)
                                  + t5*(v5 + t5*aMax/2)
                                  + t6*(v6 + t6*(aMax/2 - t6*jMax/6))
                                  - pd;
                const double deriv = A*((A + aMax)/jMax + 2*t3);

                if (deriv != 0.0) {
                    t -= orig / deriv;
                }
            }

            const double h1 = ((a0_a0 - af_af)/2 + jMax_jMax*t*t - jMax*(vd - 2*a0*t))/aMax;

            profile.t[0] = t;
            profile.t[1] = 0;
            profile.t[2] = t + a0/jMax;
            profile.t[3] = tf + (h1 + ad - aMax)/jMax - 2*t;
            profile.t[4] = aMax/jMax;
            profile.t[5] = -(h1 + aMax)/jMax;
            profile.t[6] = profile.t[4] - af/jMax;

            if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::ACC1_VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_acc0_vel(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    if (tf < std::max((-a0 + aMax)/jMax, 0.0) + std::max(aMax/jMax, 0.0)) {
        return false;
    }

    const double ph1 = 12*jMax*(-aMax*aMax*vd - jMax*vd_vd + 2*aMax*jMax*(-pd + tf*vf));

    // Profile UDDU
    {
        std::array<double, 4> polynom;
        polynom[0] = (2*aMax)/jMax;
        polynom[1] = (a0_a0 - af_af + 2*ad*aMax + aMax*aMax + 2*jMax*(vd - aMax*tf))/jMax_jMax;
        polynom[2] = 0;
        polynom[3] = -(-3*(a0_p4 + af_p4) + 4*(af_p3 + 2*a0_p3)*aMax - 12*a0*aMax*(af_af - 2*jMax*vd) + 6*a0_a0*(af_af - aMax*aMax - 2*jMax*vd) + 6*af_af*(aMax*aMax - 2*aMax*jMax*tf + 2*jMax*vd) + ph1)/(12*jMax_jMax*jMax_jMax);

        const double t_min = -af/jMax;
        const double t_max = std::min(tf - (2*aMax - a0)/jMax, -aMin/jMax);

        auto roots = roots::solve_quart_monic(polynom);
        for (double t: roots) {
            if (t < t_min || t > t_max) {
                continue;
            }

            // Single Newton step (regarding pd)
            if (t > DBL_EPSILON) {
                double h1 = jMax*t*t + vd;
                double orig = (-3*(a0_p4 + af_p4) + 4*(af_p3 + 2*a0_p3)*aMax - 24*af*aMax*jMax_jMax*t*t - 12*a0*aMax*(af_af - 2*jMax*h1) + 6*a0_a0*(af_af - aMax*aMax - 2*jMax*h1) + 6*af_af*(aMax*aMax - 2*aMax*jMax*tf + 2*jMax*h1) - 12*jMax*(aMax*aMax*h1 + jMax*h1*h1 + 2*aMax*jMax*(pd + jMax*t*t*(t - tf) - tf*vf)))/(24*aMax*jMax_jMax);
                double deriv = -t*(a0_a0 - af_af + 2*aMax*(ad - jMax*tf) + aMax*aMax + 3*aMax*jMax*t + 2*jMax*h1)/aMax;

                t -= orig / deriv;
            }

            const double h1 = ((a0_a0 - af_af)/2 + jMax*(jMax*t*t + vd))/aMax;

            profile.t[0] = (-a0 + aMax)/jMax;
            profile.t[1] = (h1 - aMax)/jMax;
            profile.t[2] = aMax/jMax;
            profile.t[3] = tf - (h1 + ad + aMax)/jMax - 2*t;
            profile.t[4] = t;
            profile.t[5] = 0;
            profile.t[6] = af/jMax + t;

            if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }
    }

    // Profile UDUD
    {
        std::array<double, 4> polynom;
        polynom[0] = (-2*aMax)/jMax;
        polynom[1] = -(a0_a0 + af_af - 2*(a0 + af)*aMax + aMax*aMax + 2*jMax*(vd - aMax*tf))/jMax_jMax;
        polynom[2] = 0;
        polynom[3] = (3*(a0_p4 + af_p4) - 4*(af_p3 + 2*a0_p3)*aMax + 6*a0_a0*(af_af + aMax*aMax + 2*jMax*vd) - 12*a0*aMax*(af_af + 2*jMax*vd) + 6*af_af*(aMax*aMax - 2*aMax*jMax*tf + 2*jMax*vd) - ph1)/(12*jMax_jMax*jMax_jMax);

        const double t_min = af/jMax;
        const double t_max = std::min(tf - aMax/jMax, aMax/jMax);

        auto roots = roots::solve_quart_monic(polynom);
        for (double t: roots) {
            if (t < t_min || t > t_max) {
                continue;
            }

            // Single Newton step (regarding pd)
            {
                double h1 = jMax*t*t - vd;
                double orig = -(3*(a0_p4 + af_p4) - 4*(2*a0_p3 + af_p3)*aMax + 24*af*aMax*jMax_jMax*t*t - 12*a0*aMax*(af_af - 2*jMax*h1) + 6*a0_a0*(af_af + aMax*aMax - 2*jMax*h1) + 6*af_af*(aMax*aMax - 2*jMax*(tf*aMax + h1)) + 12*jMax*(-aMax*aMax*h1 + jMax*h1*h1 - 2*aMax*jMax*(-pd + jMax*t*t*(t - tf) + tf*vf)))/(24*aMax*jMax_jMax);
                double deriv = t*(a0_a0 + af_af - 2*jMax*h1 - 2*(a0 + af + jMax*tf)*aMax + aMax*aMax + 3*aMax*jMax*t)/aMax;

                t -= orig / deriv;
            }

            const double h1 = ((a0_a0 + af_af)/2 + jMax*(vd - jMax*t*t))/aMax;

            profile.t[0] = (-a0 + aMax)/jMax;
            profile.t[1] = (h1 - aMax)/jMax;
            profile.t[2] = aMax/jMax;
            profile.t[3] = tf - (h1 - a0 - af + aMax)/jMax - 2*t;
            profile.t[4] = t;
            profile.t[5] = 0;
            profile.t[6] = -(af/jMax) + t;

            if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::ACC0_VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }
    }

    return false;
}


namespace {

//! One point on one of Step 2's velocity-profile equations.
//!
//! `Profile::check` needs the closing ramp's length; the search needs the
//! residual against the target displacement, the residual's slope, and the one
//! factor of that slope which can change sign over the interval searched.
struct ProfilePoint {
    double ramp;
    double residual;
    double slope;
    double turning_factor;
};

//! Place the one root a residual can have on an interval it is monotone over.
//!
//! Newton against the residual, safeguarded by bisection exactly as
//! `roots::shrink_interval` is, and seeded from a quadratic model at the end
//! where the residual is smaller. That end is a turning point whenever the piece
//! has one, so the residual is flat there and its root close by; started from the
//! middle instead, Newton spends four or five steps converging linearly before
//! it gets going. Both roots of the model are tried, because at a turning point
//! the slope is zero up to round-off and which root the stable form of the
//! quadratic formula returns is then decided by that noise.
//!
//! Returns false when the endpoint values do not bracket a root; `root` is only
//! written when it returns true.
template<class Evaluate, class Curvature>
inline bool solve_monotone_piece(double a, const ProfilePoint& at_a, double b, const ProfilePoint& at_b,
                                 const Evaluate& evaluate, const Curvature& curvature_at, double& root) {
    if (at_a.residual == 0.0) {
        root = a;
        return true;
    }
    if (at_b.residual == 0.0) {
        root = b;
        return true;
    }
    if (!(at_a.residual * at_b.residual < 0.0)) {
        return false;
    }

    double low = a;
    double high = b;
    if (at_a.residual > 0.0) {
        std::swap(low, high);
    }

    double t = (a + b)/2;
    {
        const bool nearer_at_a = std::abs(at_a.residual) < std::abs(at_b.residual);
        const double end = nearer_at_a ? a : b;
        const ProfilePoint& at_end = nearer_at_a ? at_a : at_b;

        const double curvature = curvature_at(end, at_end);
        const double discriminant = at_end.slope*at_end.slope - 2*curvature*at_end.residual;
        if (discriminant >= 0.0) {
            const double denominator = at_end.slope + std::copysign(std::sqrt(discriminant), at_end.slope);
            if (denominator != 0.0) {
                const double near_root = end - 2*at_end.residual/denominator;
                if ((near_root - a)*(near_root - b) < 0.0) {
                    t = near_root;
                } else if (curvature != 0.0) {
                    const double far_root = end - denominator/curvature;
                    if ((far_root - a)*(far_root - b) < 0.0) {
                        t = far_root;
                    }
                }
            }
        }
    }

    double step_before = std::abs(b - a);
    double step = step_before;
    ProfilePoint here = evaluate(t);
    for (size_t iteration = 0; iteration < 64; ++iteration) {
        if ((((t - high)*here.slope - here.residual) * ((t - low)*here.slope - here.residual) > 0.0)
            || (std::abs(2*here.residual) > std::abs(step_before*here.slope))) {
            step_before = step;
            step = (high - low)/2;
            // The bisection safeguard has no smallness of its own to stop on;
            // it only ever runs when the bracket has collapsed onto the root.
            if (std::abs(step) < roots::tolerance) {
                break;
            }
            t = low + step;
            if (low == t) {
                break;
            }
        } else {
            step_before = step;
            step = here.residual/here.slope;
            // Converged: the coming Newton step is below the tolerance, so
            // the current point is already as good as the next one would be,
            // and `here` still belongs to it.
            if (std::abs(step) < roots::tolerance) {
                break;
            }
            t -= step;
        }

        here = evaluate(t);
        if (std::isnan(here.residual)) {
            return false;
        }
        if (here.residual < 0.0) {
            low = t;
        } else {
            high = t;
        }
    }

    root = t;
    return true;
}

} // namespace

bool PositionThirdOrderStep2::time_vel(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    const double tz_min = std::max(0.0, -a0/jMax);
    const double tz_max = std::min((tf - a0/jMax)/2, (aMax - a0)/jMax);

    // Profile UDDU
    if (std::abs(v0) < DBL_EPSILON && std::abs(a0) < DBL_EPSILON && std::abs(vf) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
        std::array<double, 4> polynom;
        polynom[0] = 1;
        polynom[1] = -tf/2;
        polynom[2] = 0;
        polynom[3] = pd/(2*jMax);

        auto roots = roots::solve_cubic(polynom[0], polynom[1], polynom[2], polynom[3]);
        for (double t: roots) {
            if (t > tf/4) {
                continue;
            }

            // Single Newton step (regarding pd)
            if (t > DBL_EPSILON) {
                const double orig = -pd + jMax*t*t*(tf - 2*t);
                const double deriv = 2*jMax*t*(tf - 3*t);
                t -= orig / deriv;
            }

            profile.t[0] = t;
            profile.t[1] = 0;
            profile.t[2] = t;
            profile.t[3] = tf - 4*t;
            profile.t[4] = t;
            profile.t[5] = 0;
            profile.t[6] = t;

            if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::VEL>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }

    } else {
        // The equation this branch solves is that the distance the profile
        // covers equals `pd`, as a function of the length `t` of its first jerk
        // phase. Ruckig's other branches clear the square root out of that
        // equation, which turns it into a fifth-order polynomial, and then
        // isolate the polynomial's roots. This one solves it as it stands.
        //
        // That is possible because the residual's derivative factors:
        //
        //     R'(t) = -(a0 + jMax*t) * G(t),   G(t) = 3*(h1 + t) - 2*tf + (a0 + 2*af)/jMax
        //
        // and each factor is easy to place. `a0 + jMax*t` vanishes at
        // `-a0/jMax`, which is at or below `tz_min`, so on the search interval
        // it keeps the sign of jMax. And `h1` is the square root of a quadratic
        // whose vertex is also at `-a0/jMax`, so `h1` only increases over the
        // interval and `G` is strictly increasing: it has at most one zero, and
        // clearing its square root gives that zero from a *linear* equation.
        //
        // So the residual has at most one turning point, the interval splits
        // into at most two pieces on which it is monotone, and a sign change
        // across a piece both proves a root is there and confines it. Nothing
        // can be missed that the polynomial search would have found: the roots
        // it has that this does not are the ones belonging to the other branch
        // of the square root, which build a profile `Profile::check` rejects.
        //
        // What this replaces, per call: five polynomial coefficients over ten
        // divisions, two derivative arrays, a quartic solved in closed form
        // through `acos` or `cbrt`, and the isolation scan with its bracketed
        // Newton. What it costs: four square roots, three divisions and about
        // five Newton steps.

        const double h_sum = (a0_a0 + af_af)/(2*jMax_jMax);
        const double a0_over_jMax = a0/jMax;
        const double turning_offset = (a0 + 2*af)/jMax - 2*tf;

        // The residual collected by powers of t and of the closing ramp. Written
        // out as it stands it is forty-odd operations, and the Newton iteration
        // evaluates it half a dozen times per call; collected once it is two
        // Horner chains. The coefficients below are the exact ones -- every
        // factor of 12*jMax^2 divides out.
        const double residual_0 = -pd - (a0_p3 + 2*af_p3 + 3*a0_a0*af)/(6*jMax_jMax) + a0_a0*tf/(2*jMax) + af*vd/jMax + tf*v0;
        const double residual_1 = 2*a0*tf - a0*(2*af + a0)/jMax;
        const double residual_2 = jMax*tf - 2*a0 - af;
        const double ramp_0 = vd - (a0_a0 + af_af)/(2*jMax);
        const double ramp_1 = -2*a0;

        //! The length of the closing ramp. Clamped at zero because `t_lo` below
        //! is where the argument crosses zero and computing that point rounds,
        //! so the argument comes out negative there about half the time. Zero is
        //! its value in the limit, and it is positive everywhere else on the
        //! interval, so the clamp only ever supplies that limit.
        const auto ramp_length = [&](double t) {
            return std::sqrt(std::max(0.0, h_sum + (2*a0*t + jMax*t*t - vd)/jMax));
        };

        const auto evaluate = [&](double t) {
            const double ramp = ramp_length(t);
            const double residual = residual_0 + t*(residual_1 + t*(residual_2 - jMax*t))
                                  + ramp*(ramp_0 + t*(ramp_1 - jMax*t));
            const double turning_factor = 3*(ramp + t) + turning_offset;
            return ProfilePoint {ramp, residual, -(a0 + jMax*t)*turning_factor, turning_factor};
        };

        //! R'' = -jMax*G - (a0 + jMax*t)*G', with G' = 3*(h1' + 1) and
        //! h1' = (a0 + jMax*t)/(jMax*h1).
        const auto curvature_at = [&](double t, const ProfilePoint& at_t) {
            const double acceleration = a0 + jMax*t;
            return -jMax*at_t.turning_factor - acceleration*3*(acceleration/(jMax*at_t.ramp) + 1);
        };

        const auto build_and_check = [&](double t, double ramp) {
            profile.t[0] = t;
            profile.t[1] = 0;
            profile.t[2] = t + a0_over_jMax;
            profile.t[3] = tf - 2*(t + ramp) - (a0 + af)/jMax;
            profile.t[4] = ramp;
            profile.t[5] = 0;
            profile.t[6] = ramp + af/jMax;

            return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::VEL>(tf, jMax, vMax, vMin, aMax, aMin);
        };

        const auto try_piece = [&](double a, const ProfilePoint& at_a, double b, const ProfilePoint& at_b) {
            double root;
            if (!solve_monotone_piece(a, at_a, b, at_b, evaluate, curvature_at, root)) {
                return false;
            }
            if (root > tf || std::isnan(root)) {
                return false;
            }
            return build_and_check(root, ramp_length(root));
        };

        // `h1` is real from here on: the quadratic under it increases over the
        // interval, so it has at most one crossing to step over.
        double t_lo = tz_min;
        {
            const double under = (a0_a0 - af_af)/(2*jMax_jMax) + vd/jMax;
            if (under > 0.0) {
                t_lo = std::max(t_lo, std::sqrt(under) - a0_over_jMax);
            }
        }

        if (t_lo < tz_max) {
            const ProfilePoint at_lo = evaluate(t_lo);
            const ProfilePoint at_hi = evaluate(tz_max);

            // Where the residual turns, if it turns inside the interval. The
            // turning factor is zero there, and squaring that away leaves a
            // linear equation -- except when its coefficient vanishes, which is
            // the degenerate `tf == ad/jMax`. Bisection covers that: the factor
            // is monotone, so nothing can go wrong, and it is the difference
            // between splitting the interval correctly and searching a piece the
            // residual is not monotone on.
            double t_turn = tz_max;
            ProfilePoint at_turn = at_hi;
            if (at_lo.turning_factor < 0.0 && at_hi.turning_factor > 0.0) {
                const double k = -turning_offset;
                const double denominator = 18*a0_over_jMax + 6*k;
                double candidate = (denominator != 0.0) ? (k*k - 9*(h_sum - vd/jMax))/denominator : tz_max;

                if (!(candidate > t_lo && candidate < tz_max)) {
                    double low = t_lo, high = tz_max;
                    for (size_t iteration = 0; iteration < 64; ++iteration) {
                        const double middle = (low + high)/2;
                        if (middle == low || middle == high) {
                            break;
                        }
                        if (evaluate(middle).turning_factor < 0.0) {
                            low = middle;
                        } else {
                            high = middle;
                        }
                    }
                    candidate = low;
                }

                if (candidate > t_lo && candidate < tz_max) {
                    t_turn = candidate;
                    at_turn = evaluate(candidate);
                }
            }

            if (try_piece(t_lo, at_lo, t_turn, at_turn)) {
                return true;
            }
            if (t_turn < tz_max && try_piece(t_turn, at_turn, tz_max, at_hi)) {
                return true;
            }
        }
    }

    // Profile UDUD
    {
        // Solved directly as well, on the same grounds as the UDDU branch, but
        // one step further. The derivative factors the same way,
        //
        //     R'(t) = (a0 + jMax*t) * G(t) / jMax,
        //     G(t)  = 2*(af + jMax*tf) - 3*jMax*(h1 + t) - a0
        //
        // and again the first factor cannot change sign over the interval. What
        // differs is that `h1` is here the square root of a *concave* quadratic,
        // so `h1` decreases and `G` is not monotone. It has one interior
        // extremum -- where `h1' = -1`, which clears to a quadratic -- and so at
        // most two zeros, which clear to a quadratic too. Three monotone pieces
        // at most, instead of the sixth-order polynomial, its two derivative
        // arrays, a quartic, and one bracketed Newton per extremum on top of one
        // per root.

        const double h_diff = (af_af - a0_a0)/(2*jMax_jMax);
        const double a0_over_jMax = a0/jMax;
        const double c2 = h_diff + vd/jMax;

        // Collected by powers, as in the UDDU branch above.
        const double residual_0 = -pd + (af_p3 - a0_p3)/(6*jMax_jMax) + a0_a0*tf/(2*jMax) + tf*v0;
        const double residual_1 = 2*a0*tf - a0_a0/jMax;
        const double residual_2 = jMax*tf - 2*a0;

        const auto ramp_length = [&](double t) {
            return std::sqrt(std::max(0.0, h_diff - ((2*a0 + jMax*t)*t - vd)/jMax));
        };

        const auto evaluate = [&](double t) {
            const double ramp = ramp_length(t);
            const double residual = residual_0 + t*(residual_1 + t*(residual_2 - jMax*t))
                                  + ramp*ramp*(jMax*ramp - af);
            const double turning_factor = 2*(af + jMax*tf) - 3*jMax*(ramp + t) - a0;
            return ProfilePoint {ramp, residual, (a0 + jMax*t)*turning_factor/jMax, turning_factor};
        };

        //! R'' = G - 3*(a0 + jMax*t)*(1 - (a0 + jMax*t)/(jMax*h1)), from
        //! G' = -3*jMax*(h1' + 1) with h1' = -(a0 + jMax*t)/(jMax*h1).
        const auto curvature_at = [&](double t, const ProfilePoint& at_t) {
            const double acceleration = a0 + jMax*t;
            return at_t.turning_factor - 3*acceleration*(1 - acceleration/(jMax*at_t.ramp));
        };

        const auto build_and_check = [&](double t, double ramp) {
            profile.t[0] = t;
            profile.t[1] = 0;
            profile.t[2] = t + a0_over_jMax;
            profile.t[3] = tf - 2*(t + ramp) + ad/jMax;
            profile.t[4] = ramp;
            profile.t[5] = 0;
            profile.t[6] = ramp - af/jMax;

            return profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::VEL>(tf, jMax, vMax, vMin, aMax, aMin);
        };

        const auto try_piece = [&](double a, const ProfilePoint& at_a, double b, const ProfilePoint& at_b) {
            double root;
            if (!solve_monotone_piece(a, at_a, b, at_b, evaluate, curvature_at, root)) {
                return false;
            }
            if (std::isnan(root)) {
                return false;
            }
            return build_and_check(root, ramp_length(root));
        };

        // Where `h1` is real: the quadratic under it is concave with its vertex
        // at or below `tz_min`, so it only falls over the interval and the
        // domain is an interval too.
        const double under = a0_over_jMax*a0_over_jMax + c2;
        if (under >= 0.0) {
            const double t_hi = std::min(tz_max, std::sqrt(under) - a0_over_jMax);

            if (tz_min < t_hi) {
                // The zeros of the turning factor, of which the interval can
                // hold two. Clearing its square root admits the ones that would
                // need a negative `h1`, so those are dropped.
                double bounds[4];
                ProfilePoint values[4];
                int count = 0;

                bounds[count] = tz_min;
                values[count] = evaluate(tz_min);
                ++count;

                {
                    const double m = (2*(af + jMax*tf) - a0)/(3*jMax);
                    const double linear = m - a0_over_jMax;
                    const double discriminant = linear*linear - 2*(m*m - c2);
                    if (discriminant >= 0.0) {
                        const double offset = std::sqrt(discriminant);
                        const double candidates[2] = {(linear - offset)/2, (linear + offset)/2};
                        for (const double candidate: candidates) {
                            if (candidate > bounds[count-1] && candidate < t_hi && m >= candidate) {
                                bounds[count] = candidate;
                                values[count] = evaluate(candidate);
                                ++count;
                            }
                        }
                    }
                }

                bounds[count] = t_hi;
                values[count] = evaluate(t_hi);
                ++count;

                for (int piece = 0; piece + 1 < count; ++piece) {
                    if (try_piece(bounds[piece], values[piece], bounds[piece+1], values[piece+1])) {
                        return true;
                    }
                }
            }
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_acc0_acc1(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    if (std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
        const double h1 = 2*aMin*g1 + vd_vd + aMax*(2*pd + aMin*tf_tf - 2*tf*vf);
        const double h2 = ((aMax - aMin)*(-aMin*vd + aMax*(aMin*tf - vd)));

        const double jf = h2/h1;
        profile.t[0] = aMax/jf;
        profile.t[1] = (-2*aMax*h1 + aMin*aMin*g2)/h2;
        profile.t[2] = profile.t[0];
        profile.t[3] = 0;
        profile.t[4] = -aMin/jf;
        profile.t[5] = tf - (2*profile.t[0] + profile.t[1] + 2*profile.t[4]);
        profile.t[6] = profile.t[4];

        return profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jf, vMax, vMin, aMax, aMin, jMax);
    }

    // Profile UDDU, Solution 1
    // {
    //     profile.t[0] = (-a0 + aMax)/jMax;
    //     profile.t[1] = -((af_af - a0_a0)/2 + aMax*aMax + aMin*aMin - ad*aMin - 2*aMax*aMin + jMax*(aMin*tf - vd))/((aMax - aMin)*jMax);
    //     profile.t[2] = aMax/jMax;
    //     profile.t[3] = 0;
    //     profile.t[4] = -aMin/jMax;
    //     profile.t[5] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + profile.t[3] + 2*profile.t[4] + af/jMax);
    //     profile.t[6] = profile.t[4] + af/jMax;

    //     if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jMax, vMax, vMin, aMax, aMin)) {
    //         std::cout << "f2" << std::endl;
    //         return true;
    //     }
    // }

    // UDDU
    {
        const double h1 = std::sqrt(144*pow2((aMax - aMin)*(-aMin*vd + aMax*(aMin*tf - vd)) - af_af*(aMax*tf - vd) + 2*af*aMin*(aMax*tf - vd) + a0_a0*(aMin*tf + v0 - vf) - 2*a0*aMax*(aMin*tf - vd)) + 48*ad*(3*a0_p3 - 3*af_p3 + 12*aMax*aMin*(-aMax + aMin) + 4*af_af*(aMax + 2*aMin) + a0*(-3*af_af + 8*af*(aMin - aMax) + 6*(aMax*aMax + 2*aMax*aMin - aMin*aMin)) + 6*af*(aMax*aMax - 2*aMax*aMin - aMin*aMin) + a0_a0*(3*af - 4*(2*aMax + aMin)))*(2*aMin*g1 + vd*vd + aMax*(2*pd + aMin*tf*tf - 2*tf*vf)));

        const double jf = -(3*af_af*aMax*tf - 3*a0_a0*aMin*tf - 6*ad*aMax*aMin*tf + 3*aMax*aMin*(aMin - aMax)*tf + 3*(a0_a0 - af_af)*vd + 6*vd*(af*aMin - a0*aMax) + 3*(aMax*aMax - aMin*aMin)*vd + h1/4)/(6*(2*aMin*g1 + vd*vd + aMax*(2*pd + aMin*tf_tf - 2*tf*vf)));
        profile.t[0] = (aMax - a0)/jf;
        profile.t[1] = (a0_a0 - af_af + 2*ad*aMin - 2*(aMax*aMax - 2*aMax*aMin + aMin*aMin + aMin*jf*tf - jf*vd))/(2*(aMax - aMin)*jf);
        profile.t[2] = aMax/jf;
        profile.t[3] = 0;
        profile.t[4] = -aMin/jf;
        profile.t[5] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + 2*profile.t[4] + af/jf);
        profile.t[6] = profile.t[4] + af/jf;

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
            return true;
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_acc1(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    // a3 != 0
    // Case UDDU
    {
        const double h0 = std::sqrt(jMax_jMax*(a0_p4 + af_p4 - 4*af_p3*jMax*tf + 6*af_af*jMax_jMax*tf_tf - 4*a0_p3*(af - jMax*tf) + 6*a0_a0*(af - jMax*tf)*(af - jMax*tf) + 24*af*jMax_jMax*g1 - 4*a0*(af_p3 - 3*af_af*jMax*tf + 6*jMax_jMax*(-pd + tf*vf)) - 12*jMax_jMax*(-vd_vd + jMax*tf*g2))/3)/jMax;
        const double h1 = std::sqrt((a0_a0 + af_af - 2*a0*af - 2*ad*jMax*tf + 2*h0)/jMax_jMax + tf_tf);

        profile.t[0] = -(a0_a0 + af_af + 2*a0*(jMax*tf - af) - 2*jMax*vd + h0)/(2*jMax*(-ad + jMax*tf));
        profile.t[1] = 0;
        profile.t[2] = (tf - h1)/2 - ad/(2*jMax);
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = h1;
        profile.t[6] = tf - (profile.t[0] + profile.t[2] + profile.t[5]);

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC1>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    // Case UDUD
    {
        const double h0 = std::sqrt(jMax_jMax*(a0_p4 + af_p4 + 4*(af_p3 - a0_p3)*jMax*tf + 6*af_af*jMax_jMax*tf_tf + 6*a0_a0*(af + jMax*tf)*(af + jMax*tf) + 24*af*jMax_jMax*g1 - 4*a0*(a0_a0*af + af_p3 + 3*af_af*jMax*tf + 6*jMax_jMax*(-pd + tf*vf)) + 12*jMax_jMax*(vd_vd + jMax*tf*g2))/3)/jMax;
        const double h1 = std::sqrt((a0_a0 + af_af - 2*a0*af + 2*ad*jMax*tf + 2*h0)/jMax_jMax + tf_tf);

        profile.t[0] = 0;
        profile.t[1] = 0;
        profile.t[2] = -(a0_a0 + af_af - 2*a0*af + 2*jMax*(vd - a0*tf) + h0)/(2*jMax*(ad + jMax*tf));
        profile.t[3] = 0;
        profile.t[4] = ad/(2*jMax) + (tf - h1)/2;
        profile.t[5] = h1;
        profile.t[6] = tf - (profile.t[5] + profile.t[4] + profile.t[2]);

        if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::ACC1>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    // Case UDDU, Solution 2
    {
        const double h0a = a0_p3 - af_p3 - 3*a0_a0*aMin + 3*aMin*aMin*(a0 + jMax*tf) + 3*af*aMin*(-aMin - 2*jMax*tf) - 3*af_af*(-aMin - jMax*tf) - 3*jMax_jMax*(-2*pd - aMin*tf_tf + 2*tf*vf);
        const double h0b = a0_a0 + af_af - 2*(a0 + af)*aMin + 2*(aMin*aMin - jMax*(-aMin*tf + vd));
        const double h0c = a0_p4 + 3*af_p4 - 4*(a0_p3 + 2*af_p3)*aMin + 6*a0_a0*aMin*aMin + 6*af_af*(aMin*aMin - 2*jMax*vd) + 12*jMax*(2*aMin*jMax*g1 - aMin*aMin*vd + jMax*vd_vd) + 24*af*aMin*jMax*vd - 4*a0*(af_p3 - 3*af*aMin*(-aMin - 2*jMax*tf) + 3*af_af*(-aMin - jMax*tf) + 3*jMax*(-aMin*aMin*tf + jMax*(-2*pd - aMin*tf_tf + 2*tf*vf)));
        const double h1 = std::abs(jMax)/jMax * std::sqrt(4*h0a*h0a - 6*h0b*h0c);
        const double h2 = 6*jMax*h0b;

        profile.t[0] = 0;
        profile.t[1] = 0;
        profile.t[2] = (2*h0a + h1)/h2;
        profile.t[3] = -(a0_a0 + af_af - 2*(a0 + af)*aMin + 2*(aMin*aMin + aMin*jMax*tf - jMax*vd))/(2*jMax*(a0 - aMin - jMax*profile.t[2]));
        profile.t[4] = (a0 - aMin)/jMax - profile.t[2];
        profile.t[5] = tf - (profile.t[2] + profile.t[3] + profile.t[4] + (af - aMin)/jMax);
        profile.t[6] = (af - aMin)/jMax;

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC1>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    // Case UDUD, Solution 1
    {
        const double h0a = -a0_p3 + af_p3 + 3*(a0_a0 - af_af)*aMax - 3*ad*aMax*aMax - 6*af*aMax*jMax*tf + 3*af_af*jMax*tf + 3*jMax*(aMax*aMax*tf + jMax*(-2*pd - aMax*tf_tf + 2*tf*vf));
        const double h0b = a0_a0 - af_af + 2*ad*aMax + 2*jMax*(aMax*tf - vd);
        const double h0c = a0_p4 + 3*af_p4 - 4*(a0_p3 + 2*af_p3)*aMax + 6*a0_a0*aMax*aMax - 24*af*aMax*jMax*vd + 12*jMax*(2*aMax*jMax*g1 + jMax*vd_vd + aMax*aMax*vd) + 6*af_af*(aMax*aMax + 2*jMax*vd) - 4*a0*(af_p3 + 3*af*aMax*(aMax - 2*jMax*tf) - 3*af_af*(aMax - jMax*tf) + 3*jMax*(aMax*aMax*tf + jMax*(-2*pd - aMax*tf_tf + 2*tf*vf)));
        const double h1 = std::abs(jMax)/jMax * std::sqrt(4*h0a*h0a - 6*h0b*h0c);
        const double h2 = 6*jMax*h0b;

        profile.t[0] = 0;
        profile.t[1] = 0;
        profile.t[2] = -(2*h0a + h1)/h2;
        profile.t[3] = 2*h1/h2;
        profile.t[4] = (aMax - a0)/jMax + profile.t[2];
        profile.t[5] = tf - (profile.t[2] + profile.t[3] + profile.t[4] + (-af + aMax)/jMax);
        profile.t[6] = (-af + aMax)/jMax;

        if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::ACC1>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }
    return false;
}

bool PositionThirdOrderStep2::time_acc0(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    // UDUD
    {
        const double h1 = std::sqrt(ad_ad/(2*jMax_jMax) - ad*(aMax - a0)/(jMax_jMax) + (aMax*tf - vd)/jMax);

        profile.t[0] = (aMax - a0)/jMax;
        profile.t[1] = tf - ad/jMax - 2*h1;
        profile.t[2] = h1;
        profile.t[3] = 0;
        profile.t[4] = (af - aMax)/jMax + h1;
        profile.t[5] = 0;
        profile.t[6] = 0;

        if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    // UDUD
    {
        const double h0a = -a0_a0 + af_af - 2*ad*aMax + 2*jMax*(aMax*tf - vd);
        const double h0b = a0_p3 + 2*af_p3 - 6*af_af*aMax - 3*a0_a0*(af - jMax*tf) - 3*a0*aMax*(aMax - 2*af + 2*jMax*tf) - 3*jMax*(jMax*(-2*pd + aMax*tf_tf + 2*tf*v0) + aMax*(aMax*tf - 2*vd)) + 3*af*(aMax*aMax + 2*aMax*jMax*tf - 2*jMax*vd);
        const double h0 = std::abs(jMax) * std::sqrt(4*h0b*h0b - 18*h0a*h0a*h0a);
        const double h1 = 3*jMax*h0a;

        profile.t[0] = (-a0 + aMax)/jMax;
        profile.t[1] = (-a0_p3 + af_p3 + af_af*(-6*aMax + 3*jMax*tf) + a0_a0*(-3*af + 6*aMax + 3*jMax*tf) + 6*af*(aMax*aMax - jMax*vd) + 3*a0*(af_af - 2*(aMax*aMax + jMax*vd)) - 6*jMax*(aMax*(aMax*tf - 2*vd) + jMax*g2))/h1;
        profile.t[2] = -(ad + h0/h1)/(2*jMax) + tf/2 - profile.t[1]/2;
        profile.t[3] = h0/(jMax*h1);
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + profile.t[3]);

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    // a3 != 0

    // UDDU Solution 1
    {
        const double h0a = a0_p3 + 2*af_p3 - 6*(af_af + aMax*aMax)*aMax - 6*(a0 + af)*aMax*jMax*tf + 9*aMax*aMax*(af + jMax*tf) + 3*a0*aMax*(-2*af + 3*aMax) + 3*a0_a0*(af - 2*aMax + jMax*tf) - 6*jMax_jMax*g1 + 6*(af - aMax)*jMax*vd - 3*aMax*jMax_jMax*tf_tf;
        const double h0b = a0_a0 + af_af + 2*(aMax*aMax - (a0 + af)*aMax + jMax*(vd - aMax*tf));
        const double h1 = std::abs(jMax)/jMax * std::sqrt(4*h0a*h0a - 18*h0b*h0b*h0b);
        const double h2 = 6*jMax*h0b;

        profile.t[0] = (-a0 + aMax)/jMax;
        profile.t[1] = ad/jMax - 2 * profile.t[0] - (2*h0a - h1)/h2 + tf;
        profile.t[2] = -(2*h0a + h1)/h2;
        profile.t[3] = (2*h0a - h1)/h2;
        profile.t[4] = tf - (profile.t[0] + profile.t[1] + profile.t[2] + profile.t[3]);
        profile.t[5] = 0;
        profile.t[6] = 0;

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::ACC0>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_none(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    if (std::abs(v0) < DBL_EPSILON && std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
        const double h1 = std::sqrt(tf_tf*vf_vf + pow2(4*pd - tf*vf));
        const double jf = 4*(4*pd - 2*tf*vf + h1)/tf_p3;

        profile.t[0] = tf/4;
        profile.t[1] = 0;
        profile.t[2] = 2*profile.t[0];
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = profile.t[0];

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
            return true;
        }
    }

    if (std::abs(a0) < DBL_EPSILON && std::abs(af) < DBL_EPSILON) {
        // Solution 1
        // {
        //     const double h1 = std::sqrt(16*pd*(pd - tf*(v0 + vf)) + tf_tf*(5*v0_v0 + 6*v0*vf + 5*vf_vf));
        //     const double jf = 4*(4*pd - 2*tf*(v0 + vf) - h1)/tf_p3;

        //     profile.t[0] = (tf*(v0 + 3*vf) - 4*pd)/(4*vd);
        //     profile.t[1] = 0;
        //     profile.t[2] = tf/2;
        //     profile.t[3] = 0;
        //     profile.t[4] = 0;
        //     profile.t[5] = 0;
        //     profile.t[6] = profile.t[4];

        //     if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
        //         std::cout << "i2" << std::endl;
        //         return true;
        //     }
        // }

        // Is that really needed?
        // Profiles with a3 != 0, Solution UDDU
        {
            // First acc, then constant
            {
                std::array<double, 4> polynom;
                polynom[0] = -2*tf;
                polynom[1] = 2*vd/jMax + tf_tf;
                polynom[2] = 4*(pd - tf*vf)/jMax;
                polynom[3] = (vd_vd + jMax*tf*g2)/(jMax_jMax);

                auto roots = roots::solve_quart_monic(polynom);
                for (double t: roots) {
                    if (t > tf/2 || t > (aMax - a0)/jMax) {
                        continue;
                    }

                    // Single Newton step (regarding pd)
                    {
                        const double h1 = (jMax*t*(t - tf) + vd)/(jMax*(2*t - tf));
                        const double h2 = (2*jMax*t*(t - tf) + jMax*tf_tf - 2*vd)/(jMax*(2*t - tf)*(2*t - tf));
                        const double orig = (-2*pd + 2*tf*v0 + h1*h1*jMax*(tf - 2*t) + jMax*tf*(2*h1*t - t*t - (h1 - t)*tf))/2;
                        const double deriv = (jMax*tf*(2*t - tf)*(h2 - 1))/2 + h1*jMax*(tf - (2*t - tf)*h2 - h1);

                        t -= orig / deriv;
                    }

                    profile.t[0] = t;
                    profile.t[1] = 0;
                    profile.t[2] = (jMax*t*(t - tf) + vd)/(jMax*(2*t - tf));
                    profile.t[3] = tf - 2*t;
                    profile.t[4] = t - profile.t[2];
                    profile.t[5] = 0;
                    profile.t[6] = 0;

                    if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                        return true;
                    }
                }
            }
        }
    }

    // UDUD T 0246
    {
        const double h0 = std::sqrt(2*jMax_jMax*(2*pow2(a0_p3 - af_p3 - 3*af_af*jMax*tf + 9*af*jMax_jMax*tf_tf - 3*a0_a0*(af + jMax*tf) + 3*a0*pow2(af + jMax*tf) + 3*jMax_jMax*(8*pd + jMax*tf_tf*tf - 8*tf*vf)) - 3*(a0_a0 + af_af - 2*af*jMax*tf - 2*a0*(af + jMax*tf) - jMax*(jMax*tf_tf + 4*v0 - 4*vf))*(a0_p4 + af_p4 + 4*af_p3*jMax*tf + 6*af_af*jMax_jMax*tf_tf - 3*jMax_jMax*jMax_jMax*tf_tf*tf_tf - 4*a0_p3*(af + jMax*tf) + 6*a0_a0*pow2(af + jMax*tf) - 12*af*jMax_jMax*(8*pd + jMax*tf_tf*tf - 8*tf*v0) + 48*jMax_jMax*vd_vd + 48*jMax_jMax*jMax*tf*g2 - 4*a0*(af_p3 + 3*af_af*jMax*tf - 9*af*jMax_jMax*tf_tf - 3*jMax_jMax*(8*pd + jMax*tf_tf*tf - 8*tf*vf)))))/jMax;
        const double h1 = 12*jMax*(-a0_a0 - af_af + 2*af*jMax*tf + 2*a0*(af + jMax*tf) + jMax*(jMax*tf_tf + 4*v0 - 4*vf));
        const double h2 = -4*a0_p3 + 4*af_p3 + 12*a0_a0*af - 12*a0*af_af + 48*jMax_jMax*pd + 12*(a0_a0 - af_af)*jMax*tf - 24*jMax_jMax*tf*(v0 + vf) + 24*ad*jMax*vd;
        const double h3 = 2*a0_p3 - 2*af_p3 - 6*a0_a0*af + 6*a0*af_af;

        profile.t[0] = (h3 - 48*jMax_jMax*(tf*vf - pd) - 6*(a0_a0 + af_af)*jMax*tf + 12*a0*af*jMax*tf + 6*(a0 + 3*af + jMax*tf)*tf_tf*jMax_jMax - h0)/h1;
        profile.t[1] = 0;
        profile.t[2] = (h2 + h0)/h1;
        profile.t[3] = 0;
        profile.t[4] = (-h2 + h0)/h1;
        profile.t[5] = 0;
        profile.t[6] = (-h3 + 48*jMax_jMax*(tf*v0 - pd) - 6*(a0_a0 + af_af)*jMax*tf + 12*a0*af*jMax*tf + 6*(af + 3*a0 + jMax*tf)*tf_tf*jMax_jMax - h0)/h1;

        if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    // Profiles with a3 != 0, Solution UDDU
    {
        // T 0234
        {
            const double ph1 = af + jMax*tf;

            std::array<double, 4> polynom;
            polynom[0] = -2*(ad + jMax*tf)/jMax;
            polynom[1] = 2*(a0_a0 + af_af + jMax*(af*tf + vd) - 2*a0*ph1)/jMax_jMax + tf_tf;
            polynom[2] = 2*(a0_p3 - af_p3 - 3*af_af*jMax*tf + 3*a0*ph1*(ph1 - a0) - 6*jMax_jMax*(-pd + tf*vf))/(3*jMax_jMax*jMax);
            polynom[3] = (a0_p4 + af_p4 + 4*af_p3*jMax*tf - 4*a0_p3*ph1 + 6*a0_a0*ph1*ph1 + 24*jMax_jMax*af*g1 - 4*a0*(af_p3 + 3*af_af*jMax*tf + 6*jMax_jMax*(-pd + tf*vf)) + 6*jMax_jMax*af_af*tf_tf + 12*jMax_jMax*(vd_vd + jMax*tf*g2))/(12*jMax_jMax*jMax_jMax);

            const double t_min = ad/jMax;
            const double t_max = std::min((aMax - a0)/jMax, (ad/jMax + tf) / 2);

            auto roots = roots::solve_quart_monic(polynom);
            for (double t: roots) {
                if (t < t_min || t > t_max) {
                    continue;
                }

                // Single Newton step (regarding pd)
                {
                    const double h0 = jMax*(2*t - tf) - ad;
                    const double h1 = (ad_ad - 2*af*jMax*t + 2*a0*jMax*(t - tf) + 2*jMax*(jMax*t*(t - tf) + vd))/(2*jMax*h0);
                    const double h2 = (-ad_ad + 2*jMax_jMax*(tf_tf + t*(t - tf)) + (a0 + af)*jMax*tf - ad*h0 - 2*jMax*vd)/(h0*h0);
                    const double orig = (-a0_p3 + af_p3 + 3*ad_ad*jMax*(h1 - t) + 3*ad*jMax_jMax*(h1 - t)*(h1 - t) - 3*a0*af*ad + 3*jMax_jMax*(a0*tf_tf - 2*pd + 2*tf*v0 + h1*h1*jMax*(tf - 2*t) + jMax*tf*(2*h1*t - t*t - (h1 - t)*tf)))/(6*jMax_jMax);
                    const double deriv = (h0*(-ad + jMax*tf)*(h2 - 1))/(2*jMax) + h1*(-ad + jMax*(tf - h1) - h0*h2);

                    t -= orig / deriv;
                }

                profile.t[0] = t;
                profile.t[1] = 0;
                profile.t[2] = (ad_ad + 2*jMax*(-a0*tf - ad*t + jMax*t*(t - tf) + vd))/(2*jMax*(-ad + jMax*(2*t - tf)));
                profile.t[3] = ad/jMax + tf - 2*t;
                profile.t[4] = tf - (t + profile.t[2] + profile.t[3]);
                profile.t[5] = 0;
                profile.t[6] = 0;

                if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                    return true;
                }
            }
        }

        // T 3456
        {
            const double h1 = 3*jMax*(ad_ad + 2*jMax*(a0*tf - vd));
            const double h2 = ad_ad + 2*jMax*(a0*tf - vd);
            const double h0 = std::sqrt(4*pow2(2*(a0_p3 - af_p3) - 6*a0_a0*(af - jMax*tf) + 6*jMax_jMax*g1 + 3*a0*(2*af_af - 2*jMax*af*tf + jMax_jMax*tf_tf) + 6*ad*jMax*vd) - 18*h2*h2*h2)/h1 * std::abs(jMax)/jMax;

            profile.t[0] = 0;
            profile.t[1] = 0;
            profile.t[2] = 0;
            profile.t[3] = (af_p3 - a0_p3 + 3*(af_af - a0_a0)*jMax*tf - 3*ad*(a0*af + 2*jMax*vd) - 6*jMax_jMax*g2)/h1;
            profile.t[4] = (tf - profile.t[3] - h0)/2 - ad/(2*jMax);
            profile.t[5] = h0;
            profile.t[6] = (tf - profile.t[3] + ad/jMax - h0)/2;

            if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                return true;
            }
        }

        // T 2346
        {
            const double ph1 = ad_ad + 2*(af + a0)*jMax*tf - jMax*(jMax*tf_tf + 4*vd);
            const double ph2 = jMax*tf_tf*g1 - vd*(-2*pd - tf*v0 + 3*tf*vf);
            const double ph3 = 5*af_af - 8*af*jMax*tf + 2*jMax*(2*jMax*tf_tf - vd);
            const double ph4 = jMax_jMax*tf_p4 - 2*vd_vd + 8*jMax*tf*(-pd + tf*vf);
            const double ph5 = (5*af_p4 - 8*af_p3*jMax*tf - 12*af_af*jMax*(jMax*tf_tf + vd) + 24*af*jMax_jMax*(-2*pd + jMax*tf_p3 + 2*tf*vf) - 6*jMax_jMax*ph4);
            const double ph6 = -vd_vd + jMax*tf*(-2*pd + 3*tf*v0 - tf*vf) - af*g2;

            std::array<double, 4> polynom;
            polynom[0] = -(4*(a0_p3 - af_p3) - 12*a0_a0*(af - jMax*tf) + 6*a0*(2*af_af - 2*af*jMax*tf + jMax*(jMax*tf_tf - 2*vd)) + 6*af*jMax*(3*jMax*tf_tf + 2*vd) - 6*jMax_jMax*(-4*pd + jMax*tf_p3 - 2*tf*v0 + 6*tf*vf))/(3*jMax*ph1);
            polynom[1] = -(-a0_p4 - af_p4 + 4*a0_p3*(af - jMax*tf) + a0_a0*(-6*af_af + 8*af*jMax*tf - 4*jMax*(jMax*tf_tf - vd)) + 2*af_af*jMax*(jMax*tf_tf + 2*vd) - 4*af*jMax_jMax*(-3*pd + jMax*tf_p3 + 2*tf*v0 + tf*vf) + jMax_jMax*(jMax_jMax*tf_p4 - 8*vd_vd + 4*jMax*tf*(-3*pd + tf*v0 + 2*tf*vf)) + 2*a0*(2*af_p3 - 2*af_af*jMax*tf + af*jMax*(-3*jMax*tf_tf - 4*vd) + jMax_jMax*(-6*pd + jMax*tf_p3 - 4*tf*v0 + 10*tf*vf)))/(jMax_jMax*ph1);
            polynom[2] = -(a0_p5 - af_p5 + af_p4*jMax*tf - 5*a0_p4*(af - jMax*tf) + 2*a0_p3*ph3 + 4*af_p3*jMax*(jMax*tf_tf + vd) + 12*jMax_jMax*af*ph6 - 2*a0_a0*(5*af_p3 - 9*af_af*jMax*tf - 6*af*jMax*vd + 6*jMax_jMax*(-2*pd - tf*v0 + 3*tf*vf)) - 12*jMax_jMax*jMax*ph2 + a0*ph5)/(3*jMax_jMax*jMax*ph1);
            polynom[3] = -(-a0_p6 - af_p6 + 6*a0_p5*(af - jMax*tf) - 48*af_p3*jMax_jMax*g1 + 72*jMax_jMax*jMax*(jMax*g1*g1 + vd_vd*vd + 2*af*g1*vd) - 3*a0_p4*ph3 - 36*af_af*jMax_jMax*vd_vd + 6*af_p4*jMax*vd + 4*a0_p3*(5*af_p3 - 9*af_af*jMax*tf - 6*af*jMax*vd + 6*jMax_jMax*(-2*pd - tf*v0 + 3*tf*vf)) - 3*a0_a0*ph5 + 6*a0*(af_p5 - af_p4*jMax*tf - 4*af_p3*jMax*(jMax*tf_tf + vd) + 12*jMax_jMax*(-af*ph6 + jMax*ph2)))/(18*jMax_jMax*jMax_jMax*ph1);

            const double t_max = (a0 - aMin)/jMax;

            auto roots = roots::solve_quart_monic(polynom);
            for (double t: roots) {
                if (t > t_max) {
                    continue;
                }

                // Single Newton step (regarding pd)
                {
                    const double h1 = ad_ad/2 + jMax*(af*t + (jMax*t - a0)*(t - tf) - vd);
                    const double h2 = -ad + jMax*(tf - 2*t);
                    const double h3 = std::sqrt(h1);
                    const double orig = (af_p3 - a0_p3 + 3*af*jMax*t*(af + jMax*t) + 3*a0_a0*(af + jMax*t) - 3*a0*(af_af + 2*af*jMax*t + jMax_jMax*(t*t - tf_tf)) + 3*jMax_jMax*(-2*pd + jMax*t*(t - tf)*tf + 2*tf*v0))/(6*jMax_jMax) - h3*h3*h3/(jMax*std::abs(jMax)) + ((-ad - jMax*t)*h1)/(jMax_jMax);
                    const double deriv = (6*jMax*h2*h3/std::abs(jMax) + 2*(-ad - jMax*tf)*h2 - 2*(3*ad_ad + af*jMax*(8*t - 2*tf) + 4*a0*jMax*(-2*t + tf) + 2*jMax*(jMax*t*(3*t - 2*tf) - vd)))/(4*jMax);

                    t -= orig / deriv;
                }

                const double h1 = std::sqrt(2*ad_ad + 4*jMax*(ad*t + a0*tf + jMax*t*(t - tf) - vd))/std::abs(jMax);

                // Solution 2 with aPlat
                profile.t[0] = 0;
                profile.t[1] = 0;
                profile.t[2] = t;
                profile.t[3] = tf - 2*t - ad/jMax - h1;
                profile.t[4] = h1/2;
                profile.t[5] = 0;
                profile.t[6] = tf - (t + profile.t[3] + profile.t[4]);

                if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                    return true;
                }
            }
        }
    }

    // Profiles with a3 != 0, Solution UDUD
    {
        // T 0124
        {
            const double ph0 = -2*pd - tf*v0 + 3*tf*vf;
            const double ph1 = -ad + jMax*tf;
            const double ph2 = jMax*tf_tf*g1 - vd*ph0;
            const double ph3 = 5*af_af + 2*jMax*(2*jMax*tf_tf - vd - 4*af*tf);
            const double ph4 = jMax_jMax*tf_p4 - 2*vd_vd + 8*jMax*tf*(-pd + tf*vf);
            const double ph5 = (5*af_p4 - 8*af_p3*jMax*tf - 12*af_af*jMax*(jMax*tf_tf + vd) + 24*af*jMax_jMax*(-2*pd + jMax*tf_p3 + 2*tf*vf) - 6*jMax_jMax*ph4);
            const double ph6 = -vd_vd + jMax*tf*(-2*pd + 3*tf*v0 - tf*vf);
            const double ph7 = 3*jMax_jMax*ph1*ph1;

            std::array<double, 4> polynom;
            polynom[0] = (4*af*tf - 2*jMax*tf_tf - 4*vd)/ph1;
            polynom[1] = (-2*(a0_p4 + af_p4) + 8*af_p3*jMax*tf + 6*af_af*jMax_jMax*tf_tf + 8*a0_p3*(af - jMax*tf) - 12*a0_a0*(af - jMax*tf)*(af - jMax*tf) - 12*af*jMax_jMax*(-pd + jMax*tf_p3 - 2*tf*v0 + 3*tf*vf) + 2*a0*(4*af_p3 - 12*af_af*jMax*tf + 9*af*jMax_jMax*tf_tf - 3*jMax_jMax*(2*pd + jMax*tf_p3 - 2*tf*vf)) + 3*jMax_jMax*(jMax_jMax*tf_p4 + 4*vd_vd - 4*jMax*tf*(pd + tf*v0 - 2*tf*vf)))/ph7;
            polynom[2] = (-a0_p5 + af_p5 - af_p4*jMax*tf + 5*a0_p4*(af - jMax*tf) - 2*a0_p3*ph3 - 4*af_p3*jMax*(jMax*tf_tf + vd) + 12*af_af*jMax_jMax*g2 - 12*af*jMax_jMax*ph6 + 2*a0_a0*(5*af_p3 - 9*af_af*jMax*tf - 6*af*jMax*vd + 6*jMax_jMax*ph0) + 12*jMax_jMax*jMax*ph2 + a0*(-5*af_p4 + 8*af_p3*jMax*tf + 12*af_af*jMax*(jMax*tf_tf + vd) - 24*af*jMax_jMax*(-2*pd + jMax*tf_p3 + 2*tf*vf) + 6*jMax_jMax*ph4))/(jMax*ph7);
            polynom[3] = -(a0_p6 + af_p6 - 6*a0_p5*(af - jMax*tf) + 48*af_p3*jMax_jMax*g1 - 72*jMax_jMax*jMax*(jMax*g1*g1 + vd_vd*vd + 2*af*g1*vd) + 3*a0_p4*ph3 - 6*af_p4*jMax*vd + 36*af_af*jMax_jMax*vd_vd - 4*a0_p3*(5*af_p3 - 9*af_af*jMax*tf - 6*af*jMax*vd + 6*jMax_jMax*ph0) + 3*a0_a0*ph5 - 6*a0*(af_p5 - af_p4*jMax*tf - 4*af_p3*jMax*(jMax*tf_tf + vd) + 12*jMax_jMax*(af_af*g2 - af*ph6 + jMax*ph2)))/(6*jMax_jMax*ph7);

            auto roots = roots::solve_quart_monic(polynom);
            for (double t: roots) {
                if (t > tf || t > (aMax - a0)/jMax) {
                    continue;
                }

                const double h1 = std::sqrt(ad_ad/(2*jMax_jMax) + (a0*(t + tf) - af*t + jMax*t*tf - vd)/jMax);

                profile.t[0] = t;
                profile.t[1] = tf - ad/jMax - 2*h1;
                profile.t[2] = h1;
                profile.t[3] = 0;
                profile.t[4] = ad/jMax + h1 - t;
                profile.t[5] = 0;
                profile.t[6] = 0;

                if (profile.check_with_timing<ControlSigns::UDUD, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
                    return true;
                }
            }
        }
    }

    // 3 step profile (ak. UZD), sometimes missed because of numerical errors T 012
    {
        const double h1 = std::sqrt(-ad_ad + jMax*(2*(a0 + af)*tf - 4*vd + jMax*tf_tf)) / std::abs(jMax);

        profile.t[0] = (tf - h1 + ad/jMax)/2;
        profile.t[1] = h1;
        profile.t[2] = (tf - h1 - ad/jMax)/2;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = 0;

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    // 3 step profile (ak. UZU), sometimes missed because of numerical errors
    {
        std::array<double, 4> polynom;
        polynom[0] = ad_ad;
        polynom[1] = ad_ad*tf;
        polynom[2] = (a0_a0 + af_af + 10*a0*af)*tf_tf + 24*(tf*(af*v0 - a0*vf) - pd*ad) + 12*vd_vd;
        polynom[3] = -3*tf*((a0_a0 + af_af + 2*a0*af)*tf_tf - 4*vd*(a0 + af)*tf + 4*vd_vd);

        auto roots = roots::solve_cubic(polynom[0], polynom[1], polynom[2], polynom[3]);
        for (double t: roots) {
            if (t > tf) {
                continue;
            }

            const double jf = ad/(tf - t);

            profile.t[0] = (2*(vd - a0*tf) + ad*(t - tf))/(2*jf*t);
            profile.t[1] = t;
            profile.t[2] = 0;
            profile.t[3] = 0;
            profile.t[4] = 0;
            profile.t[5] = 0;
            profile.t[6] = tf - (profile.t[0] + profile.t[1]);

            if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jf, vMax, vMin, aMax, aMin, jMax)) {
                return true;
            }
        }
    }

    // 3 step profile (ak. UDU), sometimes missed because of numerical errors
    {
        profile.t[0] = (ad_ad/jMax + 2*(a0 + af)*tf - jMax*tf_tf - 4*vd)/(4*(ad - jMax*tf));
        profile.t[1] = 0;
        profile.t[2] = -ad/(2*jMax) + tf/2;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = tf - (profile.t[0] + profile.t[2]);

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    return false;
}

bool PositionThirdOrderStep2::time_none_smooth(Profile& profile, double vMax, double vMin, double aMax, double aMin, double jMax) {
    {
        const double h0 = ad_ad + 2*jMax*(a0*tf - vd);
        const double h1a = 2*(a0_p3 - af_p3) - 6*a0_a0*(af - jMax*tf) + 6*jMax_jMax*(-pd + tf*v0) + 6*a0*af_af + 3*a0*jMax*(jMax*tf_tf - 2*vd) + 6*af*jMax*(vd - tf*a0);
        const double h1 = std::sqrt(4*h1a*h1a - 18*h0*h0*h0) * std::abs(jMax) / jMax;

        profile.t[0] = 0;
        profile.t[1] = (-a0_p3 + af_p3 + 3*(af_af - a0_a0)*jMax*tf - 3*a0*af*ad - 6*jMax*ad*vd - 6*jMax_jMax*(-2*pd + tf*(v0 + vf)))/(3*jMax*h0);
        profile.t[2] = (4*(a0_p3 - af_p3) + 6*jMax_jMax*a0*tf_tf + 12*a0*af*ad + 12*jMax*(jMax*(tf*v0 - pd) + ad*(vd - a0*tf)) - h1)/(6*jMax*h0);
        profile.t[3] = h1/(3*jMax*h0);
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = tf - (profile.t[1] + profile.t[2] + profile.t[3]);

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    {
        const double h0 = ad_ad + 2*jMax*(vd - af*tf);
        const double h0b = af_p3 - 3*jMax_jMax*(af*tf_tf + 2*(pd - tf*vf));
        const double h1a = a0_p3 + 3*a0*af*ad - h0b;
        const double h1 = std::sqrt(4*h1a*h1a - 6*h0*(a0_p4 + af_p4 - 4*a0_p3*af + 6*a0_a0*af_af + 12*jMax_jMax*(vd_vd - 2*af*(pd - tf*v0)) - 4*a0*h0b)) * std::abs(jMax) / jMax;

        profile.t[0] = -(2*h1a + h1)/(6*jMax*h0);
        profile.t[1] = h1/(3*jMax*h0);
        profile.t[2] = profile.t[0] - (af - a0)/jMax;
        profile.t[3] = 0;
        profile.t[4] = 0;
        profile.t[5] = tf - (profile.t[0] + profile.t[1] + profile.t[2]);
        profile.t[6] = 0;

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    // Solution 3
    {
        const double h0 = std::sqrt(3*(a0_p4 + af_p4 - 4*af_p3*jMax*tf + 6*af_af*jMax_jMax*tf_tf - 4*a0_p3*(af - jMax*tf) + 6*a0_a0*(af - jMax*tf)*(af - jMax*tf) + 24*af*jMax_jMax*(-pd + tf*v0) - 4*a0*(af_p3 - 3*af_af*jMax*tf + 6*jMax_jMax*(-pd + tf*vf)) - 12*jMax_jMax*(-vd_vd + jMax*tf*(-2*pd + tf*(v0 + vf))))) * std::abs(jMax) / jMax;
        const double h1 = std::sqrt(3*(3*a0_a0 + 3*af_af - 6*a0*af - 6*ad*jMax*tf + 3*jMax_jMax*tf_tf - 2*h0)) * std::abs(jMax) / jMax;

        profile.t[0] = (-3*(a0_a0 + af_af) + 6*a0*af + 6*jMax*(vd - a0*tf) + h0)/(6*jMax*(-ad + jMax*tf));
        profile.t[1] = 0;
        profile.t[2] = (3*jMax*tf - 3*ad - h1)/(6*jMax);
        profile.t[3] = h1/(3*jMax);
        profile.t[4] = 0;
        profile.t[5] = 0;
        profile.t[6] = tf - (profile.t[0] + profile.t[2] + profile.t[3]);

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    // Solution 2
    {
        const double h0 = 6*(ad_ad + 2*af*jMax*tf - 2*jMax*vd);
        const double h1a = 2*(a0_p3 - af_p3 + 3*a0*af*ad + 6*jMax_jMax*(pd - tf*vf) + 3*jMax_jMax*af*tf_tf);
        const double h1 = std::sqrt(h1a*h1a - h0*(a0_p4 - 4*a0_p3*af + 6*a0_a0*af_af + af_p4 + 24*af*jMax_jMax*(-pd + tf*v0) + 12*jMax_jMax*vd_vd - 4*a0*(af_p3 - 3*af*jMax_jMax*tf_tf + 6*jMax_jMax*(-pd + tf*vf)))) * std::abs(jMax) / jMax;
        const double h2 = 4*a0_p3 - 4*af_p3 + 12*a0*af*ad - 12*jMax_jMax*(pd - tf*vf) - 6*jMax_jMax*af*tf_tf + 12*ad*jMax*(vd - af*tf);
        const double h3 = jMax*h0;

        profile.t[0] = 0;
        profile.t[1] = 0;
        profile.t[2] = (h1a + h1)/h3;
        profile.t[3] = -(h2 + h1)/h3;
        profile.t[4] = (h2 - h1)/h3;
        profile.t[5] = tf - (profile.t[2] + profile.t[3] + profile.t[4]);
        profile.t[6] = 0;

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    // Solution 1
    {
        const double h0 = std::sqrt((a0_p4 + af_p4 - 4*af_p3*jMax*tf + 6*af_af*jMax_jMax*tf_tf - 4*a0_p3*(af - jMax*tf) + 6*a0_a0*(af - jMax*tf)*(af - jMax*tf) + 24*af*jMax_jMax*(-pd + tf*v0) - 4*a0*(af_p3 - 3*af_af*jMax*tf + 6*jMax_jMax*(-pd + tf*vf)) - 12*jMax_jMax*(-vd_vd + jMax*tf*(-2*pd + tf*(v0 + vf)))) / 3) * std::abs(jMax) / jMax;
        const double h1 = std::sqrt(ad_ad - 2*ad*jMax*tf + jMax_jMax*tf_tf + 2*h0) * std::abs(jMax) / jMax;

        profile.t[0] = -(ad_ad + 2*jMax*(a0*tf - vd) + h0)/(2*jMax*(-ad + jMax*tf));
        profile.t[1] = 0;
        profile.t[2] = 0;
        profile.t[3] = 0;
        profile.t[4] = (-ad + jMax*tf - h1)/(2*jMax);
        profile.t[5] = h1/jMax;
        profile.t[6] = tf - (profile.t[0] + profile.t[4] + profile.t[5]);

        if (profile.check_with_timing<ControlSigns::UDDU, ReachedLimits::NONE>(tf, jMax, vMax, vMin, aMax, aMin)) {
            return true;
        }
    }

    return false;
}

bool PositionThirdOrderStep2::get_profile(Profile& profile) {
    // Test all cases to get ones that match
    // However we should guess which one is correct and try them first...
    const bool up_first = (pd > tf * v0);
    const double vMax = up_first ? _vMax : _vMin;
    const double vMin = up_first ? _vMin : _vMax;
    const double aMax = up_first ? _aMax : _aMin;
    const double aMin = up_first ? _aMin : _aMax;
    const double jMax = up_first ? _jMax : -_jMax;

    return time_acc0_acc1_vel(profile, vMax, vMin, aMax, aMin, jMax)
        || time_vel(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc0_vel(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc1_vel(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc0_acc1_vel(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_vel(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_acc0_vel(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_acc1_vel(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_acc0_acc1(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc0(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc1(profile, vMax, vMin, aMax, aMin, jMax)
        || time_none(profile, vMax, vMin, aMax, aMin, jMax)
        || time_acc0_acc1(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_acc0(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_acc1(profile, vMin, vMax, aMin, aMax, -jMax)
        || time_none(profile, vMin, vMax, aMin, aMax, -jMax);
}

} // namespace ruckig
