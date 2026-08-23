#include <ruckig/block.hpp>
#include <ruckig/velocity.hpp>


namespace ruckig {

VelocityThirdOrderStep1::VelocityThirdOrderStep1(double v0, double a0, double vf, double af, double vMax, double vMin, double aMax, double aMin, double jMax): v0(v0), a0(a0), af(af), _vMax(vMax), _vMin(vMin), _aMax(aMax), _aMin(aMin), _jMax(jMax) {
    vd = vf - v0;
}
void VelocityThirdOrderStep1::time_acc0(ProfileIter& profile, double aMax, double aMin, double jMax, bool) const {
    profile->t[0] = (-a0 + aMax)/jMax;
    profile->t[1] = (a0*a0 + af*af)/(2*aMax*jMax) - aMax/jMax + vd/aMax;
    profile->t[2] = (-af + aMax)/jMax;
    profile->t[3] = 0;
    profile->t[4] = 0;
    profile->t[5] = 0;
    profile->t[6] = 0;

    if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::ACC0>(jMax, aMax, aMin, _vMax, _vMin)) {
        add_profile(profile);
    }
}

void VelocityThirdOrderStep1::time_acc0_acc1(ProfileIter& profile, double aMax, double aMin, double jMax, bool return_after_found) const {
    // Both acceleration plateaus without touching a velocity bound. The jerk
    // phases are fixed by the boundary accelerations; the delta-v remainder is
    // carried through aMax*t1 + aMin*t5 = R, so the shortest candidates sit at
    // the two vertices of that line.
    const double t0 = (-a0 + aMax)/jMax;
    const double t2 = aMax/jMax;
    const double t4 = -aMin/jMax;
    const double t6 = t4 + af/jMax;

    const double K = a0*t0 + jMax*(t0*t0)/2
        + (aMax*aMax)/(2*jMax) - (aMin*aMin)/(2*jMax)
        + aMin*t6 + jMax*(t6*t6)/2;
    const double R = vd - K;

    // Solution 1: plateau only on the aMax side
    {
        profile->t[0] = t0;
        profile->t[1] = R/aMax;
        profile->t[2] = t2;
        profile->t[3] = 0;
        profile->t[4] = t4;
        profile->t[5] = 0;
        profile->t[6] = t6;

        if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(jMax, aMax, aMin, _vMax, _vMin)) {
            add_profile(profile);
            if (return_after_found) {
                return;
            }
        }
    }

    // Solution 2: plateau only on the aMin side
    {
        profile->t[0] = t0;
        profile->t[1] = 0;
        profile->t[2] = t2;
        profile->t[3] = 0;
        profile->t[4] = t4;
        profile->t[5] = R/aMin;
        profile->t[6] = t6;

        if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::ACC0_ACC1>(jMax, aMax, aMin, _vMax, _vMin)) {
            add_profile(profile);
        }
    }
}

void VelocityThirdOrderStep1::time_all_vel(ProfileIter& profile, double aMax, double aMin, double jMax, bool return_after_found) const {
    // Touch the binding velocity bound exactly at the end of the second jerk
    // phase; the touch pins t1, the remaining delta-v pins t5. A positive
    // cruise never dominates: truncating a hold at the bound stays feasible
    // and is shorter.
    const double v_bound = (aMax > 0) ? _vMax : _vMin;

    const double t0 = (-a0 + aMax)/jMax;
    const double t2 = aMax/jMax;
    const double t4 = -aMin/jMax;
    const double t6 = t4 + af/jMax;

    const double v_reach = v0 + a0*t0 + jMax*(t0*t0)/2 + (aMax*aMax)/(2*jMax);
    const double t1 = (v_bound - v_reach)/aMax;

    const double K = a0*t0 + jMax*(t0*t0)/2
        + (aMax*aMax)/(2*jMax) - (aMin*aMin)/(2*jMax)
        + aMin*t6 + jMax*(t6*t6)/2;
    const double t5 = (vd - K - aMax*t1)/aMin;

    profile->t[0] = t0;
    profile->t[1] = t1;
    profile->t[2] = t2;
    profile->t[3] = 0;
    profile->t[4] = t4;
    profile->t[5] = t5;
    profile->t[6] = t6;

    if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::ACC0_VEL>(jMax, aMax, aMin, _vMax, _vMin)) {
        add_profile(profile);
        if (return_after_found) {
            return;
        }
    }
}

void VelocityThirdOrderStep1::time_none(ProfileIter& profile, double aMax, double aMin, double jMax, bool return_after_found) const {
    double h1 = (a0*a0 + af*af)/2 + jMax*vd;
    if (h1 >= 0.0) {
        h1 = std::sqrt(h1);

        // Solution 1
        {
            profile->t[0] = -(a0 + h1)/jMax;
            profile->t[1] = 0;
            profile->t[2] = -(af + h1)/jMax;
            profile->t[3] = 0;
            profile->t[4] = 0;
            profile->t[5] = 0;
            profile->t[6] = 0;

            if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, aMax, aMin, _vMax, _vMin)) {
                add_profile(profile);
                if (return_after_found) {
                    return;
                }
            }
        }

        // Solution 2
        {
            profile->t[0] = (-a0 + h1)/jMax;
            profile->t[1] = 0;
            profile->t[2] = (-af + h1)/jMax;
            profile->t[3] = 0;
            profile->t[4] = 0;
            profile->t[5] = 0;
            profile->t[6] = 0;

            if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(jMax, aMax, aMin, _vMax, _vMin)) {
                add_profile(profile);
            }
        }
    }
}

bool VelocityThirdOrderStep1::time_all_single_step(Profile* profile, double aMax, double aMin, double) const {
    if (std::abs(af - a0) > DBL_EPSILON) {
        return false;
    }

    profile->t[0] = 0;
    profile->t[1] = 0;
    profile->t[2] = 0;
    profile->t[3] = 0;
    profile->t[4] = 0;
    profile->t[5] = 0;
    profile->t[6] = 0;

    if (std::abs(a0) > DBL_EPSILON) {
        profile->t[3] = vd / a0;
        if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, aMax, aMin, _vMax, _vMin)) {
            return true;
        }

    } else if (std::abs(vd) < DBL_EPSILON) {
        if (profile->check_for_velocity<ControlSigns::UDDU, ReachedLimits::NONE>(0.0, aMax, aMin, _vMax, _vMin)) {
            return true;
        }
    }

    return false;
}


bool VelocityThirdOrderStep1::get_profile(const Profile& input, Block& block) {
    // Zero-limits special case
    if (_jMax == 0.0) {
        auto& p = block.p_min;
        p.set_boundary(input);

        if (time_all_single_step(&p, _aMax, _aMin, _jMax)) {
            block.t_min = p.t_sum.back() + p.brake.duration + p.accel.duration;
            if (std::abs(a0) > DBL_EPSILON) {
                block.a = Block::Interval(block.t_min, std::numeric_limits<double>::infinity());
            }
            return true;
        }
        return false;
    }

    const ProfileIter start = valid_profiles.begin();
    ProfileIter profile = start;
    profile->set_boundary(input);

    size_t legacy_count = 0;
    if (std::abs(af) < DBL_EPSILON) {
        // There is no blocked interval when af==0, so return after first found profile
        const double aMax = (vd >= 0) ? _aMax : _aMin;
        const double aMin = (vd >= 0) ? _aMin : _aMax;
        const double jMax = (vd >= 0) ? _jMax : -_jMax;

        time_none(profile, aMax, aMin, jMax, true);
        if (profile > start) { goto return_block; }
        time_acc0(profile, aMax, aMin, jMax, true);
        if (profile > start) { goto return_block; }
        time_all_vel(profile, aMax, aMin, jMax, true);
        if (profile > start) { goto return_block; }
        time_acc0_acc1(profile, aMax, aMin, jMax, true);
        if (profile > start) { goto return_block; }

        time_none(profile, aMin, aMax, -jMax, true);
        if (profile > start) { goto return_block; }
        time_acc0(profile, aMin, aMax, -jMax, true);
        if (profile > start) { goto return_block; }
        time_all_vel(profile, aMin, aMax, -jMax, true);
        if (profile > start) { goto return_block; }
        time_acc0_acc1(profile, aMin, aMax, -jMax, true);

    } else {
        // Legacy families (NONE/ACC0) feed the blocked-interval structure:
        // their parameterizations pair up in a way the block construction
        // understands. The extended families (ACC0_ACC1 vertices, velocity-
        // bound touch) compete for the minimum-time profile only; their
        // durations form continuous reachable ranges rather than isolated
        // extrema, so claiming blocked intervals from them is neither needed
        // nor obviously sound. Synchronization stays conservative: it may
        // skip a feasible duration inside a stale gap, never pick an
        // infeasible one -- Step 2 revalidates whatever it is handed.
        time_none(profile, _aMax, _aMin, _jMax, false);
        time_none(profile, _aMin, _aMax, -_jMax, false);
        time_acc0(profile, _aMax, _aMin, _jMax, false);
        time_acc0(profile, _aMin, _aMax, -_jMax, false);
        legacy_count = std::distance(start, profile);

        time_all_vel(profile, _aMax, _aMin, _jMax, false);
        time_all_vel(profile, _aMin, _aMax, -_jMax, false);
        time_acc0_acc1(profile, _aMax, _aMin, _jMax, false);
        time_acc0_acc1(profile, _aMin, _aMax, -_jMax, false);
    }

return_block:
    const size_t total_count = std::distance(start, profile);

    // Fastest extended-family candidate, if any
    bool have_extended_best = false;
    size_t extended_best = 0;
    for (size_t i = legacy_count; i < total_count; ++i) {
        if (!have_extended_best || valid_profiles[i].t_sum.back() < valid_profiles[extended_best].t_sum.back()) {
            have_extended_best = true;
            extended_best = i;
        }
    }

    if (legacy_count > 0 && Block::calculate_block(block, valid_profiles, legacy_count)) {
        if (have_extended_best && valid_profiles[extended_best].t_sum.back() + valid_profiles[extended_best].brake.duration + valid_profiles[extended_best].accel.duration < block.t_min) {
            // The blocked intervals describe the legacy landscape; the
            // extended families serve durations below it through Step 2.
            block.intervals_lower_bound = block.t_min;
            block.set_min_profile(valid_profiles[extended_best]);
        }
        return true;
    }

    // No usable legacy block (nothing found, or an unsupported even count):
    // fall back to the overall fastest candidate without blocked intervals.
    {
        size_t best = total_count;
        for (size_t i = 0; i < total_count; ++i) {
            if (best == total_count || valid_profiles[i].t_sum.back() < valid_profiles[best].t_sum.back()) {
                best = i;
            }
        }
        if (best == total_count) {
            return false;
        }

        const Profile fastest = valid_profiles[best];
    block.set_min_profile(fastest);
    return true;
}
}

} // namespace ruckig
