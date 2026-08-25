#pragma once

#include <optional>


namespace ruckig {

//! Mathematical equations for Step 1 in third-order velocity interface: Extremal profiles
class VelocityThirdOrderStep1 {
    using ReachedLimits = Profile::ReachedLimits;
    using ControlSigns = Profile::ControlSigns;

    const double v0, a0, af;
    const double _vMax, _vMin;
    const double _aMax, _aMin, _jMax;

    // Pre-calculated expressions
    double vd;

    // Max 12 valid profiles: per direction parameterization at most
    // 2 (NONE) + 1 (ACC0) + 1 (VEL touch) + 2 (ACC0_ACC1 vertices); one extra
    // slot carries the boundary between candidates. All slots live in the
    // block itself (`&block.p_min`, see `get_profile`).
    using ProfileIter = Profile*;
    Profile* valid_profiles_end {nullptr};
    void time_acc0(ProfileIter& profile, double aMax, double aMin, double jMax, bool return_after_found) const;
    void time_acc0_acc1(ProfileIter& profile, double aMax, double aMin, double jMax, bool return_after_found) const;
    void time_all_vel(ProfileIter& profile, double aMax, double aMin, double jMax, bool return_after_found) const;
    void time_none(ProfileIter& profile, double aMax, double aMin, double jMax, bool return_after_found) const;

    // Only for zero-limits case
    bool time_all_single_step(Profile* profile, double aMax, double aMin, double jMax) const;

    inline void add_profile(ProfileIter& profile) const {
        if (profile + 1 == valid_profiles_end) {
            return;
        }
        const auto prev_profile = profile;
        ++profile;
        profile->set_boundary(*prev_profile);
    }

public:
    explicit VelocityThirdOrderStep1(double v0, double a0, double vf, double af, double vMax, double vMin, double aMax, double aMin, double jMax);

    bool get_profile(const Profile& input, Block& block);
};


//! Mathematical equations for Step 2 in third-order velocity interface: Time synchronization
class VelocityThirdOrderStep2 {
    using ReachedLimits = Profile::ReachedLimits;
    using ControlSigns = Profile::ControlSigns;
    const double v0, a0, tf, af;

    const double _vMax, _vMin, _aMax, _aMin, _jMax;

    // Pre-calculated expressions
    double vd, ad;

    bool time_acc0(Profile& profile, double aMax, double aMin, double jMax);
    bool time_none(Profile& profile, double aMax, double aMin, double jMax);

    bool time_acc0_acc1(Profile& profile, double aMax, double aMin, double jMax);
    bool time_all_vel(Profile& profile, double aMax, double aMin, double jMax);
    inline bool check_all(Profile& profile, double aMax, double aMin, double jMax) {
        return time_acc0(profile, aMax, aMin, jMax) || time_none(profile, aMax, aMin, jMax);
    }

public:
    explicit VelocityThirdOrderStep2(double tf, double v0, double a0, double vf, double af, double vMax, double vMin, double aMax, double aMin, double jMax);

    bool get_profile(Profile& profile);
};


//! Mathematical equations for Step 1 in second-order velocity interface: Extremal profiles
class VelocitySecondOrderStep1 {
    const double _vMax, _vMin;
    const double _aMax, _aMin;
    double vd; // Pre-calculated expressions

public:
    explicit VelocitySecondOrderStep1(double v0, double vf, double aMax, double aMin, double vMax, double vMin);

    bool get_profile(const Profile& input, Block& block);
};


//! Mathematical equations for Step 2 in second-order velocity interface: Time synchronization
class VelocitySecondOrderStep2 {
    const double tf, _vMax, _vMin, _aMax, _aMin;
    double vd; // Pre-calculated expressions

public:
    explicit VelocitySecondOrderStep2(double tf, double v0, double vf, double aMax, double aMin, double vMax, double vMin);

    bool get_profile(Profile& profile);
};


} // namespace ruckig
