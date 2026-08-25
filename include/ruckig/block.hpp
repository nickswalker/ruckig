#pragma once

#include <algorithm>
#include <limits>
#include <numeric>
#include <optional>
#include <string>

#include <ruckig/profile.hpp>

// Decision per GOAL.md:220 -- Block construction: live-slot scheme chosen
// over bug-surface's conservative-interval scheme. This file adopts
// numerical-stability's slot-owning Block wholesale:
//   - Block owns candidate slots of Step1 searches (p_min + candidates[5],
//     6d34a6/12e559c) -- searches build candidates in live Block slots,
//     Block::calculate_block restructured to (Block&, size_t, const Profile&)
//     with boundary brake restoration and extra_duration handling.
//   - Duplicate merging via relative duration tolerance 256*eps (fixes #255/#216,
//     issues #240/#255) instead of absolute epsilon guards.
// Hybrid overlay per integration reconcilation: bug-surface's
// `intervals_lower_bound` is retained as orthogonal field. Numerical removed
// extended families, but integration's velocity_third_step1.cpp still lowers
// t_min via ACC0_ACC1/VEL families and sets intervals_lower_bound = t_min
// before the lowering, to avoid over-blocking. Keeping the field + guard in
// is_blocked() keeps compilability and correctness until velocity is fully
// ported; it does not conflict with live-slot ownership.

namespace ruckig {

//! Which times are possible for synchronization?
class Block {
    inline static void remove_profile(Profile* valid_profiles, size_t& valid_profile_counter, size_t index) {
        for (size_t i = index; i < valid_profile_counter - 1; ++i) {
            valid_profiles[i] = valid_profiles[i + 1];
        }
        valid_profile_counter -= 1;
    }

    // Legacy array overload retained for velocity_third_step1's 13-slot
    // extended-family search (orthogonal to live-slot). Kept so that
    // velocity's `Block::calculate_block(block, array<Profile,13>, n)` keeps
    // compiling until it is ported to slot-owning candidates. Delegates to
    // same relative-tolerance duplicate merging.
    template<size_t N>
    inline static void remove_profile(std::array<Profile, N>& valid_profiles, size_t& valid_profile_counter, size_t index) {
        for (size_t i = index; i < valid_profile_counter - 1; ++i) {
            valid_profiles[i] = valid_profiles[i + 1];
        }
        valid_profile_counter -= 1;
    }

    //! Merge profiles that describe the same motion.
    //!
    //! Step 1 solves its equations once per (direction, reached-limits)
    //! parameterization. Close to a boundary between two parameterizations the
    //! same physical profile satisfies several of them at once, so it is found
    //! more than once -- up to four times in practice. Those duplicates have to
    //! be merged before the block structure is derived from the profile count,
    //! because blocked intervals come in pairs and an even count is otherwise
    //! reported to the user as an error (issues #240, #255).
    //!
    //! Durations are compared with a relative tolerance: an absolute one is
    //! meaningless across trajectories lasting anywhere from 1e-6 s to 1e6 s.
    inline static void remove_duplicate_profiles(Profile* valid_profiles, size_t& valid_profile_counter) {
        constexpr double rel_tolerance {256 * std::numeric_limits<double>::epsilon()};

        for (size_t i = 0; i + 1 < valid_profile_counter; ++i) {
            const double duration = valid_profiles[i].t_sum.back();
            const double tolerance = rel_tolerance * std::max(1.0, std::abs(duration));
            for (size_t j = i + 1; j < valid_profile_counter; ) {
                if (std::abs(valid_profiles[j].t_sum.back() - duration) <= tolerance) {
                    remove_profile(valid_profiles, valid_profile_counter, j);
                } else {
                    ++j;
                }
            }
        }
    }

    //! Drop candidates until the count is odd again, closest pair first.
    //!
    //! The feasible durations of a one-DoF problem are `[t_min, inf)` minus at
    //! most two open gaps, so the boundaries Step 1 reports are odd in number:
    //! the minimum, plus two per gap. An even count is therefore not a property
    //! of the problem but a sign that two candidates describe the same
    //! boundary, and the block structure below -- which reads the count -- has
    //! nothing sensible to do with it.
    //!
    //! A fixed ULP tolerance cannot reliably identify that pair. The two
    //! parameterizations that meet at a family boundary agree there, but Step 1
    //! locates the boundary through a root that is double at exactly that
    //! point, so it is found only to about the square root of machine
    //! precision. Duration is stationary in that parameter at the extremum, so
    //! the two durations then differ by the *square* of that error: a
    //! parameterization offset of 3e-7 -- itself far too large to read as zero
    //! -- produces a duration gap of 2e-13, which is thousands of ULP. Guessing
    //! a threshold is wrong in both directions: too small leaves the count even
    //! and refuses a problem whose answer is already in hand, too large merges
    //! the ends of a real gap and hides it.
    //!
    //! The invariant identifies the pair instead, with no threshold at all: it
    //! is the closest one, and it is closest by orders of magnitude, because
    //! every other neighbouring pair is separated by real structure. The faster
    //! of the two is kept, so `t_min` is never raised.
    //!
    //! This never produces a wrong trajectory. The block structure only steers
    //! which durations synchronization asks Step 2 for; every profile Step 2
    //! returns is still checked against the limits and the target. A misjudged
    //! boundary costs a solve, not correctness.
    inline static void merge_closest_until_odd(Profile* valid_profiles, size_t& valid_profile_counter) {
        // A count of two is read as an interval below rather than through the
        // parity rule, so leave it alone.
        while (valid_profile_counter > 2 && valid_profile_counter % 2 == 0) {
            size_t drop = 1;
            double closest = std::numeric_limits<double>::infinity();
            for (size_t i = 0; i + 1 < valid_profile_counter; ++i) {
                for (size_t j = i + 1; j < valid_profile_counter; ++j) {
                    const double d_i = valid_profiles[i].t_sum.back();
                    const double d_j = valid_profiles[j].t_sum.back();
                    const double gap = std::abs(d_j - d_i) / std::max(1.0, std::max(std::abs(d_i), std::abs(d_j)));
                    if (gap < closest) {
                        closest = gap;
                        drop = (d_i < d_j) ? j : i;
                    }
                }
            }
            remove_profile(valid_profiles, valid_profile_counter, drop);
        }
    }

    //! The same, for the array-held candidates of the velocity interface's
    //! extended-family search.
    template<size_t N>
    inline static void merge_closest_until_odd(std::array<Profile, N>& valid_profiles, size_t& valid_profile_counter) {
        while (valid_profile_counter > 2 && valid_profile_counter % 2 == 0) {
            size_t drop = 1;
            double closest = std::numeric_limits<double>::infinity();
            for (size_t i = 0; i + 1 < valid_profile_counter; ++i) {
                for (size_t j = i + 1; j < valid_profile_counter; ++j) {
                    const double d_i = valid_profiles[i].t_sum.back();
                    const double d_j = valid_profiles[j].t_sum.back();
                    const double gap = std::abs(d_j - d_i) / std::max(1.0, std::max(std::abs(d_i), std::abs(d_j)));
                    if (gap < closest) {
                        closest = gap;
                        drop = (d_i < d_j) ? j : i;
                    }
                }
            }
            remove_profile<N>(valid_profiles, valid_profile_counter, drop);
        }
    }

    template<size_t N>
    inline static void remove_duplicate_profiles(std::array<Profile, N>& valid_profiles, size_t& valid_profile_counter) {
        constexpr double rel_tolerance {256 * std::numeric_limits<double>::epsilon()};

        for (size_t i = 0; i + 1 < valid_profile_counter; ++i) {
            const double duration = valid_profiles[i].t_sum.back();
            const double tolerance = rel_tolerance * std::max(1.0, std::abs(duration));
            for (size_t j = i + 1; j < valid_profile_counter; ) {
                if (std::abs(valid_profiles[j].t_sum.back() - duration) <= tolerance) {
                    remove_profile<N>(valid_profiles, valid_profile_counter, j);
                } else {
                    ++j;
                }
            }
        }
    }

public:
    struct Interval {
        double left, right; // [s]
        Profile profile; // Profile corresponding to right (end) time

        explicit Interval(double left, double right): left(left), right(right) { }

        explicit Interval(const Profile& profile_left, const Profile& profile_right) {
            const double left_duration = profile_left.t_sum.back() + profile_left.brake.duration + profile_left.accel.duration;
            const double right_duration = profile_right.t_sum.back() + profile_right.brake.duration + profile_right.accel.duration;
            if (left_duration < right_duration) {
                left = left_duration;
                right = right_duration;
                profile = profile_right;
            } else {
                left = right_duration;
                right = left_duration;
                profile = profile_left;
            }
        };

        // Like the above, for candidates that carry no brake of their own:
        // both durations share the search boundary's.
        explicit Interval(const Profile& profile_left, const Profile& profile_right, double extra_duration) {
            const double left_duration = profile_left.t_sum.back() + extra_duration;
            const double right_duration = profile_right.t_sum.back() + extra_duration;
            if (left_duration < right_duration) {
                left = left_duration;
                right = right_duration;
                profile = profile_right;
            } else {
                left = right_duration;
                right = left_duration;
                profile = profile_left;
            }
        };
    };

    void set_min_profile(const Profile& profile) {
        p_min = profile;
        t_min = p_min.t_sum.back() + p_min.brake.duration + p_min.accel.duration;
        a = std::nullopt;
        b = std::nullopt;
    }

    //! The minimum profile, followed without a gap by the scratch slots the
    //! Step 1 searches build their candidate profiles in.
    //!
    //! The searches used to collect candidates in a local array and copy the
    //! winner into `p_min` afterwards. Since one contiguous run of slots
    //! starting here serves as both, a search that finds a single candidate --
    //! the common case -- has already written it where the block wants it, and
    //! the copy falls away.
    Profile p_min;
    static constexpr size_t number_of_candidate_slots {5};
    std::array<Profile, number_of_candidate_slots> candidates; // &candidates[0] == &p_min + 1

    double t_min; // [s]

    // Bug-surface overlay (orthogonal to live-slot): blocked intervals are
    // derived from one search's candidate landscape. When a later family
    // lowers t_min below that landscape (velocity interface's extended
    // families), the intervals' "no solution here" claims no longer hold
    // below the legacy minimum -- the new families serve durations there
    // through Step 2. Sync therefore ignores the intervals below this bound.
    // Lowest() keeps them fully valid. Retained per hybrid decision above.
    double intervals_lower_bound {std::numeric_limits<double>::lowest()};

    // Max. 2 intervals can be blocked: called a and b with corresponding profiles, order does not matter
    std::optional<Interval> a, b;

    //! Derive the block structure from the candidate profiles the searches
    //! have built in `block.p_min` followed by `block.candidates`.
    //!
    //! The first candidate sits in `p_min` itself, so a single candidate --
    //! the common case -- is already where the block wants it and nothing is
    //! copied. With more than one, the fastest is copied into `p_min` exactly
    //! as `set_min_profile` always did.
    //!
    //! The searches carry only the kinematic boundary from slot to slot, so
    //! every candidate's duration is computed from the shared brake durations
    //! of `boundary`, and whichever profiles survive into the block structure
    //! get the boundary's brake trajectories restored onto them.
    template<bool numerical_robust = true>
    static bool calculate_block(Block& block, size_t valid_profile_counter, const Profile& boundary) {
        Profile* const valid_profiles = &block.p_min;
        const double extra_duration = boundary.brake.duration + boundary.accel.duration;

        remove_duplicate_profiles(valid_profiles, valid_profile_counter);
        merge_closest_until_odd(valid_profiles, valid_profile_counter);

        // Restore what the searches left out, on the profiles that survive.
        const auto restore_brake = [&](Profile& profile) {
            profile.brake = boundary.brake;
            profile.accel = boundary.accel;
        };

        if (valid_profile_counter == 1) {
            block.set_min_profile(valid_profiles[0]);
            return true;

        } else if (valid_profile_counter == 2) {
            if constexpr (numerical_robust) {
                const size_t idx_min = (valid_profiles[0].t_sum.back() < valid_profiles[1].t_sum.back()) ? 0 : 1;
                const size_t idx_else_1 = (idx_min + 1) % 2;

                // The interval reads both slots while they still hold their
                // own candidates: setting the minimum below overwrites slot
                // zero, which is one of the two whenever the minimum is not.
                // Installing the minimum must not go through
                // `set_min_profile`: it clears the intervals, and the interval
                // above was built from the live slots *before* slot zero gets
                // overwritten by this copy.
                block.b = std::nullopt;
                block.a.emplace(valid_profiles[idx_min], valid_profiles[idx_else_1], extra_duration);

                if (idx_min != 0) {
                    block.p_min = valid_profiles[idx_min];
                    block.p_min.brake = boundary.brake;
                    block.p_min.accel = boundary.accel;
                }
                block.t_min = valid_profiles[idx_min].t_sum.back() + extra_duration;
                restore_brake(block.a->profile);
                return true;
            }

        } else if (valid_profile_counter % 2 == 0) {
            return false;
        }

        // Find index of fastest profile
        const auto idx_min_it = std::min_element(valid_profiles, valid_profiles + valid_profile_counter, [](const Profile& a, const Profile& b) { return a.t_sum.back() < b.t_sum.back(); });
        const size_t idx_min = std::distance(valid_profiles, idx_min_it);

        if (valid_profile_counter == 3) {
            block.b = std::nullopt;
            const size_t idx_else_1 = (idx_min + 1) % 3;
            const size_t idx_else_2 = (idx_min + 2) % 3;

            block.a.emplace(valid_profiles[idx_else_1], valid_profiles[idx_else_2], extra_duration);

            if (idx_min != 0) {
                block.p_min = valid_profiles[idx_min];
                block.p_min.brake = boundary.brake;
                block.p_min.accel = boundary.accel;
            }
            block.t_min = valid_profiles[idx_min].t_sum.back() + extra_duration;
            restore_brake(block.a->profile);
            return true;

        } else if (valid_profile_counter == 5) {
            const size_t idx_else_1 = (idx_min + 1) % 5;
            const size_t idx_else_2 = (idx_min + 2) % 5;
            const size_t idx_else_3 = (idx_min + 3) % 5;
            const size_t idx_else_4 = (idx_min + 4) % 5;

            if (valid_profiles[idx_else_1].direction == valid_profiles[idx_else_2].direction) {
                block.a.emplace(valid_profiles[idx_else_1], valid_profiles[idx_else_2], extra_duration);
                block.b.emplace(valid_profiles[idx_else_3], valid_profiles[idx_else_4], extra_duration);
            } else {
                block.a.emplace(valid_profiles[idx_else_1], valid_profiles[idx_else_4], extra_duration);
                block.b.emplace(valid_profiles[idx_else_2], valid_profiles[idx_else_3], extra_duration);
            }

            if (idx_min != 0) {
                block.p_min = valid_profiles[idx_min];
                block.p_min.brake = boundary.brake;
                block.p_min.accel = boundary.accel;
            }
            block.t_min = valid_profiles[idx_min].t_sum.back() + extra_duration;
            restore_brake(block.a->profile);
            restore_brake(block.b->profile);
            return true;
        }

        return false;

    }

    // Legacy array overload for velocity extended-family path (13 slots).
    // Retained alongside live-slot calculate_block above so that
    // velocity_third_step1.cpp keeps compiling. Uses same relative-tolerance
    // duplicate merging and interval logic as bug-surface, but delegates
    // duplicate handling to the templated helper above.
    template<size_t N, bool numerical_robust = true>
    static bool calculate_block(Block& block, std::array<Profile, N>& valid_profiles, size_t valid_profile_counter) {
        remove_duplicate_profiles<N>(valid_profiles, valid_profile_counter);
        merge_closest_until_odd<N>(valid_profiles, valid_profile_counter);

        if (valid_profile_counter == 1) {
            block.set_min_profile(valid_profiles[0]);
            return true;

        } else if (valid_profile_counter == 2) {
            if constexpr (numerical_robust) {
                const size_t idx_min = (valid_profiles[0].t_sum.back() < valid_profiles[1].t_sum.back()) ? 0 : 1;
                const size_t idx_else_1 = (idx_min + 1) % 2;

                block.set_min_profile(valid_profiles[idx_min]);
                block.a = Interval(valid_profiles[idx_min], valid_profiles[idx_else_1]);
                return true;
            }

        } else if (valid_profile_counter % 2 == 0) {
            return false;
        }

        // Find index of fastest profile
        const auto idx_min_it = std::min_element(valid_profiles.cbegin(), valid_profiles.cbegin() + valid_profile_counter, [](const Profile& a, const Profile& b) { return a.t_sum.back() < b.t_sum.back(); });
        const size_t idx_min = std::distance(valid_profiles.cbegin(), idx_min_it);

        block.set_min_profile(valid_profiles[idx_min]);

        if (valid_profile_counter == 3) {
            const size_t idx_else_1 = (idx_min + 1) % 3;
            const size_t idx_else_2 = (idx_min + 2) % 3;

            block.a = Interval(valid_profiles[idx_else_1], valid_profiles[idx_else_2]);
            return true;

        } else if (valid_profile_counter == 5) {
            const size_t idx_else_1 = (idx_min + 1) % 5;
            const size_t idx_else_2 = (idx_min + 2) % 5;
            const size_t idx_else_3 = (idx_min + 3) % 5;
            const size_t idx_else_4 = (idx_min + 4) % 5;

            if (valid_profiles[idx_else_1].direction == valid_profiles[idx_else_2].direction) {
                block.a = Interval(valid_profiles[idx_else_1], valid_profiles[idx_else_2]);
                block.b = Interval(valid_profiles[idx_else_3], valid_profiles[idx_else_4]);
            } else {
                block.a = Interval(valid_profiles[idx_else_1], valid_profiles[idx_else_4]);
                block.b = Interval(valid_profiles[idx_else_2], valid_profiles[idx_else_3]);
            }
            return true;
        }

        return false;
    }

    inline bool is_blocked(double t) const {
        if (t < t_min) {
            return true;
        }
        if (t < intervals_lower_bound) {
            return false; // Region served by the families that lowered t_min
        }
        return (a && a->left < t && t < a->right) || (b && b->left < t && t < b->right);
    }

    const Profile& get_profile(double t) const {
        if (b && t >= b->right) {
            return b->profile;
        }
        if (a && t >= a->right) {
            return a->profile;
        }
        return p_min;
    }

    std::string to_string() const {
        std::string result = "[" + std::to_string(t_min) + " ";
        if (a) {
            result += std::to_string(a->left) + "] [" + std::to_string(a->right) + " ";
        }
        if (b) {
            result += std::to_string(b->left) + "] [" + std::to_string(b->right) + " ";
        }
        return result + "-";
    }
};

} // namespace ruckig
