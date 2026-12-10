#pragma once

#include <algorithm>
#include <limits>
#include <numeric>
#include <optional>
#include <string>

#include <ruckig/profile.hpp>


namespace ruckig {

//! Which times are possible for synchronization?
class Block {
    template<size_t N>
    inline static void remove_profile(std::array<Profile, N>& valid_profiles, size_t& valid_profile_counter, size_t index) {
        for (size_t i = index; i < valid_profile_counter - 1; ++i) {
            valid_profiles[i] = valid_profiles[i + 1];
        }
        valid_profile_counter -= 1;
    }

    /**
     * @brief Detect numerically redundant limit classifications of a validated trajectory.
     * @tparam third_order Compare jerk for third-order profiles, acceleration otherwise.
     * @param lhs Previously accepted profile from the same Step 1 search.
     * @param rhs Validated candidate sharing the same input boundary states.
     * @return True if distinct limit classifications meet the direction, control and timing merge criteria.
     * @note This is a numerical comparison, not a proof of mathematical equivalence.
     */
    template<bool third_order>
    static bool equivalent_profile(const Profile& lhs, const Profile& rhs) {
        // Keep same-limit roots and opposite directions for the existing interval pairing.
        if (lhs.limits == rhs.limits || lhs.direction != rhs.direction || lhs.control_signs != rhs.control_signs) {
            return false;
        }

        // Use the existing 32-epsilon scale, capped at one second and reduced for short trajectories.
        const double tolerance = 32 * std::numeric_limits<double>::epsilon()
            * std::min(1.0, std::max(lhs.t_sum.back(), rhs.t_sum.back()));
        if (std::abs(lhs.t_sum.back() - rhs.t_sum.back()) > tolerance) {
            return false;
        }

        // Compare the actual control sequence and its switching times, not only the total duration.
        size_t i {0}, k {0}; // Next segment in each candidate.
        while (i < lhs.t.size() || k < rhs.t.size()) {
            while (i < lhs.t.size() && lhs.t[i] <= tolerance) { ++i; }
            while (k < rhs.t.size() && rhs.t[k] <= tolerance) { ++k; }
            if (i == lhs.t.size() || k == rhs.t.size()) {
                return i == lhs.t.size() && k == rhs.t.size();
            }

            // A third-order segment has constant jerk; a second-order segment has constant acceleration.
            const double control = third_order ? lhs.j[i] : lhs.a[i];
            if (control != (third_order ? rhs.j[k] : rhs.a[k])) {
                return false;
            }

            // Consecutive equal-control segments separated by a rounding-sized plateau form one segment.
            do { ++i; } while (i < lhs.t.size()
                && (lhs.t[i] <= tolerance || (third_order ? lhs.j[i] : lhs.a[i]) == control));
            do { ++k; } while (k < rhs.t.size()
                && (rhs.t[k] <= tolerance || (third_order ? rhs.j[k] : rhs.a[k]) == control));
            if (std::abs(lhs.t_sum[i - 1] - rhs.t_sum[k - 1]) > tolerance) {
                return false;
            }
        }
        return true;
    }

public:
    /**
     * @brief Admit a validated candidate or reuse its scratch slot if it is redundant.
     * @tparam third_order Compare jerk for third-order profiles, acceleration otherwise.
     * @tparam N Candidate array capacity, including one scratch slot.
     * @param valid_profiles Array containing the accepted prefix and the scratch profile.
     * @param profile Iterator to the validated scratch profile; advanced only for a new candidate.
     * @return True if another probe is possible; false if the scratch slot is exhausted.
     * @note On false, profile equals end() and must not be dereferenced or passed to another probe.
     */
    template<bool third_order, size_t N>
    static bool add_profile(const std::array<Profile, N>& valid_profiles, typename std::array<Profile, N>::iterator& profile) {
        if (profile == valid_profiles.cend()) {
            return false;
        }

        // Scan the accepted prefix, preserving the first validated representation and its order.
        for (auto it = valid_profiles.cbegin(); it != profile; ++it) {
            if (equivalent_profile<third_order>(*it, *profile)) {
                return true;
            }
        }

        // Preserve the accepted profile as the boundary source for the next probe.
        const auto prev_profile = profile;
        ++profile;
        if (profile == valid_profiles.cend()) {
            // The mathematical candidate bound was exceeded; do not truncate the candidate set.
            return false;
        }
        profile->set_boundary(*prev_profile);
        return true;
    }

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
    };

    void set_min_profile(const Profile& profile) {
        p_min = profile;
        t_min = p_min.t_sum.back() + p_min.brake.duration + p_min.accel.duration;
        a = std::nullopt;
        b = std::nullopt;
    }

    Profile p_min; // Save min profile so that it doesn't need to be recalculated in Step2
    double t_min; // [s]

    // Max. 2 intervals can be blocked: called a and b with corresponding profiles, order does not matter
    std::optional<Interval> a, b;

    template<size_t N, bool numerical_robust = true>
    static bool calculate_block(Block& block, std::array<Profile, N>& valid_profiles, size_t valid_profile_counter) {
        // std::cout << "---\n " << valid_profile_counter << std::endl;
        // for (size_t i = 0; i < valid_profile_counter; ++i) {
        //     std::cout << valid_profiles[i].t_sum.back() << " " << valid_profiles[i].to_string() << std::endl;
        // }

        // Reject an invalid count before forming an iterator or reading the candidate array.
        if (valid_profile_counter > N) {
            return false;
        }

        if (valid_profile_counter == 1) {
            block.set_min_profile(valid_profiles[0]);
            return true;

        } else if (valid_profile_counter == 2) {
            if (std::abs(valid_profiles[0].t_sum.back() - valid_profiles[1].t_sum.back()) < 8 * std::numeric_limits<double>::epsilon()) {
                block.set_min_profile(valid_profiles[0]);
                return true;
            }

            if constexpr (numerical_robust) {
                const size_t idx_min = (valid_profiles[0].t_sum.back() < valid_profiles[1].t_sum.back()) ? 0 : 1;
                const size_t idx_else_1 = (idx_min + 1) % 2;

                block.set_min_profile(valid_profiles[idx_min]);
                block.a = Interval(valid_profiles[idx_min], valid_profiles[idx_else_1]);
                return true;
            }

        // Only happens due to numerical issues
        } else if (valid_profile_counter == 4) {
            // Find "identical" profiles
            if (std::abs(valid_profiles[0].t_sum.back() - valid_profiles[1].t_sum.back()) < 32 * std::numeric_limits<double>::epsilon() && valid_profiles[0].direction != valid_profiles[1].direction) {
                remove_profile<N>(valid_profiles, valid_profile_counter, 1);
            } else if (std::abs(valid_profiles[2].t_sum.back() - valid_profiles[3].t_sum.back()) < 256 * std::numeric_limits<double>::epsilon() && valid_profiles[2].direction != valid_profiles[3].direction) {
                remove_profile<N>(valid_profiles, valid_profile_counter, 3);
            } else if (std::abs(valid_profiles[0].t_sum.back() - valid_profiles[3].t_sum.back()) < 256 * std::numeric_limits<double>::epsilon() && valid_profiles[0].direction != valid_profiles[3].direction) {
                remove_profile<N>(valid_profiles, valid_profile_counter, 3);
            } else {
                return false;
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
        return (t < t_min) || (a && a->left < t && t < a->right) || (b && b->left < t && t < b->right);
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
