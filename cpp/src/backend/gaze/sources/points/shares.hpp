// Parts of a whole drawn by their shares, and sums of many colours without loss: what the connections of docs/gaze.md 7
// have in common. Header only.
#pragma once

#include <algorithm>
#include <vector>

#include "bolt/core/sum.hpp"
#include "bolt/core/vec.hpp"

namespace bolt::gaze {

    // Parts with a share each, one of them drawn by a number.
    class Shares {
    public:
        void add(int part, Real share) {
            if (share > 0) {
                parts_.push_back(part);
                up_to_.push_back(whole() + share);
            }
        }
        Real whole() const { return up_to_.empty() ? Real(0) : up_to_.back(); }
        void clear() {
            parts_.clear();
            up_to_.clear();
        }
        // The part that holds the share u of the whole, its probability, and where in it u lies, from 0 to 1.
        int at(Real u, Real* probability, Real* within) const {
            const auto found = std::upper_bound(up_to_.begin(), up_to_.end(), u * whole());
            const auto k = std::min(static_cast<std::size_t>(found - up_to_.begin()), up_to_.size() - 1);
            const Real before = k > 0 ? up_to_[k - 1] : Real(0), own = up_to_[k] - before;
            *probability = own / whole();
            *within = std::clamp((u * whole() - before) / own, Real(0), Real(1));
            return parts_[k];
        }

    private:
        std::vector<int> parts_;
        std::vector<Real> up_to_;
    };

    // A sum of many colours, without loss.
    struct ColourSum {
        CompensatedSum x, y, z;
        void add(Colour c) {
            x.add(c.x);
            y.add(c.y);
            z.add(c.z);
        }
        void add(const ColourSum& s) {
            x.add(s.x);
            y.add(s.y);
            z.add(s.z);
        }
        Colour value() const { return {x.value(), y.value(), z.value()}; }
    };

}  // namespace bolt::gaze
