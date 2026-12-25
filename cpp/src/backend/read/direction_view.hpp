// The first regions that the lines of one lattice enter, by one raster at their common start (Carrier::
// raster_directions), made at the first line that asks and kept until the next lattice. The answer is the live
// search's own; a line that is not one of the lattice's, or was changed since, finds none.
#pragma once

#include <cmath>
#include <cstdint>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/query_counts.hpp"
#include "line_keys.hpp"

namespace bolt {

    class DirectionView {
    public:
        // The lattice of lines that leave cell `cell`; each is given its place in the view. `Packet` has a point, a
        // direction, a cell, a key and a `direction_sample`.
        template <class Packet> void prepare(int cell, std::vector<Packet>& lines) {
            if (lines.size() < 4) {
                return;
            }
            directions_.clear();
            projected_ = false;
            origin_ = lines.front().point;
            excluded_ = cell;
            for (auto& line : lines) {
                if (same(line.point, origin_)) {
                    line.direction_sample = static_cast<int>(directions_.size());
                    directions_.push_back({line.direction, mix64(line.key ^ line_keys::KEY_STEP), {}});
                }
            }
        }

        // Makes the raster now: copies of the view then share it.
        void project(const Carrier& carrier) {
            if (!projected_ && !directions_.empty()) {
                carrier.raster_directions(origin_, excluded_, directions_);
                projected_ = true;
            }
        }

        // The region the line of place `index` enters, or none known.
        template <class Packet> const CarrierHit* look_up(const Carrier& carrier, const Packet& p, int index) {
            if (index < 0 || static_cast<std::size_t>(index) >= directions_.size() || p.cell != excluded_ ||
                !same(p.point, origin_)) {
                return nullptr;
            }
            const auto& s = directions_[static_cast<std::size_t>(index)];
            if (s.key != p.key || !same(p.direction, s.direction)) {
                return nullptr;
            }
            project(carrier);
            if (auto* counts = query_counts()) {
                ++counts->direction_used;
            }
            return &s.hit;
        }

    private:
        static bool same(Vec3 a, Vec3 b) {
            for (int i = 0; i < 3; ++i) {
                if (a[i] != b[i] || std::signbit(a[i]) != std::signbit(b[i])) {
                    return false;
                }
            }
            return true;
        }

        std::vector<Carrier::DirectionSample> directions_;
        Vec3 origin_{};
        int excluded_ = -1;
        bool projected_ = false;
    };

}  // namespace bolt
