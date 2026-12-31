// Where the sky stands open to a cell, by what a solve found of it, for the read's own draws of a broad source
// (docs/implementation/solve.md 6.6). The read owns this form; whoever solved fills it.
#pragma once

#include <array>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

#include "bolt/backend/assembly/assembled.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/unified/locate.hpp"

namespace bolt::front {

    class SkySeen {
    public:
        // Lines that leave a cell by one of its pieces and meet no region on their way out: their direction in the
        // world, and their measure (area times projected solid angle, in the cell's own lengths).
        struct Open {
            int piece = -1;
            Vec3 direction{};
            Real measure = 0;
        };
        // What stands open to a cell, asked once, at the first event there.
        using Asked = std::function<std::vector<Open>(int cell)>;

        // `rows`: of the grid of the sky's parts, as fine as the directions `asked` tells apart. The carrier and the
        // entries must outlive it.
        SkySeen(const Carrier& carrier, const std::vector<CellEntries>& entries, int rows, Asked asked);

        // Whether source cell `s` has parts to choose from.
        bool of_source(int s) const { return s >= 0 && s == source_; }
        const BroadParts& parts() const { return parts_; }

        // The chances of the parts, and their sums by row; `cosine`: room for the work.
        struct Chances {
            std::vector<Real> part, row, cosine;
            Real open = 0;  // the share of an open sky's light that is said to come
        };
        // For an event of cell e at the world point x: by the light that comes from a part, as far as it was found to
        // stand open where the way there leaves the cell, times the cosine to `normal` (length 0: from every side
        // alike); and by the part's own share. The first has half of the draws where next to nothing stands open and
        // none where everything does. False, and nothing given, where no part was seen, and in a cell so open that not
        // one of the `draws` would go by it.
        bool chances(int e, Vec3 x, Vec3 normal, int draws, Chances* out) const;
        // The share of the draws that go by what was seen, where `open` of the sky's light is said to come.
        static Real by_seen(Real open);
        // A draw by those chances.
        SourceToward toward(const Source& source, Vec3 x, Vec2 u, const Chances& chances) const;

        // What `chances` looks up at the places of a cell: its lattice, and by place the parts and what comes from
        // each. Not told of a cell none of whose draws would go by it.
        struct Told {
            int cell = -1;
            Vec3 lo{};
            std::array<int, 3> count{};
            std::array<Real, 3> per_length{};
            Real least_open = 1;
            std::vector<std::vector<std::pair<int, Real>>> light;
        };
        Told told(int e) const;

    private:
        struct Direction {
            int part = -1;
            Vec3 d{};  // its middle, in the cell's frame
        };
        struct Plane {
            Vec3 normal{};
            Real offset = 0;
        };
        // What comes at a place if a surface there looked at all of it: by part, the open share times the part's own.
        struct Place {
            std::once_flag once;
            std::vector<std::pair<int, Real>> light;
        };
        struct Cell {
            std::unique_ptr<const EntryLocator> locator;
            // The parts that some piece sees, and by piece, helped by those that touch it, the share of each that is
            // open, by the number of the part.
            std::vector<Direction> any;
            std::vector<std::vector<std::pair<int, Real>>> open;
            std::vector<Plane> planes;  // by face
            // The places, on a lattice over the region's box, each made at the first event there.
            Vec3 lo{};
            std::array<int, 3> count{};
            std::array<Real, 3> per_length{};
            mutable std::vector<Place> places;
            Real least_open = 1;  // over its pieces, the share of the sky's light that comes
        };
        const Cell& cell(int e) const;
        const std::vector<std::pair<int, Real>>& open_at(int e, const Cell& seen, Vec3 from) const;

        const Carrier& carrier_;
        const std::vector<CellEntries>& entries_;
        Asked asked_;
        int source_ = -1;
        BroadParts parts_;
        std::vector<Vec3> middle_;  // in the world
        std::vector<std::vector<int>> touching_;
        Real edge_ = 0;  // the sine of the angle from a part's middle to its corner
        mutable std::vector<std::once_flag> once_;
        mutable std::vector<Cell> cells_;
    };

}  // namespace bolt::front
