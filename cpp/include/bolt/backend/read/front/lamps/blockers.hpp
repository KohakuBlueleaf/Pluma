// What stands between places of the world, by proof and by no line (docs/implementation/readers.md 7.1, "What
// neighbours know of a lamp"): whether anything has a part in a shaft, and whether the surfaces of one plane stop every
// line.
#pragma once

#include <span>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/front/lamps/shaft.hpp"
#include "bolt/geometry/box_tree.hpp"

namespace bolt::front {

    class Blockers {
    public:
        // The carrier must outlive it.
        explicit Blockers(const Carrier& carrier);

        // How far coordinates of that size are from the places they stand for, by their rounding.
        static Real touch(std::span<const Vec3> points);

        // Whether nothing in the world has a part inside; false too where a cell that meets it does not say.
        bool clear(const Shaft& shaft) const;

        // HIDDEN: every line from the hull of `from` to that of `to` is stopped by the surfaces of one plane. STOPPED:
        // that is not so, but the line between their middles is. OPEN: not even that.
        enum class Between { OPEN, STOPPED, HIDDEN };
        Between between(std::span<const Vec3> from, std::span<const Vec3> to) const { return ask(from, to, false); }
        // The same toward the convex cone of the directions `far`, without end.
        Between toward(std::span<const Vec3> from, std::span<const Vec3> far) const { return ask(from, far, true); }
        // `touch` of everything that is in the world.
        Real touch_of_all() const { return touch_; }

    private:
        // A cell with something in it. `told`: its lent triangles are all that weakens a line.
        struct Content {
            const UnifiedCell* cell = nullptr;
            bool told = false;
            std::vector<Vec3> corners;  // of its region
        };
        // A plane, from the side of `from`, and the size of the coordinates' rounding.
        struct Plane {
            Vec3 point{}, normal{};
        };
        // Gives `take` the corners in the world and the normal of each triangle that stops every line that comes to it
        // from the side of `from`, among those whose boxes `meets` (the placement, the box in the cell's frame).
        template <class Reaches, class Meets, class Take>
        bool opaque(const Reaches& reaches, const Meets& meets, Vec3 from, const Take& take) const;
        // `far`: `to` are directions.
        Between ask(std::span<const Vec3> from, std::span<const Vec3> to, bool far) const;
        bool covered(const Plane& plane, std::span<const Vec3> from, std::span<const Vec3> to, bool far,
                     Real touch) const;

        std::vector<Content> contents_;
        BoxTree tree_;
        Real touch_ = 0;
    };

}  // namespace bolt::front
