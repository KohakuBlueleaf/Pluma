// The triangles a cell lends (Ability::LENDS_TRIANGLES), and what they decide among themselves: which share an edge,
// where the triangle of a key stands, and which edges may be another cell's too. The latter is made at the first
// question and kept with them; every copy of the cell has the same.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <vector>

#include "bolt/geometry/box_tree.hpp"
#include "bolt/unified/geometry.hpp"

namespace bolt {

    // A triangle lent for visibility, in the cell's frame.
    struct LentTriangle {
        std::array<Vec3, 3> p;
        // Met from both sides (else only from the side its counter-clockwise normal
        // looks out of).
        bool two_sided = false;
        // The cell's key of it (the key of a Visibility record).
        std::uint64_t key = 0;
        // A PARTLY COVERED surface (docs/implementation/materials.md 13.5): a line that crosses it goes on
        // straight with the share 1 - cover, so the visibility along a segment is the product of
        // (1 - cover) over the surfaces it crosses. `cover` is the constant coverage (1: opaque); a
        // surface whose coverage is not one constant over the triangle (an alpha-tested one, a
        // textured alpha, one that does not pass straight) has `cover_varies`: a map cannot decide
        // it and the one line of the general path does.
        Real cover = 1.0;
        bool cover_varies = false;
    };

    struct LentMesh {
        // The neighbour across edge k of triangle t, from corner k to corner k + 1: the one triangle of the cell whose
        // edge has the same two corners (every coordinate equal) in the opposite direction (a consistently wound
        // surface); -1 where no triangle, or more than one, or one that runs the edge the same way, shares it.
        std::vector<std::array<int, 3>> neighbour;
        // The place of the triangle of a key.
        std::unordered_map<std::uint64_t, int> place;
        // The edges that lie in a face of the cell's region: no other can be an edge of another cell too, for regions
        // have disjoint interiors.
        struct Edge {
            int triangle = -1, edge = 0;
        };
        std::vector<Edge> rim;
        // The edges without a neighbour. In a copy of the cell elsewhere in the world rounding may bring two together
        // that differ here in their last digits (the seam of a ring).
        std::vector<Edge> loose;
        // The directed edges looked up (those that are not degenerate) and those that found their neighbour.
        long edges = 0, shared = 0;
    };

    class LentTriangles {
    public:
        LentTriangles() = default;
        // `origin`: that of the frame the corners were brought into from the world; their rounding goes by its size. A
        // cell that is another's copy elsewhere keeps it.
        explicit LentTriangles(Vec3 origin) { held_->origin = origin; }
        Vec3 origin() const { return held_->origin; }
        std::size_t size() const { return held_->triangles.size(); }
        bool empty() const { return held_->triangles.empty(); }
        const LentTriangle* begin() const { return held_->triangles.data(); }
        const LentTriangle* end() const { return held_->triangles.data() + held_->triangles.size(); }
        const LentTriangle& operator[](std::size_t t) const { return held_->triangles[t]; }
        // By whoever fills it, before it is copied or asked for its mesh.
        void push_back(const LentTriangle& triangle);

        // `region`: the cell's. `made`: set where this question made it. From any thread.
        const LentMesh& mesh(const CellGeometry& region, bool* made = nullptr) const;
        // A tree over the triangles' boxes, made at the first question. From any thread.
        const BoxTree& boxes() const;
        // The place of the triangle of a key, or -1; where the mesh has been asked for before.
        int place_of(std::uint64_t key) const {
            const auto found = held_->mesh.place.find(key);
            return found == held_->mesh.place.end() ? -1 : found->second;
        }

    private:
        struct Held {
            std::vector<LentTriangle> triangles;
            Vec3 origin{};
            std::once_flag once, boxed;
            LentMesh mesh;
            BoxTree boxes;
        };
        std::shared_ptr<Held> held_ = std::make_shared<Held>();
    };

}  // namespace bolt
