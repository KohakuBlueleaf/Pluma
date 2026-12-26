// The steps in which the shape of a cell's patches is made.
#pragma once

#include <map>
#include <string>
#include <vector>

#include "../../formula_patches.hpp"
#include "union_find.hpp"

namespace bolt::detail {

    class ShapeBuilder {
    public:
        ShapeBuilder(const Scene& scene, const std::vector<Piece>& pieces, const CellGeometry& geometry,
                     const CellEntries& entries, PatchShape* shape);

        // The fragments (shape_fragments.cpp): the lattice's planes; the surfaces in no face, cut by them; those lying
        // in a face, cut by its entry pieces.
        void find_planes();
        void cut_free_pieces();
        void cut_pieces_in_faces();
        // The patches (shape_patches.cpp): the fragments joined, the surfaces they are parts of, the slivers merged.
        void join_patches();
        void join_surfaces();
        void merge_slivers();
        // Their numbers (shape_extents.cpp): area, normal and frame; centroid, reach and hull; the support of the light
        // rows.
        void find_frames();
        void find_extents();
        void find_row_support();
        // The medium's boxes (shape_boxes.cpp).
        void find_boxes(long& probes);

    private:
        // The points of the region's regular sample in one cell of the lattice.
        struct BoxSamples {
            long count = 0;
            Vec3 sum{};
            std::vector<Vec3> points;
        };

        void cut_free_piece(std::size_t j);
        // Which patches a sliver has been merged into.
        UnionFind merged_slivers();
        void renumber(UnionFind& merged);
        // By patch the part of the faces' entry pieces that its own is in (-1: none).
        std::vector<int> parts_of_patches();
        void find_frame(Patch& p, const std::map<int, int>& plane_pieces) const;
        std::map<std::string, BoxSamples> sample_free_space(Vec3* spacing, long& probes) const;
        void add_box(const std::string& key, const BoxSamples& samples, Vec3 spacing);

        const Scene& scene_;
        const std::vector<Piece>& pieces_;
        const CellGeometry& geometry_;
        const CellEntries& entries_;
        PatchShape& shape_;
        Real tol_ = 0.0;  // the distance within which two planes are one
        // By fragment: its signs against all planes, and the side of the cube it looks through.
        std::vector<std::vector<char>> box_signs_;
        std::vector<int> looks_;
        const Real crease_cosine_;
        // The parts of the faces' entry pieces (pieces that share an edge within one part are
        // the assembly's neighbours), and the connected surfaces, by patch before the slivers are merged.
        UnionFind entry_parts_, surfaces_;
    };

}  // namespace bolt::detail
