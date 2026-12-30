// What a formula cell looks an event up in, as flat arrays: its fragments and its patches with their numbering of the
// states (docs/implementation/cell_files.md), for another realisation of the same cell.
#pragma once

#include <cstddef>
#include <vector>

#include "bolt/core/colour.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/scene/types.hpp"
#include "bolt/unified/entries.hpp"
#include "bolt/unified/geometry.hpp"

namespace bolt {

    // Lists of lists are one after another: those of k are [first[k], first[k + 1]).
    struct FormulaContent {
        // The lattice's planes: a point x is above where dot(normal, x) >= offset.
        std::vector<Vec3> plane_normal;
        std::vector<Real> plane_offset;
        // By piece: the planes that cross it; its fragments.
        std::vector<int> crossing_first{0}, crossing, fragments_first{0}, piece_fragments;
        // By fragment: the piece; the patch of its front and of its back (-1: none); its centroid and normal; where its
        // signs begin (+1 above, -1 below, in the order of its piece's planes); its polygon in the cell's frame; of one
        // that lies in a face its polygon in the face's coordinates.
        std::vector<int> fragment_piece, fragment_front, fragment_back, signs_first{0}, corner_first{0},
            in_face_first{0};
        std::vector<Vec3> fragment_centroid, fragment_normal, corners;
        std::vector<signed char> signs;
        std::vector<Vec2> in_face;
        // By patch.
        struct Patch {
            int side = 1, material = 0, face = -1, leaving_first = 0, arriving_first = 0;
            bool uniform = false;
            Real area = 0.0;
            Frame frame;
            Vec3 centroid{};
            Colour albedo{};
        };
        std::vector<Patch> patches;
        // By patch: the patches that a beam on it is shared among; its fragments.
        std::vector<int> support_first{0}, support, parts_first{0}, parts;
    };

    // Of a region with these pieces (own_scene) cut by these entries, `origin` its frame's place. Throws
    // std::invalid_argument for a region that a medium fills.
    FormulaContent formula_content(const Scene& scene, int region, const std::vector<Piece>& pieces, Vec3 origin,
                                   const CellGeometry& geometry, const CellEntries& entries);

}  // namespace bolt
