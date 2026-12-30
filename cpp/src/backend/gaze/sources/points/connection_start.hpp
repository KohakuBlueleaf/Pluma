// Where the connections of docs/gaze.md 7 start: the faces with demand, the points of their pieces, and what the way of
// a connection meets first.
#pragma once

#include <cstdint>
#include <vector>

#include "near_lamps.hpp"

namespace bolt::gaze {

    struct StartFace {
        const LitFace* lit = nullptr;
        const UnifiedCell* cell = nullptr;
        const Asset* asset = nullptr;
        Frame outward;  // world
    };
    StartFace start_face(World& world, const LitFace& lit);

    // A point of a piece.
    struct StartPoint {
        int piece = -1, face = -1;
        Real area = 0;  // of the piece
        Vec2 st;
        Vec3 local{}, x{};
    };
    // Evenly by area: a triangle of the piece's polygons by the number t, the point in it by u.
    StartPoint start_point(const StartFace& face, const LitPiece& piece, Real t, Vec2 u);

    // The segment that leaves the point along the unit direction d of the world, and the in-entry that takes what comes
    // along it.
    LineSegment leaving(const StartFace& face, const StartPoint& from, Vec3 d, Real length, Port* in);

    // Whether an entry of an asked face takes what comes through a cell in the field.
    bool in_the_field(const Region& region, const LitFace& face, Port in);

    // The cell whose region the way along d meets first; -1: none.
    int first_met(const World& world, const StartFace& face, Vec3 x, Vec3 d, std::uint64_t key);

}  // namespace bolt::gaze
