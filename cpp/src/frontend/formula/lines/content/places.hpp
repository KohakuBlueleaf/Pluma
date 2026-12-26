// The places of the ends of lines on their elements, for the first moments (Moment).
#pragma once

#include <vector>

#include "../cell_tables.hpp"

namespace bolt::detail::tables {

    // The places of the source ends on their elements, for the moments. An in-entry: the
    // place on its piece in the face's own scaled coordinates (s |eu|, t |ev|: lengths
    // along the face's two orthogonal axes, the frame the correction's widths and spacings
    // are in), relative to the piece's reference point (the mean of its vertices), and the
    // square coordinates of the direction the line travels inward, relative to the
    // square's centre; a leaving state: the place on its patch relative to its centroid
    // along its two axes.
    class Places {
    public:
        explicit Places(const TabledCell& cell);

        const Frame& face_frame(int face) const { return face_frame_[static_cast<std::size_t>(face)]; }
        // By piece: the area centroid of its polygons relative to the reference point, scaled
        // (the exact mean place of its lines).
        Vec2 piece_centroid(std::size_t piece) const { return piece_centroid_[piece]; }

        // The moment at a leaving state, the line leaving its place `point` along `away`: the
        // place relative to the support's centroid along the slots 0, 1 (a box: 0, 1, 2 of the
        // cell frame) and, for a state of a side or a box of squares, the direction's place in
        // its square relative to the square's centre along the slots 3, 4.
        Moment leave_moment(int leaving, Vec3 point, Vec3 away, Real w) const;
        // The moment of the segment's weight at the source end `e` placed at `point`, the line
        // travelling `inward` (into the cell, for an in-entry).
        Moment source_moment(const End& e, Vec3 point, Vec3 inward, Real w) const;
        // The moment at the source end that is the REVERSE of the destination end `b`.
        Moment reverse_moment(const End& b, Vec3 point, Vec3 travel, Real w) const;

    private:
        Moment in_moment(int in, Vec3 point, Vec3 inward, Real w) const;

        const TabledCell& cell_;
        std::vector<Frame> face_frame_;
        std::vector<Vec2> piece_ref_, piece_centroid_;
    };

}  // namespace bolt::detail::tables
