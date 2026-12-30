#include "shining_sides.hpp"

#include <algorithm>

#include "bolt/geometry/polygon.hpp"

namespace bolt::gaze {

    std::vector<ShiningSide> shining_sides(const UnifiedCell& lamp, const Asset& asset) {
        // By face: the box, in its own coordinates, of the pieces that send light, and what these send.
        struct Shining {
            Vec2 lo{}, hi{};
            Real flux = 0;
        };
        std::vector<Shining> of_face(lamp.geometry.faces.size());
        for (std::size_t p = 0; p < asset.entries.pieces.size(); ++p) {
            const EntryPiece& piece = asset.entries.pieces[p];
            const EntryGroup& group = asset.entries.out_group[p];
            Colour flux{};
            Real measure = 0;
            for (int j = group.first; j < group.first + group.count; ++j) {
                flux = flux + asset.emitted_out[static_cast<std::size_t>(j)];
                measure += asset.entries.out_measure[static_cast<std::size_t>(j)];
            }
            const Real largest = std::max({flux.x, flux.y, flux.z});
            if (!(largest > 0)) {
                continue;
            }
            Shining& of = of_face[static_cast<std::size_t>(piece.face)];
            for (const Polygon& polygon : piece.polygons) {
                for (const Vec2& st : polygon) {
                    const bool first = !(of.flux > 0) && &st == &piece.polygons.front().front();
                    of.lo = first ? st : Vec2{std::min(of.lo.x, st.x), std::min(of.lo.y, st.y)};
                    of.hi = first ? st : Vec2{std::max(of.hi.x, st.x), std::max(of.hi.y, st.y)};
                }
            }
            of.flux += largest / measure * piece.area;
        }
        std::vector<ShiningSide> sides;
        for (std::size_t f = 0; f < of_face.size(); ++f) {
            const FaceGeometry& face = lamp.geometry.faces[f];
            const Shining& of = of_face[f];
            if (asset.emits_by_lines) {
                sides.push_back({static_cast<int>(f), face.polygon, 1});
            } else if (of.flux > 0) {
                Polygon part = clip_by_convex(face.polygon, {of.lo, {of.hi.x, of.lo.y}, of.hi, {of.lo.x, of.hi.y}});
                const Real size = area(part) * face.scale();
                sides.push_back({static_cast<int>(f), std::move(part), of.flux / size});
            }
        }
        return sides;
    }

}  // namespace bolt::gaze
