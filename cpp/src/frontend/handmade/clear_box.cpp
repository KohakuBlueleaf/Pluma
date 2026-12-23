#include "bolt/frontend/handmade/clear_box.hpp"

#include <memory>
#include <stdexcept>

#include "box_cell.hpp"

namespace bolt {

    using namespace detail;

    HandmadeCell clear_box(Vec3 half, int n, int K, Colour tint, Real open) {
        if (!(open > 0.0 && open <= 1.0)) {
            throw std::invalid_argument("clear box: the open share is above 0 and at most 1");
        }
        std::shared_ptr<const Box> box;
        HandmadeCell h = shell(half, n, K, -1, &box);
        h.cell.declaration.content = content_id(10, *box, tint, open);
        h.cell.declaration.gives = Gives::RAYS_ONLY;
        h.cell.declaration.premise = "the response has no smooth part: a line goes straight on or ends";
        h.cell.rays.answer = [box, tint, open](const Line& line, Receiver&) {
            if (line.start == Line::Start::LEAVE) {
                return ended(0.0);
            }
            const bool through = open >= 1.0 || keyed_uniform(line.key, 0, 0, PURPOSE_FLIGHT) < open;
            Answer a =
                through ? box_pass(*box, line_origin(*box, line), line.direction, line.weight * tint) : ended(0.0);
            a.drawn = open < 1.0;
            return a;
        };
        h.cell.rays.transmit = [box, tint, open](const LineSegment& s) {
            return crosses_body(*box, s) ? open * tint : Colour{1.0, 1.0, 1.0};
        };
        return h;
    }

}  // namespace bolt
