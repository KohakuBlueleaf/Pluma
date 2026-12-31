#include "line_walk.hpp"

#include <algorithm>

namespace bolt::detail::tables {

    namespace {

        bool in_footprint(const FaceGeometry& face, Vec2 st) {
            for (const Polygon& poly : face.footprint) {
                if (holds_half_open(poly, st)) {
                    return true;
                }
            }
            return false;
        }

    }  // namespace

    int LineWalk::through_piece(const RayExit& exit, Vec3 d) const {
        bool leaves_by = false;
        const int o = locator_.find(exit.face, exit.st, d, &leaves_by);
        if (o < 0 || !leaves_by) {
            return -1;
        }
        const int j = cell_.patches.in_face_piece(cell_.entries.out_ref[static_cast<std::size_t>(o)].piece, exit.st);
        return j >= 0 && cell_.pieces[static_cast<std::size_t>(j)].two_sided &&
                       cell_.pieces[static_cast<std::size_t>(j)].face == exit.face
                   ? j
                   : -1;
    }

    Real LineWalk::gap_weight(Collector& c, const StartedLine& line, const Stand& at, const End& end) const {
        const Real q_origin = 1.0 / line.nominal;
        const int from = at.previous_is_origin ? -1 : elements_.element_of(at.previous), to = elements_.element_of(end);
        const Real sum = q_origin + elements_.density(from) + elements_.density(to);
        c.gap = static_cast<int>(c.gaps.size());
        c.gaps.push_back({q_origin, from, to, sum});
        if (cell_.noting) {
            c.line_of_gap.push_back(c.lines - 1);
        }
        return 1.0 / sum;
    }

    void LineWalk::begin_solids(Stand& at, const std::vector<Crossing>& crossings) const {
        for (const Crossing& cr : crossings) {
            const int mesh = cell_.pieces[static_cast<std::size_t>(cr.piece)].mesh;
            if (mesh >= 0 && content_.opaque.at(mesh) == 0 && at.inside_solid.find(mesh) == at.inside_solid.end()) {
                at.inside_solid[mesh] = cr.front_first ? 0 : 1;
                at.solid += cr.front_first ? 0 : 1;
            }
        }
    }

    void LineWalk::along(Collector& c, const StartedLine& line, const std::vector<Crossing>& crossings) const {
        Stand at{line.start, line.q, line.piece, line.side, line.patch};
        begin_solids(at, crossings);
        for (const Crossing& cr : crossings) {
            const bool at_entry = cr.t == 0.0 && line.start_patch >= 0 && &cr == &crossings.front();
            if (!cross(c, line, cr, at_entry, at)) {
                return;
            }
        }
        if (line.leaves && at.depth == 0) {
            leave(c, line, crossings, at);
        } else if (at.depth == 0) {
            // A line that meets no face (a convex region has none but by rounding): what
            // is left of its weight travels to nothing, the sink.
            const Real w = gap_weight(c, line, at, End{Kind::SINK, 0});
            c.open_ends += 1;
            c.open_weight += w;
            gaps_.add(c, at.previous, End{Kind::SINK, 0}, w,
                      Ends{at.previous_point, at.previous_point, line.d, true, false});
        } else {
            // A line that ends inside opaque matter (a closed mesh clipped by a face of the
            // cell): the rest of its weight lies in the matter, which is no state; the gaps
            // before it were booked as they were met, and the weight of this end is named.
            c.matter_ends += 1;
            c.matter_weight += line.nominal;
        }
    }

    bool LineWalk::cross(Collector& c, const StartedLine& line, const Crossing& cr, bool at_entry, Stand& at) const {
        const Piece& met = cell_.pieces[static_cast<std::size_t>(cr.piece)];
        const Vec3 point = cr.t > 0.0 ? line.q + cr.t * line.d : line.q;
        const int near_side = cr.front_first ? 1 : -1, far_side = -near_side;
        const int patch_near = at_entry ? line.start_patch : cell_.patches.find(cr.piece, near_side, point, -1);
        const int patch_far = at_entry ? -1 : cell_.patches.find(cr.piece, far_side, point, -1);
        // A partly covered surface: the crossing is there only where the
        // surface is (the kind's own answer at the point).
        Answer known;
        bool have_known = false;
        const bool non_uniform = patch_near >= 0 && !cell_.patches.patch(patch_near).uniform;
        if (content_.partial[static_cast<std::size_t>(cr.piece)] || non_uniform) {
            have_known = arrivals_.event_at(c, cr.piece, point, at.previous_point, line.d,
                                            at.previous.kind == Kind::IN ? line.entering_line : nullptr,
                                            at.previous.kind == Kind::LEAVE ? at.previous_piece : -1, &known);
            if (!have_known && content_.partial[static_cast<std::size_t>(cr.piece)]) {
                return true;  // a hole: no crossing
            }
        }
        c.crossings += 1;
        End near_end{Kind::SINK, 0};
        if (patch_near >= 0) {
            const int s = cell_.patches.arriving_state(patch_near, -1.0 * line.d);
            if (s >= 0) {
                near_end = {Kind::ARRIVE, s};
            } else {
                c.unplaced += 1;
            }
        }
        End far_end{Kind::SINK, 0};
        if (patch_far >= 0) {
            const int s = cell_.patches.leaving_state(patch_far, line.d);
            if (s >= 0) {
                far_end = {Kind::LEAVE, s};
            } else {
                c.unplaced += 1;
            }
        }
        const bool matter = met.mesh >= 0 && content_.opaque.at(met.mesh) != 0;
        if (at.depth == 0) {
            book_gap(c, line, {cr, point, near_side, patch_near, near_end, have_known ? &known : nullptr}, at);
        }
        if (matter) {
            int& n = at.inside[met.mesh];
            const int before = n;
            n = cr.front_first ? n + 1 : std::max(0, n - 1);
            at.depth += n - before;
        } else if (met.mesh >= 0) {
            // A crossing of a closed solid that transmits: the medium of the region is
            // absent inside it (only a transmission through the surface changes it: the
            // line goes straight through; a reflection is another line).
            int& n = at.inside_solid[met.mesh];
            const int before = n;
            n = cr.front_first ? n + 1 : std::max(0, n - 1);
            at.solid += n - before;
        }
        if (at_entry) {
            // AN ENTRY'S LINE ENDS AT THE SURFACE LYING IN ITS FACE. What the surface does to the light
            // that enters (the event just booked) is the law's; the light goes on from the surface's BACK,
            // whose states have lines of their own (elements.hpp), so that every segment from the
            // back into the cell is found by the families of its two ends. The entry's straight
            // continuation would find the same segments a third time, a producer the densities of the other
            // two do not count: booked as a gap from the sink, it takes the share of the state it reaches
            // (the reverse of its gap) from the state's transfers. The same rule is in `leave`: the reverse of a
            // line that leaves through a surface lying in its exit face is the entry's own line at that
            // surface, which the entry's lines book.
            return false;
        }
        at.previous = far_end;
        at.previous_is_origin = false;
        at.previous_point = point;
        at.previous_piece = cr.piece;
        at.previous_side = far_side;
        at.previous_patch = patch_far;
        return true;
    }

    void LineWalk::book_gap(Collector& c, const StartedLine& line, const Met& met, const Stand& at) const {
        const Real w = gap_weight(c, line, at, met.near_end);
        const Real gap_length = length(met.point - at.previous_point);
        std::vector<PatchSet::BoxPiece> crossed;
        const bool in_solid = at.solid > 0;
        gaps_.add_flights(c, at.previous, met.near_end, w, at.previous_point, line.d, gap_length, &crossed, in_solid);
        // What arrives at a state is the line's whole weight: the part that passed
        // (from the state that began the gap, an in-entry's or a leaving state's)
        // and the part the boxes collided, which arrives as the boxes' flights to
        // the state (their pairs of (VOL), along the line's own direction: a box's
        // leaving state of that direction), summed (collided_share). The part that
        // comes from the sink is only the collided one.
        const Real through = in_solid ? Real(1.0) : gaps_.passed(gap_length);
        const Real flights = gaps_.collided_share(crossed, gap_length, true);
        const Real returns = gaps_.collided_share(crossed, gap_length, false);
        const bool from_real = at.previous.kind == Kind::IN || at.previous.kind == Kind::LEAVE;
        if (met.near_end.kind == Kind::ARRIVE) {
            if (from_real) {
                arrivals_.add(c,
                              {met.near_end.index, met.patch_near, met.crossing.piece, met.near_side, met.point, line.d,
                               at.previous_point, w * through,
                               at.previous.kind == Kind::IN ? line.entering_line : nullptr, met.known,
                               at.previous.kind == Kind::IN, at.previous.kind == Kind::LEAVE ? at.previous_piece : -1});
            }
            if (flights > 0.0) {
                arrivals_.add(c, {met.near_end.index, met.patch_near, met.crossing.piece, met.near_side, met.point,
                                  line.d, at.previous_point, w * flights,
                                  at.previous.kind == Kind::IN ? line.entering_line : nullptr, met.known, false,
                                  at.previous.kind == Kind::LEAVE ? at.previous_piece : -1});
            }
        }
        if (at.previous.kind == Kind::LEAVE) {
            if (met.near_end.kind == Kind::ARRIVE) {
                // (the reversed line leaves the surface the line met: the piece it crossed)
                arrivals_.add(c, {cell_.patches.arriving_of(at.previous.index), at.previous_patch, at.previous_piece,
                                  at.previous_side, at.previous_point, -1.0 * line.d, met.point, w * through, nullptr,
                                  nullptr, false, met.crossing.piece});
            }
            if (returns > 0.0) {
                arrivals_.add(c, {cell_.patches.arriving_of(at.previous.index), at.previous_patch, at.previous_piece,
                                  at.previous_side, at.previous_point, -1.0 * line.d, met.point, w * returns, nullptr,
                                  nullptr, false, met.crossing.piece});
            }
        }
    }

    void LineWalk::leave(Collector& c, const StartedLine& line, const std::vector<Crossing>& crossings,
                         const Stand& at) const {
        const FaceGeometry& out_face = cell_.geometry.faces[static_cast<std::size_t>(line.exit.face)];
        End end{Kind::SINK, 0};
        // (a two-sided surface lying in the face was crossed as the last crossing: the line passes it)
        const bool crossed_surface =
            !crossings.empty() && crossings.back().t == line.exit.distance &&
            cell_.pieces[static_cast<std::size_t>(crossings.back().piece)].face == line.exit.face &&
            cell_.pieces[static_cast<std::size_t>(crossings.back().piece)].two_sided;
        bool held = crossed_surface ? false : in_footprint(out_face, line.exit.st);
        if (held && content_.face_partial[static_cast<std::size_t>(line.exit.face)]) {
            // A hole lets the line out: the kind's own answer from the
            // middle of the gap says whether it leaves there.
            Discard discard;
            Line probe;
            probe.start = Line::Start::INSIDE;
            probe.origin = 0.5 * (at.previous_point + line.exit.point);
            probe.direction = line.d;
            probe.weight = {1.0, 1.0, 1.0};
            ++c.probes;
            const Answer through = cell_.lines.rays.answer(probe, discard);
            held = !(through.kind == Answer::Kind::PASS && through.face == line.exit.face);
        }
        if (!held) {
            const int out = locator_.find(line.exit.face, line.exit.st, line.d);
            if (out >= 0) {
                end = {Kind::OUT, out};
            } else {
                c.unplaced += 1;
            }
        }
        const Real w = gap_weight(c, line, at, end);
        const Real gap_length = length(line.exit.point - at.previous_point);
        std::vector<PatchSet::BoxPiece> crossed;
        const bool in_solid = at.solid > 0;
        gaps_.add_flights(c, at.previous, end, w, at.previous_point, line.d, gap_length, &crossed, in_solid);
        if (at.previous.kind == Kind::LEAVE) {
            const Real through = in_solid ? Real(1.0) : gaps_.passed(gap_length);
            const Real returns = gaps_.collided_share(crossed, gap_length, false);
            // (the reverse of a line that leaves through a face is a line that ENTERS through it)
            Line reversed;
            reversed.start = Line::Start::ENTER;
            reversed.face = line.exit.face;
            reversed.st = line.exit.st;
            reversed.direction = -1.0 * line.d;
            if (end.kind == Kind::OUT && !crossed_surface) {
                arrivals_.add(c, {cell_.patches.arriving_of(at.previous.index), at.previous_patch, at.previous_piece,
                                  at.previous_side, at.previous_point, -1.0 * line.d, line.exit.point, w * through,
                                  &reversed, nullptr, true, -1});
            }
            if (returns > 0.0) {
                arrivals_.add(c, {cell_.patches.arriving_of(at.previous.index), at.previous_patch, at.previous_piece,
                                  at.previous_side, at.previous_point, -1.0 * line.d, line.exit.point, w * returns,
                                  &reversed, nullptr, false, -1});
            }
        }
    }

}  // namespace bolt::detail::tables
