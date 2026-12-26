// The lines that leave a formula cell's events and states, and the response they stand for.
#pragma once

#include <memory>
#include <optional>
#include <span>
#include <vector>

#include "../formula_state.hpp"
#include "wide_lobes.hpp"

namespace bolt::detail {

    class EventLines {
    public:
        // `lobe_kernel`, `lobe_kernels` and `whole_line` may be empty.
        EventLines(std::shared_ptr<const FormulaState> state, RayPart base, LobeKernelFn lobe_kernel,
                   LobeKernelsFn lobe_kernels, WholeLineFn whole_line);

        // The i-th line: a branch of the response as the kind gives it; the line after them draws
        // the density part, one of its lines by the first number, each by its share of what the event
        // answers. A collision's line is the phase function's draw.
        LineDraw line(const Handle& h, int i, Vec2 u) const;

        // FIELD IN, RAYS OUT: the i-th of n leaving lines of a private unknown (the cell's patches'
        // leaving states, a medium box's): lines of the state's own measure, the lattice rule of its
        // support and its law (formula_leaving.hpp), each with the weight 1 / n (the weights add to
        // what one unit of the state sends out, 1 a channel), and the handle with which `answer`
        // treats a LEAVE line from that place: for a box the collision there; for a patch the cell's
        // own event on the patch's piece (`surface_handle`), the piece's front met at its face for a
        // surface lying in a face, whose line then leaves AT ONCE through that face (the base cell's
        // answer to a LEAVE line from a piece in a face, when the direction looks out of the cell).
        // EVERY draw has a handle the base cell can answer, a draw of weight 0 included: a draw the
        // relation asks for is answered whatever its weight.
        LeavingDraw leaving(const Unknown& unknown, int i, int n, Vec2 u) const;

        // The segment's transmittance with the medium's: the part of the segment inside the region.
        Colour transmit(const LineSegment& segment) const;

        // THE KERNEL is the response of what has no ray slot: the contract's own sentence (what has no line is in
        // the kernel). At an event with the field form it is the WIDE part (`wide_response`: the base's field-law term
        // and every wide lobe), a handle with no field form and a collision keep the base's; and like every line of
        // the event it holds what the cell's content did to the line on its way there (`Handle::carried`, a medium's
        // passage; a collision's is 1), so that kernel + the sum of the slots' `line_kernel` is the whole continuous
        // response to the weight the line had when it was answered.
        KernelValue kernel(const Handle& h, const Toward& to) const;
        void kernels(const Handle& h, std::span<const Vec3> directions, std::span<Colour> values) const;
        // (A wide lobe is no function of the cosine alone.)
        bool by_cosine(const Handle& h, CosineResponse* out) const;

        // The density of the event's field-law line toward a direction (the read's gather asks it at an
        // integrating event): the kernel's value, as a weighted density, which is what the field-law line draws,
        // times what the line carried into the event. Known where every wide lobe of the event answers (a wide lobe
        // the law gives no continuous response for is another line whose density the kernel does not hold: the
        // read takes the cell's lines then).
        LawDensity density(const Handle& h, Vec3 w) const;

        // THE CONTINUOUS RESPONSE OF A RAY SLOT toward a point or a direction (`RayPart::line_kernel`, 5.1): the
        // back end connects such a lobe to a lamp itself. A slot is supported where it is one of the lattice's
        // slots of a NARROW lobe of the law (the lobe's response is continuous, its lines are fixed directions) or a
        // line of the base's own (a handle the field form was not made for); a branch (a mirror's or a smooth
        // interface's line, the straight pass), a medium's collision and the field-law line are not (nullopt, whatever
        // the direction). Each of the L = l_u^2 slots of a narrow lobe has its share of the ORIGINAL lobe's response,
        // value = carried x the lobe's response / L, and the lobe's own density (not divided by L: it is the density
        // of the continuous law, not of the fixed direction the slot's line has); the L slots add up to the lobe.
        // The base kind's own `line_kernel` answers the base's slots, which are not this cell's public slots (its are
        // numbered by its lattice): the cell never keeps the inherited one, it has its own or none.
        std::optional<KernelValue> line_kernel(const Handle& h, int i, const Toward& to) const;

    private:
        // The density lines of an event that go on by the narrow lobes' lattices.
        static std::vector<int> narrow_lines(const Handle& h, const LawSplit& split);
        LineDraw collision_line(const Handle& h, Vec2 u) const;
        LineDraw wide_line(const Handle& h, Vec2 u) const;
        // The response of a collision toward a direction or a point: the phase function times
        // the albedo (the kernel of the event a collision is).
        KernelValue collision_kernel(const Handle& h, const Toward& to) const;

        std::shared_ptr<const FormulaState> state_;
        RayPart base_;
        WideLobes wide_;
        LobeKernelFn lobe_kernel_;
        LobeKernelsFn lobe_kernels_;
        WholeLineFn whole_line_;
        // The medium's (none: 0).
        Colour albedo_;
        Real phase_g_;
        int l_u_;
    };

}  // namespace bolt::detail
