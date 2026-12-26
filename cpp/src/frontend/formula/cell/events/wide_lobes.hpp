// The part of an event's response that the field holds: its wide lobes, drawn as one line.
#pragma once

#include <cstdint>
#include <vector>

#include "../../law/formula_law.hpp"
#include "bolt/frontend/common/lobe_kernel.hpp"
#include "bolt/frontend/common/whole_line.hpp"

namespace bolt::detail {

    // THE WIDE PART OF AN EVENT'S RESPONSE toward a direction or a point: what the cell's field-law line stands
    // for (the line `lines` of the answer, drawn below). The event's density lobes are narrow (a lattice of public
    // slots, answered by `line_kernel`) or wide (the field's; the field-law line draws one of them by the first
    // number, each by its share); the field-law term of the base's kernel (the diffuse term) is the law's line n,
    // which is wide whatever the material. `k.value` is the sum of the wide lobes' responses (cosine, coverage,
    // coat and volume each once: the base's kernel for the line n, the law's own lobe response `lobe_kernel` for
    // each other wide lobe) and `k.density` the density with which that line draws the direction: the mean of the
    // wide lobes' own densities by their shares. With the line n alone wide (nd = 1: a Lambert, a mirror, a glass,
    // a rough surface whose lobes are all narrow) it is the base's result untouched. `complete` is false where a
    // wide lobe has no continuous response the law can give (nothing is then claimed whole). The narrow lobes are
    // NOT in it: the width decision is the bit `h.narrow`, read here and by `line_kernel` and `line` alike.
    struct WideResponse {
        KernelValue k;
        int lobes = 1;
        bool complete = true;
    };

    // `shares`: the chance of each of the lines, in proportion to its budget. Where the base draws its reflections
    // and its diffuse base as one law (`whole_line`), the first line stands for both and the field-law line is
    // drawn by it alone. Of lines whose budgets or responses nobody gives each has the same.
    struct WideLines {
        std::vector<int> lines;
        std::vector<Real> shares;
        bool whole = false;
    };

    class WideLobes {
    public:
        WideLobes(RayPart base, LobeBudgetFn lobe, LobeKernelFn lobe_kernel, WholeLineFn whole_line);

        // Whether the density line `t` of an event is narrow.
        static bool narrow(const Handle& h, int t) {
            return t < 32 && ((h.narrow >> static_cast<unsigned>(t)) & 1u) != 0;
        }
        // THE SET OF AN EVENT, made once for an event and read by every later question about it: a memo of one entry
        // per thread, as the base cell keeps the event's state (triangle_region.cpp). The set is fixed by what is in
        // the key and by nothing else: the cell (a serial that no other cell of the process has), the handle's words,
        // its count of lines and its narrow bits, and the numerics that the law's draws read.
        const WideLines& of(const Handle& h) const;
        WideResponse response(const Handle& h, const Toward& to) const;

        // A number no other cell of the process has.
        std::uint64_t serial() const { return serial_; }

    private:
        // The lines the field-law line draws: the density lobes with no narrow bit. The field-law line n is one of them
        // unless it stands for nothing (a law whose line n has the budget 0 in every channel: a mirror's, a glass's,
        // the frosted dielectric's, a pure metal's) while another wide lobe is there: it would take its share of the
        // draws at weight 0, and its own density (the cosine law) is not one the base's kernel gives for such a law, so
        // the mixture would not be the density the line draws with. With the line n alone the event is as it was.
        std::vector<int> lines_of(const Handle& h, int n, const std::vector<int>& density) const;
        void set_shares(const Handle& h, int n, WideLines* wide) const;

        RayPart base_;
        LobeBudgetFn lobe_;
        LobeKernelFn lobe_kernel_;
        WholeLineFn whole_line_;
        std::uint64_t serial_;
    };

}  // namespace bolt::detail
