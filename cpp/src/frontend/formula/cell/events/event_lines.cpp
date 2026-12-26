#include "event_lines.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "../../operator/formula_leaving.hpp"
#include "bolt/material/medium.hpp"
#include "collision.hpp"
#include "surface_handle.hpp"

namespace bolt::detail {

    EventLines::EventLines(std::shared_ptr<const FormulaState> state, RayPart base, LobeKernelFn lobe_kernel,
                           LobeKernelsFn lobe_kernels, WholeLineFn whole_line)
        : state_(std::move(state)), base_(std::move(base)), wide_(base_, state_->lobe, lobe_kernel, whole_line),
          lobe_kernel_(std::move(lobe_kernel)), lobe_kernels_(std::move(lobe_kernels)),
          whole_line_(std::move(whole_line)), albedo_(state_->medium != nullptr ? state_->medium->albedo : Colour{}),
          phase_g_(state_->medium != nullptr ? state_->medium->g : Real(0.0)), l_u_(state_->counts.l_u) {
    }

    std::vector<int> EventLines::narrow_lines(const Handle& h, const LawSplit& split) {
        std::vector<int> narrow_ids;
        for (const int t : split.density) {
            if (WideLobes::narrow(h, t)) {
                narrow_ids.push_back(t);
            }
        }
        return narrow_ids;
    }

    LineDraw EventLines::line(const Handle& h, int i, Vec2 u) const {
        if (h.collision) {
            return collision_line(h, u);
        }
        const int n = h.lines;
        if (n < 0) {
            // The base's own line, carrying what the cell's content did to the line on the way.
            LineDraw d = base_.line(h, i, u);
            d.weight = h.carried * d.weight;
            return d;
        }
        const LawSplit split = split_law(base_, h, n);
        const int nb = static_cast<int>(split.branches.size());
        if (i < nb) {
            LineDraw d = base_.line(h, split.branches[static_cast<std::size_t>(i)], u);
            d.weight = h.carried * d.weight;
            return d;
        }
        // The lattice of a narrow lobe: the lines after the branches, each lattice draw with its
        // share 1 / l_u^2 of the lobe's weight.
        const std::vector<int> narrow_ids = narrow_lines(h, split);
        const int per = l_u_ * l_u_;
        const int in_lattice = static_cast<int>(narrow_ids.size()) * per;
        if (i < nb + in_lattice) {
            const int k = i - nb;
            const int t = narrow_ids[static_cast<std::size_t>(k / per)];
            // The stored weight of the lattice's draw: its lobe's budget over the lattice (the same
            // total as the table saw, whatever the shift), or the old estimate's share.
            LineDraw d = lattice_line(base_, wide_.serial(), state_->lobe ? &state_->lobe : nullptr, h, t, l_u_,
                                      h.shift, k % per);
            d.weight = h.carried * d.weight;
            return d;
        }
        return wide_line(h, u);
    }

    LineDraw EventLines::collision_line(const Handle& h, Vec2 u) const {
        const Vec3 along = collision_along(h);
        LineDraw d;
        d.origin = collision_point(h);
        d.direction = phase_direction(along, phase_g_, u);
        d.weight = albedo_;
        d.density = phase(dot(d.direction, along), phase_g_);
        return d;
    }

    // The line after them: the wide density part drawn as one line, one of its lines by the first number, which
    // goes on within it, so that of numbers laid evenly each line takes its share to within one.
    LineDraw EventLines::wide_line(const Handle& h, Vec2 u) const {
        const WideLines& wide = wide_.of(h);
        const std::size_t nd = wide.lines.size();
        if (nd == 0) {
            return LineDraw{};
        }
        std::size_t t = 0;
        Real before = 0, up_to = 0;
        for (std::size_t k = 0; k < nd && !(u.x < up_to); ++k) {
            if (wide.shares[k] > 0) {
                t = k;
                before = up_to;
                up_to += wide.shares[k];
            }
        }
        const Real share = wide.shares[t];
        constexpr Real BELOW_ONE = 1 - std::numeric_limits<Real>::epsilon() / 2;
        const Vec2 within{nd > 1 ? std::clamp((u.x - before) / share, Real(0), BELOW_ONE) : u.x, u.y};
        LineDraw d;
        if (!(t == 0 && wide.whole && whole_line_(h, within, &d))) {
            d = base_.line(h, wide.lines[t], within);
        }
        // (a draw the law gave no density for, a sample it failed to make, stays a draw of weight 0: its direction
        // is not a direction of the mixture)
        if (nd > 1 && d.density > 0.0) {
            // One wide lobe drawn by its share, then its own law: the direction's density is the MIXTURE's, the
            // mean of the wide lobes' densities there by their shares, and the weight is the whole wide response
            // over it, so that weight x density is the kernel's value (the kernel is what this line stands for).
            const WideResponse r = wide_.response(h, Toward{false, d.direction});
            if (r.complete) {
                d.density = r.k.density;
                d.weight = r.k.density > 0.0 ? (h.carried / r.k.density) * r.k.value : Colour{};
                return d;
            }
        }
        d.weight = (Real(1) / share) * (h.carried * d.weight);
        return d;
    }

    LeavingDraw EventLines::leaving(const Unknown& unknown, int i, int n, Vec2 u) const {
        LeavingDraw out;
        out.direction = {0.0, 0.0, 1.0};
        out.handle = collision_handle(out.origin, out.direction);
        if (!state_->patches || unknown.set.kind != SetKind::PRIVATE || unknown.set.index != 0 || unknown.index < 0 ||
            unknown.index >= state_->patches->leaving_count() || n < 1) {
            return out;
        }
        const LeavingPlace place = leaving_place(*state_->patches, state_->pieces, unknown.index, i, n, u);
        out.origin = place.origin;
        out.direction = place.direction;
        out.handle = collision_handle(place.origin, place.direction);
        if (!(place.weight > 0.0)) {
            return out;
        }
        if (!place.box) {
            Handle handle;
            if (!surface_handle(base_, state_->lines.geometry, state_->pieces[static_cast<std::size_t>(place.piece)],
                                place.piece, place.origin, place.normal, place.reach, &handle, out.geometry_probes)) {
                // No probe meets the piece (a hole of a partly covered surface at the place, an
                // occluder in front of it): the line has no event to leave.
                return out;
            }
            out.handle = handle;
        }
        out.weight = Colour{place.weight, place.weight, place.weight};
        return out;
    }

}  // namespace bolt::detail
