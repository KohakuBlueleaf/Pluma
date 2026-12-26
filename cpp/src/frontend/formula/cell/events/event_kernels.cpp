#include "event_lines.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/material/medium.hpp"
#include "collision.hpp"

namespace bolt::detail {

    namespace {

        // The region is a convex polyhedron of the geometry's faces.
        // The ends [lo, hi] of the part of the segment inside the region (hi <= lo: none).
        void chord_range(const CellGeometry& geometry, const LineSegment& s, Real* lo_out, Real* hi_out) {
            Real lo = 0.0, hi = s.length;
            for (const FaceGeometry& f : geometry.faces) {
                const Vec3 n = f.normal();
                const Real c = dot(n, s.origin - f.origin), v = dot(n, s.direction);
                if (v > 0.0) {
                    hi = std::min(hi, -c / v);
                } else if (v < 0.0) {
                    lo = std::max(lo, -c / v);
                } else if (c > 0.0) {
                    hi = lo;
                    break;
                }
            }
            *lo_out = lo;
            *hi_out = hi;
        }

    }  // namespace

    Colour EventLines::transmit(const LineSegment& segment) const {
        const Colour surfaces = base_.transmit(segment);
        // The optical length: the chord inside the region less what lies inside a closed solid that
        // transmits (the medium does not exist there: the tables' own rule along the same segment).
        Real lo = 0.0, hi = 0.0;
        chord_range(state_->lines.geometry, segment, &lo, &hi);
        Real optical = std::max<Real>(0.0, hi - lo);
        if (optical > 0.0) {
            std::vector<std::pair<Real, Real>> solids;
            state_->solid_intervals(segment.origin, segment.direction, segment.length, &solids);
            for (const auto& interval : solids) {
                optical -= std::max<Real>(0.0, std::min(hi, interval.second) - std::max(lo, interval.first));
            }
        }
        const Real t = std::exp(-state_->medium->extinction * std::max<Real>(0.0, optical));
        return t * surfaces;
    }

    KernelValue EventLines::collision_kernel(const Handle& h, const Toward& to) const {
        const Vec3 along = collision_along(h), point = collision_point(h);
        const Vec3 w = to.is_point ? normalize(to.where - point) : to.where;
        const Real p = phase(dot(along, w), phase_g_);
        KernelValue k;
        k.value = p * albedo_;
        k.density = p;
        k.leaving.origin = point;
        k.leaving.direction = w;
        if (to.is_point) {
            k.leaving.length = length(to.where - point);
        }
        RayExit exit;
        if (ray_exit(state_->lines.geometry, point, w, exit) && !(k.leaving.length < exit.distance)) {
            k.leaving.face = exit.face;
            k.leaving.st = exit.st;
        }
        return k;
    }

    KernelValue EventLines::kernel(const Handle& h, const Toward& to) const {
        KernelValue k = h.collision && state_->medium != nullptr ? collision_kernel(h, to)
                        : h.collision || h.lines <= 0            ? base_.kernel(h, to)
                                                                 : wide_.response(h, to).k;
        k.value = h.carried * k.value;
        return k;
    }

    bool EventLines::by_cosine(const Handle& h, CosineResponse* out) const {
        if (h.collision || !base_.by_cosine ||
            (h.lines > 0 && !(wide_.of(h).lines.size() == 1 && wide_.of(h).lines[0] == h.lines)) ||
            !base_.by_cosine(h, out)) {
            return false;
        }
        for (std::size_t k = 0; k < out->count; ++k) {
            out->factors[k] = h.carried * out->factors[k];
        }
        return true;
    }

    void EventLines::kernels(const Handle& h, std::span<const Vec3> directions, std::span<Colour> values) const {
        if (h.collision || !lobe_kernels_) {
            for (std::size_t k = 0; k < directions.size(); ++k) {
                values[k] = kernel(h, Toward{false, directions[k]}).value;
            }
            return;
        }
        lobe_kernels_(h, h.lines <= 0 ? nullptr : &wide_.of(h).lines, directions, values);
        for (Colour& value : values) {
            value = h.carried * value;
        }
    }

    LawDensity EventLines::density(const Handle& h, Vec3 w) const {
        LawDensity out;
        if (h.collision) {
            out.known = true;
            out.value = kernel(h, Toward{false, w}).value;
            return out;
        }
        if (h.lines >= 0) {
            const WideResponse r = wide_.response(h, Toward{false, w});
            if (!r.complete) {
                return out;
            }
            out.known = true;
            out.value = h.carried * r.k.value;
            return out;
        }
        out.known = true;
        out.value = h.carried * base_.kernel(h, Toward{false, w}).value;
        return out;
    }

    std::optional<KernelValue> EventLines::line_kernel(const Handle& h, int i, const Toward& to) const {
        if (h.collision || i < 0) {
            return std::nullopt;
        }
        int line = -1;
        Real share = 1.0;
        const int n = h.lines;
        if (n < 0) {
            // The base's own line i of the event, carrying what the cell's content did on the way.
            line = i;
        } else {
            const LawSplit split = split_law(base_, h, n);

            const int nb = static_cast<int>(split.branches.size());
            const int per = l_u_ * l_u_;
            const std::vector<int> narrow_ids = narrow_lines(h, split);
            const int k = i - nb;
            if (k < 0 || k >= static_cast<int>(narrow_ids.size()) * per) {
                return std::nullopt;
            }
            line = narrow_ids[static_cast<std::size_t>(k / per)];
            share = 1.0 / static_cast<Real>(per);
        }
        // The direction (a point's: from the event's own point, as `kernel` has it) and the segment's
        // convention are the base kernel's.
        KernelValue out = base_.kernel(h, to);
        const Vec3 w = to.is_point ? normalize(to.where - out.leaving.origin) : to.where;
        LobeKernel lobe;
        if (!lobe_kernel_(h, line, w, &lobe)) {
            return std::nullopt;
        }
        out.value = (h.carried * share) * lobe.value;
        out.density = lobe.density;
        return out;
    }

}  // namespace bolt::detail
