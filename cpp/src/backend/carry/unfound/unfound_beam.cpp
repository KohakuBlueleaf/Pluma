#include "bolt/backend/carry/unfound/unfound_beam.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

#include "bolt/core/numerics.hpp"

namespace bolt {

    namespace {

        // The rows an answer writes, and the light that arrived with them, in their order.
        class Rows : public Receiver {
        public:
            struct Item {
                Unknown unknown;
                Colour weight{};
                bool incident = false;
            };
            void add(const Unknown& u, Colour w) override { items.push_back({u, w, false}); }
            void add_incident(const Unknown& u, Colour w) override { items.push_back({u, w, true}); }
            std::vector<Item> items;
        };

        // What arrives at the patches of a side held by direction squares, by the place it comes from.
        void arrive(const UnifiedCell& c, int i, const Line& line, const Answer& a, const ArrivalPlace& place,
                    Colour flux, UnfoundDeposits* out) {
            const Vec3 x = c.placement.to_world(a.point);
            const Real cosine = std::abs(dot(line.direction, a.visibility.geometric_normal));
            if (a.patch < 0 || !c.rays.patches || !(cosine > 0.0)) {
                return;
            }
            // How it is seen from here, and the inverse of the distance it comes from.
            const ArrivalPlace here = place.bent ? place.seen_from(x) : place;
            Real near = 0.0;
            if (here.bent) {
                for (const Vec3& by : here.turn) {
                    near = std::max(near, length(by));
                }
            } else if (!here.far) {
                near = Real(1.0) / length(here.from - x);
            }
            const ArrivalPlace plain{-1.0 * c.placement.to_world_direction(line.direction), true, false, {}, {}};
            const bool seen = place.spread(x) > 0.0;
            for (const PatchShare& s : c.rays.patches(line, a)) {
                if (!(s.area > 0.0)) {
                    continue;
                }
                // What comes from no farther than a few times the patch's size differs over it beyond first order, and
                // its falloff cannot be carried over it: it is kept as the direction it has here.
                const bool holds = seen && near * std::sqrt(s.area) <= numerics().unfound_near;
                out->arrivals.push_back({i, s.patch, holds ? here : plain, x, (s.share / (s.area * cosine)) * flux});
            }
        }

        // One line asked of the cell for the rows of its event, and for its patches. False: it met no event.
        bool lay(const UnifiedCell& c, int i, const std::vector<int>& firsts, const Line& line,
                 const ArrivalPlace& place, UnfoundDeposits* out) {
            Rows rows;
            const Answer a = c.rays.answer(line, rows);
            ++out->answers;
            if (a.kind != Answer::Kind::EVENT) {
                return false;
            }
            // The first rows are those of the medium on the way (Answer::segment_row_items).
            int row = 0;
            for (const Rows::Item& item : rows.items) {
                row += item.incident ? 0 : 1;
                if (row <= a.segment_row_items || item.unknown.set.kind != SetKind::PRIVATE) {
                    continue;
                }
                const int g = firsts[static_cast<std::size_t>(item.unknown.set.index)] + item.unknown.index;
                (item.incident ? out->incident : out->laid).emplace_back(g, item.weight);
            }
            arrive(c, i, line, a, place, line.weight, out);
            return true;
        }

        // The place as far behind the start as the light has come is the one seen from there where every turn was at a
        // flat mirror: the corners then agree on it. Where they do not, by glass or a curved mirror, how the direction
        // turns across the beam is what their four lines say, by least squares. None: they agree, or lie on one line.
        std::optional<ArrivalPlace> turning(const std::array<LightAt, 4>& corners) {
            const ArrivalPlace& p = corners[0].place;
            bool agree = true;
            Vec3 centre{}, mean{};
            for (const LightAt& t : corners) {
                const Real scale = p.far ? Real(1.0) : length(p.from - corners[0].point);
                agree = agree && t.place.far == p.far &&
                        length(t.place.from - p.from) <= numerics().unfound_same_place * scale;
                centre = centre + 0.25 * t.point;
                mean = mean + 0.25 * t.direction;
            }
            if (agree) {
                return std::nullopt;
            }
            const Vec3 axis = normalize(mean);
            const Vec3 helper = std::abs(axis.x) < 0.5 ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
            const Vec3 tu = normalize(cross(axis, helper)), tv = cross(axis, tu);
            std::array<Vec2, 4> x;
            std::array<Vec3, 4> slope;
            Vec3 even{};
            Vec2 middle{};
            for (std::size_t k = 0; k < 4; ++k) {
                // Where the corner's line crosses the plane across the beam, and its slope there.
                const LightAt& t = corners[k];
                const Vec3 q = t.point - (dot(t.point - centre, axis) / dot(t.direction, axis)) * t.direction;
                x[k] = {dot(q - centre, tu), dot(q - centre, tv)};
                slope[k] = axis - (1.0 / dot(t.direction, axis)) * t.direction;  // of the way toward the light
                even = even + 0.25 * slope[k];
                middle = {middle.x + Real(0.25) * x[k].x, middle.y + Real(0.25) * x[k].y};
            }
            Real uu = 0.0, uv = 0.0, vv = 0.0;
            Vec3 du{}, dv{};
            for (std::size_t k = 0; k < 4; ++k) {
                const Real u = x[k].x - middle.x, v = x[k].y - middle.y;
                const Vec3 d = slope[k] - even;
                uu += u * u;
                uv += u * v;
                vv += v * v;
                du = du + u * d;
                dv = dv + v * d;
            }
            const Real det = uu * vv - uv * uv;
            if (!(det > numerics().unfound_same_place * (uu + vv) * (uu + vv))) {
                return std::nullopt;
            }
            const Vec3 by_u = (1.0 / det) * (vv * du - uv * dv), by_v = (1.0 / det) * (uu * dv - uv * du);
            return ArrivalPlace{normalize(even - axis),
                                true,
                                true,
                                centre,
                                {tu.x * by_u + tv.x * by_v, tu.y * by_u + tv.y * by_v, tu.z * by_u + tv.z * by_v}};
        }

    }  // namespace

    void UnfoundDeposits::append(UnfoundDeposits&& o) {
        laid.insert(laid.end(), o.laid.begin(), o.laid.end());
        incident.insert(incident.end(), o.incident.begin(), o.incident.end());
        entered.insert(entered.end(), o.entered.begin(), o.entered.end());
        arrivals.insert(arrivals.end(), o.arrivals.begin(), o.arrivals.end());
        o = UnfoundDeposits{};
    }

    bool one_surface(const Carrier& carrier, const std::array<LightAt, 4>& corners) {
        const LightAt& t = corners[0];
        const UnifiedCell& c = carrier.cell(t.cell);
        const Vec3 n = c.placement.to_world_direction(t.answer.visibility.geometric_normal);
        Real extent = 0.0, off = 0.0;
        for (std::size_t k = 1; k < 4; ++k) {
            const LightAt& o = corners[k];
            const Vec3 d = o.point - t.point;
            extent = std::max(extent, length(d));
            off = std::max(off, std::abs(dot(d, n)));
            if (!(dot(c.placement.to_world_direction(o.answer.visibility.geometric_normal), n) > 0.0)) {
                return false;
            }
        }
        const Real o1 = dot(n, cross(corners[1].point - t.point, corners[2].point - t.point)),
                   o2 = dot(n, cross(corners[2].point - t.point, corners[3].point - t.point));
        return off <= numerics().unfound_flat * extent && o1 * o2 >= 0.0;
    }

    void lay_line(const Carrier& carrier, const EntryNumbering& numbering, const LightAt& at, Colour power,
                  UnfoundDeposits* out) {
        const std::vector<int>& firsts = numbering.private_first[static_cast<std::size_t>(at.cell)];
        if (firsts.empty()) {
            return;
        }
        Line line = at.line;
        line.weight = power * at.weight;
        lay(carrier.cell(at.cell), at.cell, firsts, line, at.place, out);
    }

    void lay_beam(const Carrier& carrier, const EntryNumbering& numbering, const std::array<LightAt, 4>& t,
                  Colour power, UnfoundDeposits* out) {
        const LightAt& first = t[0];
        const int i = first.cell;
        const UnifiedCell& c = carrier.cell(i);
        const std::vector<int>& firsts = numbering.private_first[static_cast<std::size_t>(i)];
        if (firsts.empty()) {
            return;
        }
        Real extent = 0.0, back = std::numeric_limits<Real>::infinity();
        Colour weight{};
        for (const LightAt& at : t) {
            extent = std::max(extent, length(at.point - first.point));
            back = std::min(back, Real(0.5) * at.answer.distance);
            weight = weight + 0.25 * at.weight;
        }
        const std::optional<ArrivalPlace> turns = turning(t);
        // The points a side resolve the patches it covers (a cell that does not say how large they are gets a fixed
        // number), and are fewer as the light the beam still carries is fainter: a point's own beam covers what is
        // left between them.
        const Real side = std::sqrt(first.answer.patch_area);
        const Real points = side > 0.0 ? extent * numerics().unfound_points / side : numerics().quad_points_per_piece;
        const Real carried = std::min(Real(1.0), std::max({weight.x, weight.y, weight.z}));
        const int k = std::max(
            1, static_cast<int>(std::ceil(std::min(points, Real(numerics().quad_k_max)) * std::sqrt(carried))));
        const auto mix = [](Real u, Real v, Vec3 p, Vec3 q, Vec3 r, Vec3 s) {
            return (1.0 - u) * (1.0 - v) * p + u * (1.0 - v) * q + u * v * r + (1.0 - u) * v * s;
        };
        for (int m = 0; m < k * k; ++m) {
            const Real u = (static_cast<Real>(m % k) + 0.5) / k, v = (static_cast<Real>(m / k) + 0.5) / k;
            const Vec3 x = mix(u, v, t[0].point, t[1].point, t[2].point, t[3].point),
                       d = normalize(mix(u, v, t[0].direction, t[1].direction, t[2].direction, t[3].direction));
            ArrivalPlace place{first.place.far
                                   ? -1.0 * d
                                   : mix(u, v, t[0].place.from, t[1].place.from, t[2].place.from, t[3].place.from),
                               first.place.far};
            if (turns) {
                place = *turns;
            }
            const Vec3 a = (1.0 - v) * (t[1].point - t[0].point) + v * (t[2].point - t[3].point),
                       e = (1.0 - u) * (t[3].point - t[0].point) + u * (t[2].point - t[1].point);
            Line line = first.line;
            line.start = Line::Start::INSIDE;
            line.origin = c.placement.to_local(x - back * d);
            line.direction = c.placement.to_local_direction(d);
            line.beam_u = c.placement.to_local_direction((1.0 / k) * (a - dot(a, d) * d));
            line.beam_v = c.placement.to_local_direction((1.0 / k) * (e - dot(e, d) * d));
            line.weight = (1.0 / (static_cast<Real>(k) * k)) * (power * weight);
            if (!(back > 0.0) || !lay(c, i, firsts, line, place, out)) {
                // No room before the event: the nearest corner's own line takes it.
                const LightAt& near = t[static_cast<std::size_t>(v < 0.5 ? (u < 0.5 ? 0 : 1) : (u < 0.5 ? 3 : 2))];
                Line own = near.line;
                own.weight = line.weight;
                lay(c, i, firsts, own, near.place, out);
            }
        }
    }

}  // namespace bolt
