#include "bolt/backend/lamp/turning_sheets.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

#include "bolt/backend/lamp/lamp_pencil.hpp"
#include "bolt/core/keyed.hpp"

namespace bolt {

    namespace {

        constexpr std::uint64_t KEY_SOURCE = 0x756e666f756e64ULL;

        // Whether the cell may turn a line.
        bool may_turn(const UnifiedCell& cell) {
            const Abilities& a = cell.abilities;
            return cell.geometry.has_region() && !a.has(Ability::EMPTY) &&
                   !(a.has(Ability::PASSES_UNCHANGED) && a.has(Ability::DIFFUSE_SUPPORT));
        }

        // A point as a view sees it: its lattice coordinates times `w`, how far it lies along the view (1 for parallel
        // lines).
        struct Seen {
            Real a = 0.0, b = 0.0, w = 1.0;
        };
        Seen seen(const PencilView& v, Vec3 p) {
            const Vec3 d = p - v.origin;
            return {dot(d, v.ax) / dot(v.ax, v.ax), dot(d, v.ay) / dot(v.ay, v.ay),
                    v.kind == PencilKind::PARALLEL ? Real(1.0) : dot(d, v.forward)};
        }

        // The part of a polygon where n.a a + n.b b + n.w w >= 0.
        std::vector<Seen> cut(const std::vector<Seen>& polygon, Seen n) {
            const auto side = [&](const Seen& p) { return n.a * p.a + n.b * p.b + n.w * p.w; };
            std::vector<Seen> out;
            for (std::size_t k = 0; k < polygon.size(); ++k) {
                const Seen &p = polygon[k], &q = polygon[(k + 1) % polygon.size()];
                const Real sp = side(p), sq = side(q);
                if (sp >= 0.0) {
                    out.push_back(p);
                }
                if ((sp > 0.0 && sq < 0.0) || (sp < 0.0 && sq > 0.0)) {
                    const Real t = sp / (sp - sq);
                    out.push_back({p.a + t * (q.a - p.a), p.b + t * (q.b - p.b), p.w + t * (q.w - p.w)});
                }
            }
            return out;
        }

        // The rectangle of the view's face round the cell's region; nothing where the view does not see it.
        UnfoundSheet::Cell round(const PencilView& v, const UnifiedCell& cell, bool inside) {
            constexpr Real none = std::numeric_limits<Real>::infinity();
            if (inside) {
                return {-1.0, 1.0, v.b_lo, v.b_hi};
            }
            UnfoundSheet::Cell out{none, -none, none, -none};
            for (const FaceGeometry& face : cell.geometry.faces) {
                std::vector<Seen> polygon;
                for (const Vec2 st : face.polygon) {
                    polygon.push_back(seen(v, cell.placement.to_world(face.point(st))));
                }
                // The four sides of the view's face; what is within them lies before the view.
                for (const Seen n :
                     {Seen{1.0, 0.0, 1.0}, Seen{-1.0, 0.0, 1.0}, Seen{0.0, 1.0, -v.b_lo}, Seen{0.0, -1.0, v.b_hi}}) {
                    polygon = cut(polygon, n);
                }
                for (const Seen& p : polygon) {
                    if (p.w > 0.0) {
                        out.a0 = std::min(out.a0, p.a / p.w);
                        out.a1 = std::max(out.a1, p.a / p.w);
                        out.b0 = std::min(out.b0, p.b / p.w);
                        out.b1 = std::max(out.b1, p.b / p.w);
                    }
                }
            }
            return out;
        }

        UnfoundSheet sheet_of(const PencilDescription& d, const PencilView& v, int origin_cell,
                              const UnfoundSheet::Cell& over, int side) {
            UnfoundSheet out;
            out.far = v.kind == PencilKind::PARALLEL;
            out.origin_cell = out.far ? -1 : origin_cell;
            out.corner = [v](Real a, Real b) { return UnfoundSheet::Corner{v.start(a, b), v.direction(a, b)}; };
            out.power = [d, v](const UnfoundSheet::Cell& r) {
                Real measure = length(v.ax) * length(v.ay) * (r.a1 - r.a0) * (r.b1 - r.b0);
                if (v.kind != PencilKind::PARALLEL) {
                    const Real am = 0.5 * (r.a0 + r.a1), bm = 0.5 * (r.b0 + r.b1);
                    measure = measure / std::pow(length(v.raw_direction(am, bm)), Real(3.0));
                    measure = d.law ? measure * d.law(dot(v.direction(am, bm), d.axis)) : measure;
                }
                return measure * d.strength;
            };
            const Real a = (over.a1 - over.a0) * length(v.ax), b = (over.b1 - over.b0) * length(v.ay);
            const auto along = [&](Real x) {
                return std::max(1, static_cast<int>(std::ceil(static_cast<Real>(side) * x / std::max(a, b))));
            };
            const int nu = along(a), nv = along(b);
            const auto at = [](Real lo, Real hi, int k, int n) {
                return k == n ? hi : lo + (hi - lo) * static_cast<Real>(k) / static_cast<Real>(n);
            };
            for (int j = 0; j < nv; ++j) {
                for (int i = 0; i < nu; ++i) {
                    out.cells.push_back({at(over.a0, over.a1, i, nu), at(over.a0, over.a1, i + 1, nu),
                                         at(over.b0, over.b1, j, nv), at(over.b0, over.b1, j + 1, nv)});
                }
            }
            return out;
        }

    }  // namespace

    std::vector<UnfoundSheet> turning_sheets(const Carrier& carrier, int side) {
        if (side < 1) {
            throw std::invalid_argument("unfound: the side of a source's lattice is a count of 1 or more");
        }
        std::vector<int> turning;
        for (int c = 0; c < carrier.count(); ++c) {
            if (may_turn(carrier.cell(c))) {
                turning.push_back(c);
            }
        }
        std::vector<UnfoundSheet> out;
        std::uint64_t source = 0;
        for (int c = 0; c < carrier.count() && !turning.empty(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            for (const SourcePencil& p : cell.source.pencils) {
                // A pencil that stands for a part of something with extent says how large it is.
                if (p.in_field || p.width != 0.0 || p.spacing != 0.0) {
                    continue;
                }
                SourcePencil world = p;
                world.origin = cell.placement.to_world(p.origin);
                world.centre = cell.placement.to_world(p.centre);
                world.axis = cell.placement.to_world_direction(p.axis);
                const PencilDescription d = describe_pencil(world, side);
                const Pencil pencil = make_pencil(d);
                const int origin = d.shape == PencilDescription::Shape::PARALLEL ? -1 : carrier.inside(d.origin);
                for (std::size_t w = 0; w < pencil.views.size(); ++w) {
                    for (const int t : turning) {
                        const PencilView& v = pencil.views[w];
                        const UnfoundSheet::Cell over = round(v, carrier.cell(t), t == origin);
                        if (!(over.a1 > over.a0) || !(over.b1 > over.b0)) {
                            continue;
                        }
                        out.push_back(sheet_of(d, v, origin, over, side));
                        out.back().turned_by = t;
                        out.back().key = mix64(mix64(mix64(KEY_SOURCE ^ source) ^ w) ^ static_cast<std::uint64_t>(t));
                    }
                }
                ++source;
            }
        }
        return out;
    }

}  // namespace bolt
