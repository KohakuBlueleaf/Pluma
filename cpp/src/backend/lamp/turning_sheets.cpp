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

        constexpr std::uint64_t KEY_SOURCE = 0x756e666f756e64ULL, KEY_LAMP = 0x7475726e6564ULL,
                                KEY_BARE = 0x62617265ULL;
        // The multiples of these two lie evenly in the unit square, whatever their count: 1 / x and 1 / x^2 of the root
        // of x^3 = x + 1.
        constexpr Vec2 SPREAD{Real(0.7548776662), Real(0.5698402910)};

        // The parts a side of a tile over which the law of a source without extent is summed.
        constexpr int LAW_SIDE = 4;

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

        // `law_side`: the power of a tile is summed over so many parts of it a side (a spot's law changes within a
        // tile).
        UnfoundSheet sheet_of(const PencilDescription& d, const PencilView& v, int origin_cell,
                              const UnfoundSheet::Cell& over, int side, Vec2 offset, int law_side) {
            UnfoundSheet out;
            out.far = v.kind == PencilKind::PARALLEL;
            out.origin_cell = out.far ? -1 : origin_cell;
            out.corner = [v](Real a, Real b) { return UnfoundSheet::Corner{v.start(a, b), v.direction(a, b)}; };
            const auto of_part = [d, v](const UnfoundSheet::Cell& r) {
                Real measure = length(v.ax) * length(v.ay) * (r.a1 - r.a0) * (r.b1 - r.b0);
                if (v.kind != PencilKind::PARALLEL) {
                    const Real am = 0.5 * (r.a0 + r.a1), bm = 0.5 * (r.b0 + r.b1);
                    measure = measure / std::pow(length(v.raw_direction(am, bm)), Real(3.0));
                    measure = d.law ? measure * d.law(dot(v.direction(am, bm), d.axis)) : measure;
                }
                return measure * d.strength;
            };
            out.power = of_part;
            if (law_side > 1 && d.law && !out.far) {
                out.power = [of_part, law_side](const UnfoundSheet::Cell& r) {
                    const Real a = (r.a1 - r.a0) / static_cast<Real>(law_side),
                               b = (r.b1 - r.b0) / static_cast<Real>(law_side);
                    Colour sum{};
                    for (int k = 0; k < law_side * law_side; ++k) {
                        const Real i = static_cast<Real>(k % law_side), j = static_cast<Real>(k / law_side);
                        sum = sum + of_part({r.a0 + i * a, r.a0 + (i + 1) * a, r.b0 + j * b, r.b0 + (j + 1) * b});
                    }
                    return sum;
                };
            }
            const Real a = (over.a1 - over.a0) * length(v.ax), b = (over.b1 - over.b0) * length(v.ay);
            const auto along = [&](Real x) {
                return std::max(1, static_cast<int>(std::ceil(static_cast<Real>(side) * x / std::max(a, b))));
            };
            // From one end to the other in equal steps, the first of them cut short by the offset (0: none is).
            const auto steps = [](Real lo, Real hi, int n, Real first) {
                std::vector<Real> at{lo};
                for (int k = first > 0 ? 0 : 1; k < n; ++k) {
                    at.push_back(lo + (hi - lo) * (static_cast<Real>(k) + first) / static_cast<Real>(n));
                }
                at.push_back(hi);
                return at;
            };
            const std::vector<Real> across = steps(over.a0, over.a1, along(a), offset.x),
                                    down = steps(over.b0, over.b1, along(b), offset.y);
            for (std::size_t j = 0; j + 1 < down.size(); ++j) {
                for (std::size_t i = 0; i + 1 < across.size(); ++i) {
                    out.cells.push_back({across[i], across[i + 1], down[j], down[j + 1]});
                }
            }
            return out;
        }

        // The sheets of one source over the cells that turn light, appended.
        void add_sheets(const Carrier& carrier, const std::vector<int>& turning, const PencilDescription& d, int side,
                        Vec2 offset, std::uint64_t key, std::vector<UnfoundSheet>* out, int law_side = 1) {
            const Pencil pencil = make_pencil(d);
            const int origin = d.shape == PencilDescription::Shape::PARALLEL ? -1 : carrier.inside(d.origin);
            for (std::size_t w = 0; w < pencil.views.size(); ++w) {
                for (const int t : turning) {
                    const PencilView& v = pencil.views[w];
                    const UnfoundSheet::Cell over = round(v, carrier.cell(t), t == origin);
                    if (!(over.a1 > over.a0) || !(over.b1 > over.b0)) {
                        continue;
                    }
                    out->push_back(sheet_of(d, v, origin, over, side, offset, law_side));
                    out->back().turned_by = t;
                    out->back().key = mix64(mix64(key ^ w) ^ static_cast<std::uint64_t>(t));
                }
            }
        }

    }  // namespace

    std::vector<int> turning_cells(const Carrier& carrier) {
        std::vector<int> out;
        for (int c = 0; c < carrier.count(); ++c) {
            if (may_turn(carrier.cell(c))) {
                out.push_back(c);
            }
        }
        return out;
    }

    std::vector<UnfoundSheet> turning_sheets(const Carrier& carrier, int side) {
        if (side < 1) {
            throw std::invalid_argument("unfound: the side of a source's lattice is a count of 1 or more");
        }
        const std::vector<int> turning = turning_cells(carrier);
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
                add_sheets(carrier, turning, describe_pencil(world, side), side, {}, mix64(KEY_SOURCE ^ source), &out);
                ++source;
            }
        }
        return out;
    }

    void add_lamp_sheets(const Carrier& carrier, int lamp, std::size_t piece, int turning, int points, int side,
                         std::uint64_t stream, std::vector<UnfoundSheet>* out) {
        if (points < 1 || side < 1) {
            throw std::invalid_argument(
                "turned light: the points a side of a lamp's piece and the tiles along a cell are counts of 1 or more");
        }
        const UnifiedCell& cell = carrier.cell(lamp);
        // The centres of the four parts of the piece are in the order of the generator: the last one's lies along the
        // first edge from the first one's, the third one's along the second.
        const EmitterGroup& group = cell.source.emitter_groups.at(piece);
        const std::vector<SourcePencil> quarters = group.points(2);
        const Vec3 u = Real(2) * (quarters[3].origin - quarters[0].origin),
                   w = Real(2) * (quarters[2].origin - quarters[0].origin),
                   base = group.centre - (Real(1) / 3) * (u + w);
        const Real parts = static_cast<Real>(points);
        std::size_t made = out->size();
        for (int k = 0; k < points * points; ++k) {
            // The k-th equal part of a triangle, by rows of 1, 3, 5, ... parts.
            const int row = static_cast<int>(std::sqrt(static_cast<Real>(k) + Real(0.5))), in_row = k - row * row;
            const std::uint64_t key = mix64(mix64(KEY_LAMP ^ stream ^ (static_cast<std::uint64_t>(lamp) << 32)) ^
                                            (static_cast<std::uint64_t>(piece) << 24) ^ static_cast<std::uint64_t>(k));
            // The middle of the part, from its corner farthest from the longest row along its two edges.
            const Real third = Real(1) / 3;
            const bool up = in_row % 2 == 0;
            const Real j = static_cast<Real>(in_row / 2), r = static_cast<Real>(row);
            const Real along = (up ? r - j + third : r - j - third) / parts,
                       across = (up ? j + third : j + 1 - third) / parts;
            // The tiles of the points lie apart, so that what is even within one is not in step with the others.
            const Real n = static_cast<Real>(k) + Real(0.5);
            const Vec2 offset{n * SPREAD.x - std::floor(n * SPREAD.x), n * SPREAD.y - std::floor(n * SPREAD.y)};
            SourcePencil point = quarters[0];
            point.origin = cell.placement.to_world(base + along * u + across * w);
            point.axis = cell.placement.to_world_direction(group.axis);
            point.law = point.law ? point.law : [](Real cosine) { return cosine; };
            point.strength = (4 / (parts * parts)) * quarters[0].strength;
            add_sheets(carrier, {turning}, describe_pencil(point, std::max(2, side)), side, offset, key, out);
            // (A parallelogram of the part's area, which is half that of its two edges.)
            const Real edge = std::sqrt(Real(0.5)) / parts;
            const Vec3 x = cell.placement.to_local(point.origin);
            for (; made < out->size(); ++made) {
                if (group.leaving && (*out)[made].origin_cell == lamp) {
                    (*out)[made].leaves = group.leaving(x);
                }
                (*out)[made].point = k;
                (*out)[made].part = {cell.placement.to_world_direction(edge * u),
                                     cell.placement.to_world_direction(edge * w)};
            }
        }
    }

    std::vector<std::size_t> pencils_without_extent(const UnifiedCell& cell) {
        std::vector<std::size_t> out;
        if (!cell.source.unmapped.empty()) {
            return out;
        }
        for (std::size_t k = 0; k < cell.source.pencils.size(); ++k) {
            const SourcePencil& p = cell.source.pencils[k];
            if (p.in_field || p.spacing != 0.0) {
                continue;
            }
            if (p.width != 0.0) {
                return {};
            }
            out.push_back(k);
        }
        return out;
    }

    void add_bare_sheets(const Carrier& carrier, int source, std::size_t pencil, int turning, int copies, int side,
                         std::uint64_t stream, std::vector<UnfoundSheet>* out) {
        if (copies < 1 || side < 1) {
            throw std::invalid_argument("turned light: the sheets of a source without extent and the tiles along a "
                                        "cell are counts of 1 or more");
        }
        const UnifiedCell& cell = carrier.cell(source);
        SourcePencil world = cell.source.pencils.at(pencil);
        world.origin = cell.placement.to_world(world.origin);
        world.centre = cell.placement.to_world(world.centre);
        world.axis = cell.placement.to_world_direction(world.axis);
        world.strength = (Real(1) / static_cast<Real>(copies)) * world.strength;
        const PencilDescription d = describe_pencil(world, std::max(2, side));
        for (int k = 0; k < copies; ++k) {
            const Real n = static_cast<Real>(k) + Real(0.5);
            const Vec2 offset{n * SPREAD.x - std::floor(n * SPREAD.x), n * SPREAD.y - std::floor(n * SPREAD.y)};
            const std::uint64_t key = mix64(mix64(KEY_BARE ^ stream ^ (static_cast<std::uint64_t>(source) << 32)) ^
                                            (static_cast<std::uint64_t>(pencil) << 24) ^ static_cast<std::uint64_t>(k));
            std::size_t made = out->size();
            add_sheets(carrier, {turning}, d, side, offset, key, out, LAW_SIDE);
            for (; made < out->size(); ++made) {
                (*out)[made].point = k;
            }
        }
    }

    void take_lobes(std::vector<UnfoundSheet>* sheets, std::size_t first, std::uint64_t key) {
        // The multiples of the powers of 1 / x, x^4 = x + 1, lie evenly in the unit cube, whatever their count.
        constexpr std::array<Real, 3> EVENLY{Real(0.8191725134), Real(0.6710436067), Real(0.5497004779)};
        const auto start = [&](std::size_t k) { return (*sheets)[k].corner(0, 0).point; };
        Real point = 0;
        for (std::size_t k = first; k < sheets->size(); ++k) {
            // (The sheets of one point stand one after another.)
            point += k > first && (length(start(k) - start(k - 1)) > 0 || (*sheets)[k].point != (*sheets)[k - 1].point)
                         ? 1
                         : 0;
            std::array<Real, 3> at;
            for (std::size_t n = 0; n < at.size(); ++n) {
                const Real x = point * EVENLY[n] + keyed_uniform(key, 0, n, 0);
                at[n] = x - std::floor(x);
            }
            (*sheets)[k].lobe = UnfoundSheet::LobeLine{at[0], {at[1], at[2]}};
        }
        for (std::size_t k = first; k < sheets->size(); ++k) {
            (*sheets)[k].lobe->part = 1 / std::sqrt(point + 1);
        }
    }

}  // namespace bolt
