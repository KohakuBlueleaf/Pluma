#include "bolt/backend/read/front/lamps/sky_seen.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>

#include "bolt/core/squares.hpp"

namespace bolt::front {

    SkySeen::SkySeen(const Carrier& carrier, const std::vector<CellEntries>& entries, int rows, Asked asked)
        : carrier_(carrier), entries_(entries), asked_(std::move(asked)),
          once_(static_cast<std::size_t>(carrier.count())), cells_(static_cast<std::size_t>(carrier.count())) {
        for (int s = 0; s < carrier.count(); ++s) {
            if (carrier.cell(s).source.toward_broad_parts) {
                source_ = s;
                parts_ = carrier.cell(s).source.toward_broad_parts(rows);
                break;
            }
        }
        if (source_ < 0) {
            return;
        }
        const Placement& at = carrier.cell(source_).placement;
        for (const Vec3 d : parts_.middle) {
            middle_.push_back(at.to_world_direction(d));
        }
        const Real across = PI / static_cast<Real>(2 * parts_.rows), along = PI / static_cast<Real>(parts_.columns);
        edge_ = std::sin(std::min(std::sqrt(across * across + along * along), PI / 2));
        const int rows_made = parts_.rows, columns = parts_.columns;
        touching_.resize(parts_.middle.size());
        for (int r = 0; r < rows_made; ++r) {
            for (int k = 0; k < columns; ++k) {
                std::set<int> beside;
                for (int other = std::max(r - 1, 0); other <= std::min(r + 1, rows_made - 1); ++other) {
                    for (const int step : {columns - 1, 0, 1}) {
                        beside.insert(other * columns + (k + step) % columns);
                    }
                }
                beside.erase(r * columns + k);
                touching_[static_cast<std::size_t>(r * columns + k)].assign(beside.begin(), beside.end());
            }
        }
    }

    // The share of the draws that go by what was seen, where `open` of the sky's light is said to come: the more of it,
    // the less is there to gain, and the law's own draws are the more even.
    Real SkySeen::by_seen(Real open) {
        return Real(0.5) * std::max(1 - open, Real(0));
    }

    const SkySeen::Cell& SkySeen::cell(int e) const {
        Cell& out = cells_[static_cast<std::size_t>(e)];
        std::call_once(once_[static_cast<std::size_t>(e)], [&] {
            const UnifiedCell& c = carrier_.cell(e);
            const std::vector<Open> all = c.geometry.has_region() ? asked_(e) : std::vector<Open>{};
            if (all.empty()) {
                return;
            }
            const CellEntries& entries = entries_[static_cast<std::size_t>(e)];
            const Placement& sky = carrier_.cell(source_).placement;
            // By piece and part the share that is open: the measure found over that of the whole part.
            std::vector<std::map<int, Real>> own(entries.pieces.size());
            for (const Open& open : all) {
                own[static_cast<std::size_t>(open.piece)][parts_.of(sky.to_local_direction(open.direction))] +=
                    open.measure;
            }
            for (std::size_t p = 0; p < own.size(); ++p) {
                const Vec3 outward = c.placement.to_world_direction(
                    c.geometry.faces[static_cast<std::size_t>(entries.pieces[p].face)].normal());
                for (auto& [part, measure] : own[p]) {
                    const auto k = static_cast<std::size_t>(part);
                    const Real whole =
                        entries.pieces[p].area * parts_.solid_angle[k] * std::max(dot(outward, middle_[k]), edge_);
                    measure = std::min(measure / whole, Real(1));
                }
            }
            std::set<int> any;
            out.open.resize(own.size());
            for (std::size_t p = 0; p < own.size(); ++p) {
                const Vec3 outward = c.placement.to_world_direction(
                    c.geometry.faces[static_cast<std::size_t>(entries.pieces[p].face)].normal());
                // At its edge an event may look past what the piece itself saw: a part has at least the mean of what
                // the pieces that touch it say.
                std::map<int, Real> sum = own[p], theirs;
                Real touching = 0;
                for (const auto* beside : {&entries.neighbours, &entries.across}) {
                    if (p < beside->size()) {
                        for (const EntryNeighbour& n : (*beside)[p]) {
                            touching += 1;
                            for (const auto& [part, share] : own[static_cast<std::size_t>(n.piece)]) {
                                theirs[part] += share;
                            }
                        }
                    }
                }
                for (const auto& [part, share] : theirs) {
                    Real& at = sum[part];
                    at = std::max(at, share / touching);
                }
                // The edge of an opening may lie in a part no direction of a look fell in: the same by the parts that
                // touch it.
                std::map<int, Real> mean;
                for (const auto& [part, share] : sum) {
                    for (const int beside : touching_[static_cast<std::size_t>(part)]) {
                        mean[beside] += share / static_cast<Real>(touching_[static_cast<std::size_t>(beside)].size());
                    }
                }
                for (const auto& [part, share] : mean) {
                    Real& at = sum[part];
                    at = std::max(at, share);
                }
                out.open[p].assign(sum.begin(), sum.end());
                if (!sum.empty()) {
                    // As a surface that looks out of the piece's face would find it.
                    Real comes = 0, all_of_it = 0;
                    for (std::size_t k = 0; k < middle_.size(); ++k) {
                        const Real light = parts_.share[k] * std::max(dot(outward, middle_[k]), Real(0));
                        const auto found = sum.find(static_cast<int>(k));
                        comes += found != sum.end() ? light * found->second : Real(0);
                        all_of_it += light;
                    }
                    out.least_open = std::min(out.least_open, all_of_it > 0 ? comes / all_of_it : Real(1));
                }
                for (const auto& [part, share] : sum) {
                    any.insert(part);
                }
            }
            for (const int part : any) {
                out.any.push_back({part, c.placement.to_local_direction(middle_[static_cast<std::size_t>(part)])});
            }
            // The lattice of places: half as wide as the mean piece, over the box of the region.
            Vec3 hi{};
            Real area = 0;
            bool first = true;
            for (const FaceGeometry& face : c.geometry.faces) {
                const Vec3 normal = face.normal();
                out.planes.push_back({normal, dot(normal, face.origin)});
                for (const Vec2 corner : face.polygon) {
                    const Vec3 at = face.point(corner);
                    out.lo =
                        first ? at : Vec3{std::min(out.lo.x, at.x), std::min(out.lo.y, at.y), std::min(out.lo.z, at.z)};
                    hi = first ? at : Vec3{std::max(hi.x, at.x), std::max(hi.y, at.y), std::max(hi.z, at.z)};
                    first = false;
                }
            }
            for (const EntryPiece& piece : entries.pieces) {
                area += piece.area;
            }
            const Real width = Real(0.5) * std::sqrt(area / static_cast<Real>(entries.pieces.size()));
            std::size_t places = 1;
            for (int d = 0; d < 3; ++d) {
                const Real extent = hi[d] - out.lo[d];
                const auto k = static_cast<std::size_t>(d);
                out.count[k] = std::max(static_cast<int>(std::ceil(extent / width)), 1);
                out.per_length[k] = extent > 0 ? static_cast<Real>(out.count[k]) / extent : Real(0);
                places *= static_cast<std::size_t>(out.count[k]);
            }
            out.places = std::vector<Place>(places);
            out.locator = std::make_unique<const EntryLocator>(c.geometry, entries);
        });
        return out;
    }

    const std::vector<std::pair<int, Real>>& SkySeen::open_at(int e, const Cell& seen, Vec3 from) const {
        std::array<int, 3> at{};
        std::size_t number = 0;
        for (std::size_t d = 0; d < 3; ++d) {
            const Real x = (from[static_cast<int>(d)] - seen.lo[static_cast<int>(d)]) * seen.per_length[d];
            at[d] = std::clamp(static_cast<int>(std::floor(x)), 0, seen.count[d] - 1);
            number = number * static_cast<std::size_t>(seen.count[d]) + static_cast<std::size_t>(at[d]);
        }
        Place& place = seen.places[number];
        std::call_once(place.once, [&] {
            const UnifiedCell& c = carrier_.cell(e);
            const CellEntries& entries = entries_[static_cast<std::size_t>(e)];
            std::array<Real, 3> middle{};
            for (std::size_t d = 0; d < 3; ++d) {
                middle[d] =
                    seen.lo[static_cast<int>(d)] +
                    (seen.per_length[d] > 0 ? (static_cast<Real>(at[d]) + Real(0.5)) / seen.per_length[d] : Real(0));
            }
            const Vec3 x{middle[0], middle[1], middle[2]};
            for (const Direction& toward : seen.any) {
                // The face the way there leaves the cell by.
                int face = -1;
                Real distance = std::numeric_limits<Real>::infinity();
                for (std::size_t f = 0; f < seen.planes.size(); ++f) {
                    const Plane& plane = seen.planes[f];
                    const Real along = dot(plane.normal, toward.d), behind = plane.offset - dot(plane.normal, x);
                    if (along > 0 && behind < distance * along) {
                        distance = behind / along;
                        face = static_cast<int>(f);
                    }
                }
                if (face < 0) {
                    continue;
                }
                const Vec2 st = c.geometry.faces[static_cast<std::size_t>(face)].coords(x + distance * toward.d);
                const int entry = seen.locator->find(face, st, toward.d);
                if (entry < 0) {
                    continue;
                }
                const auto& open =
                    seen.open[static_cast<std::size_t>(entries.out_ref[static_cast<std::size_t>(entry)].piece)];
                const auto found =
                    std::lower_bound(open.begin(), open.end(), toward.part,
                                     [](const std::pair<int, Real>& o, int part) { return o.first < part; });
                const Real share = parts_.share[static_cast<std::size_t>(toward.part)];
                if (found != open.end() && found->first == toward.part && share > 0) {
                    place.light.push_back({toward.part, found->second * share});
                }
            }
        });
        return place.light;
    }

    SkySeen::Told SkySeen::told(int e) const {
        const Cell& seen = cell(e);
        Told out{e, seen.lo, seen.count, seen.per_length, seen.least_open, {}};
        for (std::size_t p = 0; !seen.any.empty() && p < seen.places.size(); ++p) {
            const std::size_t across = static_cast<std::size_t>(seen.count[2]),
                              row = p / across % static_cast<std::size_t>(seen.count[1]),
                              layer = p / across / static_cast<std::size_t>(seen.count[1]);
            const std::array<std::size_t, 3> at{layer, row, p % across};
            std::array<Real, 3> x{};
            for (std::size_t d = 0; d < 3; ++d) {
                x[d] = seen.lo[static_cast<int>(d)] +
                       (seen.per_length[d] > 0 ? (static_cast<Real>(at[d]) + Real(0.5)) / seen.per_length[d] : Real(0));
            }
            out.light.push_back(open_at(e, seen, {x[0], x[1], x[2]}));
        }
        return out;
    }

    bool SkySeen::chances(int e, Vec3 x, Vec3 normal, int draws, Chances* out) const {
        const Cell& seen = cell(e);
        if (seen.any.empty() || by_seen(seen.least_open) * static_cast<Real>(draws) < 1) {
            return false;
        }
        const auto& light = open_at(e, seen, carrier_.cell(e).placement.to_local(x));
        if (light.empty()) {
            return false;
        }
        const bool one_side = dot(normal, normal) > 0;
        // By part the cosine; a part is behind the surface when its corners are.
        out->cosine.assign(middle_.size(), Real(1));
        Real all = one_side ? Real(0) : Real(1);
        for (std::size_t k = 0; one_side && k < middle_.size(); ++k) {
            out->cosine[k] = std::max((dot(normal, middle_[k]) + edge_) / (1 + edge_), Real(0));
            all += parts_.share[k] * out->cosine[k];
        }
        Real sum = 0;
        for (const auto& [part, comes] : light) {
            sum += comes * out->cosine[static_cast<std::size_t>(part)];
        }
        if (!(sum > 0)) {
            return false;
        }
        // Of the light that would come if nothing stood in the way, what is said to come.
        out->open = sum / all;
        const Real part_seen = by_seen(out->open);
        out->part.resize(middle_.size());
        for (std::size_t k = 0; k < middle_.size(); ++k) {
            out->part[k] = (1 - part_seen) * parts_.share[k];
        }
        for (const auto& [part, comes] : light) {
            const auto k = static_cast<std::size_t>(part);
            out->part[k] += part_seen * (comes * out->cosine[k] / sum);
        }
        out->row.assign(static_cast<std::size_t>(parts_.rows), 0);
        for (std::size_t r = 0, k = 0; r < out->row.size(); ++r) {
            for (int c = 0; c < parts_.columns; ++c, ++k) {
                out->row[r] += out->part[k];
            }
        }
        return true;
    }

    SourceToward SkySeen::toward(const Source& source, Vec3 x, Vec2 u, const Chances& chances) const {
        // The row by u.x, the column in it by u.y; both numbers go on within the part.
        const auto pick = [](const Real* chance, int count, Real* number) {
            Real sum = 0;
            for (int k = 0; k < count; ++k) {
                sum += chance[k];
            }
            Real left = *number * sum;
            int last = -1;
            for (int k = 0; k < count; ++k) {
                if (chance[k] > 0) {
                    last = k;
                    if (left < chance[k]) {
                        break;
                    }
                    left -= chance[k];
                }
            }
            if (last >= 0) {
                *number = std::clamp<Real>(left / chance[last], 0, 1);
            }
            return last;
        };
        const int row = pick(chances.row.data(), parts_.rows, &u.x);
        if (row < 0) {
            return source.toward_broad(x, u);
        }
        const int part =
            row * parts_.columns +
            pick(chances.part.data() + static_cast<std::ptrdiff_t>(row) * parts_.columns, parts_.columns, &u.y);
        SourceToward t = parts_.toward(x, part, u);
        t.density = t.density * chances.part[static_cast<std::size_t>(part)];
        return t;
    }

}  // namespace bolt::front
