#include "bolt/backend/read/front/lamps/known_sky.hpp"

#include <algorithm>
#include <cmath>
#include <queue>
#include <utility>

#include "bolt/backend/read/front/lamps/even_lamp.hpp"
#include "bolt/core/frame.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::front {

    namespace {

        // The largest squares: so many to a turn and to half a turn (structural counts; a square has to be narrower
        // than half a turn).
        constexpr int TURN = 4, HALF_TURN = 2;
        // The corners of the polygon about a sun's disc.
        constexpr int ABOUT_DISC = 8;
        // The finer grid has so many rows and columns for one: narrower than most openings, and not so narrow that few
        // lines leave its parts empty (a structural count).
        constexpr int FINER = 2;
        // With fewer questions the squares stay so large that draws over them scatter more than those of the sky's own
        // law (a structural count).
        constexpr int ENOUGH = 16;

        Vec3 direction(Real polar, Real azimuth) {
            const Real s = std::sin(polar);
            return {s * std::cos(azimuth), std::cos(polar), s * std::sin(azimuth)};
        }

    }  // namespace

    bool KnownSky::Square::above(Vec3 n) const {
        return std::all_of(edges.begin(), edges.end(), [&](Vec3 d) { return dot(n, d) >= -numerics().shaft_touch; });
    }

    KnownSky::KnownSky(const Carrier& carrier, int rows) {
        for (int c = 0; c < carrier.count() && source_ < 0; ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            if (cell.abilities.has(Ability::EMPTY) && cell.source.toward) {
                frame_ = cell.placement;
                if (cell.source.toward_broad_parts) {
                    parts_ = cell.source.toward_broad_parts(rows);
                    fine_ = cell.source.toward_broad_parts(FINER * rows);
                    source_ = parts_.rows >= HALF_TURN && parts_.columns >= TURN ? c : -1;
                }
                // A sun beside it, or alone.
                const auto& pencils = cell.source.pencils;
                const auto& unmapped = cell.source.unmapped;
                if (pencils.size() + unmapped.size() == 1) {
                    const SourcePencil& p = pencils.empty() ? unmapped.front() : pencils.front();
                    if (p.shape == SourcePencil::Shape::PARALLEL && !p.in_field && p.cone_angle < PI / 4) {
                        sun_ = c;
                        const Vec3 toward = frame_.to_world_direction(-1.0 * normalize(p.axis));
                        // (A sun without a disc is given one of the rounding's width: a hull without a volume holds
                        // no part of anything.)
                        const Real least = 4 * numerics().shaft_touch, angle = std::max(p.cone_angle, least);
                        sun_has_disc_ = p.cone_angle > least;
                        const auto [u, v] = across(toward);
                        const Real radius = std::tan(angle) / std::cos(PI / ABOUT_DISC);
                        for (int k = 0; k < ABOUT_DISC; ++k) {
                            const Real a = 2 * PI * static_cast<Real>(k) / ABOUT_DISC;
                            sun_edges_.push_back(normalize(toward + radius * (std::cos(a) * u + std::sin(a) * v)));
                        }
                    }
                }
                break;
            }
        }
        if (source_ < 0) {
            return;
        }
        const auto part_of = [](int k, int of, int count) {
            return static_cast<int>(static_cast<long long>(k) * count / of);
        };
        for (int r = 0; r < HALF_TURN; ++r) {
            for (int c = 0; c < TURN; ++c) {
                largest_.push_back(build(part_of(r, HALF_TURN, parts_.rows), part_of(r + 1, HALF_TURN, parts_.rows),
                                         part_of(c, TURN, parts_.columns), part_of(c + 1, TURN, parts_.columns)));
            }
        }
    }

    // A circle of latitude is no great circle: the one through its ends lies on the pole's side of it, the one that
    // touches it in its middle on the equator's.
    std::vector<Vec3> KnownSky::edges_of(int r0, int r1, int c0, int c1) const {
        const auto at = [](const std::vector<Real>& of, int k) { return of[static_cast<std::size_t>(k)]; };
        const Real top = at(parts_.polar, r0), bottom = at(parts_.polar, r1), left = at(parts_.azimuth, c0),
                   right = at(parts_.azimuth, c1);
        const auto touching = [&](Real polar) {
            // The polar angle, at the ends, of the great circle that touches the circle in the middle.
            return PI / 2 - std::atan(std::tan(PI / 2 - polar) * std::cos(Real(0.5) * (right - left)));
        };
        const Real a = top <= PI / 2 ? top : touching(top), b = bottom >= PI / 2 ? bottom : touching(bottom);
        std::vector<Vec3> out;
        const auto put = [&](Real polar, Real azimuth) {
            out.push_back(frame_.to_world_direction(direction(polar, azimuth)));
        };
        put(a, left);
        if (r0 > 0) {
            put(a, right);
        }
        put(b, right);
        if (r1 < parts_.rows) {
            put(b, left);
        }
        return out;
    }

    int KnownSky::build(int r0, int r1, int c0, int c1) {
        const int id = static_cast<int>(squares_.size());
        squares_.emplace_back();
        Square s;
        s.rows[0] = r0;
        s.rows[1] = r1;
        s.columns[0] = c0;
        s.columns[1] = c1;
        s.edges = edges_of(r0, r1, c0, c1);
        Vec3 sum{};
        for (const Vec3 d : s.edges) {
            sum = sum + d;
        }
        s.middle = normalize(sum);
        Real least = 1;
        for (const Vec3 d : s.edges) {
            least = std::min(least, dot(s.middle, d));
        }
        s.reach = least > 0 ? std::sqrt(std::max(Real(0), 1 - least * least)) : Real(2);
        if (r1 - r0 == 1 && c1 - c0 == 1) {
            const auto k = static_cast<std::size_t>(r0 * parts_.columns + c0);
            for (std::size_t ch = 0; ch < 3; ++ch) {
                s.moment[ch] = frame_.to_world_direction(parts_.moment[k][ch]);
            }
            s.share = parts_.share[k];
        } else {
            const int r = r1 - r0 > 1 ? (r0 + r1) / 2 : r1, c = c1 - c0 > 1 ? (c0 + c1) / 2 : c1;
            const std::array<std::array<int, 4>, 4> inner{
                {{r0, r, c0, c}, {r0, r, c, c1}, {r, r1, c0, c}, {r, r1, c, c1}}};
            for (std::size_t k = 0; k < 4; ++k) {
                const auto& [a, b, e, f] = inner[k];
                if (a == b || e == f) {
                    continue;
                }
                s.inner[k] = build(a, b, e, f);
                const Square& of = square(s.inner[k]);
                for (std::size_t ch = 0; ch < 3; ++ch) {
                    s.moment[ch] = s.moment[ch] + of.moment[ch];
                }
                s.share += of.share;
            }
        }
        squares_[static_cast<std::size_t>(id)] = std::move(s);
        return id;
    }

    SkyOfGroup::Sun KnownSky::ask_cone(const Blockers& blockers, std::span<const Vec3> corners, Vec3 normal,
                                       std::span<const Vec3> edges) const {
        // What of it lies in front of the group's plane.
        const bool in_front_whole =
            std::all_of(edges.begin(), edges.end(), [&](Vec3 d) { return dot(normal, d) >= 0; });
        std::vector<Vec3> ahead;
        if (!in_front_whole) {
            ahead = in_front(edges, {}, normal);
        }
        const std::span<const Vec3> cone = in_front_whole ? edges : std::span<const Vec3>(ahead);
        if (std::none_of(cone.begin(), cone.end(), [&](Vec3 d) { return dot(normal, d) > 0; })) {
            return SkyOfGroup::Sun::HIDDEN;
        }
        switch (blockers.toward(corners, cone)) {
            case Blockers::Between::HIDDEN:
                return SkyOfGroup::Sun::HIDDEN;
            case Blockers::Between::OPEN:
                if (blockers.clear(Shaft(corners, normal, cone, blockers.touch_of_all()))) {
                    return SkyOfGroup::Sun::WHOLE;
                }
                break;
            case Blockers::Between::STOPPED:
                break;
        }
        return SkyOfGroup::Sun::PART;
    }

    Real KnownSky::may_bring(const Square& s, Vec3 normal) {
        const Real reach = std::min(s.reach, Real(1));
        return s.share * std::max((dot(normal, s.middle) + reach) / (1 + reach), Real(0));
    }

    int KnownSky::part_in(const Square& s, Real* within, Real* chance) const {
        Real left = *within * s.share;
        int last = -1;
        for (int r = s.rows[0]; r < s.rows[1]; ++r) {
            for (int c = s.columns[0]; c < s.columns[1]; ++c) {
                const int part = r * parts_.columns + c;
                const Real share = parts_.share[static_cast<std::size_t>(part)];
                if (!(share > 0)) {
                    continue;
                }
                last = part;
                if (left < share) {
                    *within = left / share;
                    *chance *= share / s.share;
                    return part;
                }
                left -= share;
            }
        }
        *within = 1;
        *chance *= parts_.share[static_cast<std::size_t>(last)] / s.share;
        return last;
    }

    SkyOfGroup KnownSky::ask(const Blockers& blockers, std::span<const Vec3> corners, Vec3 normal, int questions,
                             const SkyOfGroup* wider) const {
        SkyOfGroup out;
        out.asked = source_ >= 0 && (wider != nullptr ? wider->asked : questions >= ENOUGH);
        if (out.asked) {
            for (std::size_t k = 0; wider == nullptr && k < parts_.share.size(); ++k) {
                out.in_front +=
                    dot(normal, frame_.to_world_direction(parts_.middle[k])) > 0 ? parts_.share[k] : Real(0);
            }
            std::priority_queue<std::pair<Real, int>> left;
            const auto look = [&](int k) {
                const Real brings = may_bring(square(k), normal);
                if (brings > 0) {
                    left.push({brings, k});
                }
            };
            if (wider != nullptr) {
                out.whole = wider->whole;
                out.in_front = wider->in_front;
                for (const int k : wider->open) {
                    look(k);
                }
            } else {
                for (const int k : largest_) {
                    look(k);
                }
            }
            while (!left.empty()) {
                const int k = left.top().second;
                left.pop();
                const Square& s = square(k);
                if (questions-- <= 0) {
                    out.open.push_back(k);
                    continue;
                }
                const SkyOfGroup::Sun known = ask_cone(blockers, corners, normal, s.edges);
                if (known == SkyOfGroup::Sun::WHOLE) {
                    out.whole.push_back(k);
                } else if (known == SkyOfGroup::Sun::PART) {
                    bool cut = false;
                    for (const int inner : s.inner) {
                        if (inner >= 0) {
                            look(inner);
                            cut = true;
                        }
                    }
                    if (!cut) {
                        out.open.push_back(k);
                    }
                }
            }
        }
        if (sun_ >= 0) {
            out.sun = wider != nullptr && wider->sun != SkyOfGroup::Sun::PART
                          ? wider->sun
                          : ask_cone(blockers, corners, normal, sun_edges_);
        }
        return out;
    }

}  // namespace bolt::front
