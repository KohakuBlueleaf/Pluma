#include "bolt/backend/read/front/known_lamps.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <queue>
#include <tuple>
#include <utility>

#include "bolt/core/frame.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::front {

    namespace {

        // Where an event may take every lamp, or few of them: the entries of a list (a structural count).
        constexpr int LEAST_LIST = 64;
        // A wide tile is as many tiles a side as this (a structural count).
        constexpr int WIDE = 4;
        // More polygons than this are not asked for one by one whether all are hidden (a structural count).
        constexpr std::size_t MANY = 8;
        // What a question about a square of the sky costs, in lines of sight: a group asks no more of them than its
        // events would send lines.
        constexpr long QUESTION = 16;

        std::array<Vec3, 8> corners_of(Vec3 lo, Vec3 hi) {
            std::array<Vec3, 8> out;
            for (std::size_t k = 0; k < out.size(); ++k) {
                out[k] = {(k & 1) != 0 ? hi.x : lo.x, (k & 2) != 0 ? hi.y : lo.y, (k & 4) != 0 ? hi.z : lo.z};
            }
            return out;
        }

        std::vector<Vec3> corners_of(const LampGroup& g) {
            const auto at = [&](Real s, Real t) { return g.point + s * g.u + t * g.v; };
            if (g.lo.x == g.hi.x && g.lo.y == g.hi.y) {
                return {at(g.lo.x, g.lo.y)};
            }
            return {at(g.lo.x, g.lo.y), at(g.hi.x, g.lo.y), at(g.hi.x, g.hi.y), at(g.lo.x, g.hi.y)};
        }

        Vec3 middle_of(const LampGroup& g) {
            return g.point + (Real(0.5) * (g.lo.x + g.hi.x)) * g.u + (Real(0.5) * (g.lo.y + g.hi.y)) * g.v;
        }

        bool on_plane_of(const LampGroup& g, int cell, Vec3 point, Vec3 normal) {
            return g.cell == cell && 1 - dot(g.normal, normal) <= numerics().plane_group_normal &&
                   std::abs(dot(g.normal, point - g.point)) <= Blockers::touch(std::array{point});
        }

        Vec2 place_in(const LampGroup& g, Vec3 point) {
            return {dot(g.u, point - g.point), dot(g.v, point - g.point)};
        }

    }  // namespace

    KnownLamps::KnownLamps(const Carrier& carrier, const SourceIndex* index, int tile, int spent, int sky_rows,
                           int sky_draws)
        : carrier_(carrier), own_index_(index == nullptr ? std::make_unique<const SourceIndex>(carrier) : nullptr),
          index_(index == nullptr ? own_index_.get() : index), blockers_(carrier), tile_(tile), sky_draws_(sky_draws) {
        if (sky_rows > 0) {
            sky_ = std::make_unique<const KnownSky>(carrier, sky_rows);
        }
        longest_ = spent > 0 ? static_cast<std::size_t>(std::max(spent, LEAST_LIST)) : index_->lamps();
        const auto cells = static_cast<std::size_t>(carrier.count());
        governed_.assign(cells, 0);
        flats_.resize(cells);
        boxes_.resize(cells);
        for (std::size_t c = 0; c < cells; ++c) {
            const UnifiedCell& cell = carrier.cell(static_cast<int>(c));
            if (index_->holds(static_cast<int>(c)) && cell.source.toward && has_extent_alone(cell.source)) {
                governed_[c] = 1;
                flats_[c] = even_flats(cell);
                Box3 box = empty_box();
                for (const EvenFlat& flat : flats_[c]) {
                    for (const Vec3 p : flat.corners) {
                        widen(&box, p);
                    }
                }
                boxes_[c] = corners_of(box.lo, box.hi);
            }
        }
        // (A branch stands behind its two in the index.)
        held_.assign(index_->branches(), 0);
        for (std::size_t k = 0; k < held_.size(); ++k) {
            const SourceIndex::Branch b = index_->branch(static_cast<int>(k));
            held_[k] = b.left < 0 ? governed_[static_cast<std::size_t>(b.cell)]
                                  : held_[static_cast<std::size_t>(b.left)] + held_[static_cast<std::size_t>(b.right)];
        }
    }

    bool KnownLamps::may_join(const Landed& at) const {
        const Vec3 n = at.answer.visibility.geometric_normal;
        return at.answer.front_side_only && !at.answer.handle.collision && length(n) > 0 &&
               static_cast<bool>(carrier_.cell(at.cell).rays.kernel);
    }

    void KnownLamps::Counts::add(const Counts& o) {
        groups += o.groups;
        events += o.events;
        whole += o.whole;
        hidden += o.hidden;
        dark += o.dark;
        part += o.part;
        sky_whole += o.sky_whole;
        sky_part += o.sky_part;
        sun_whole += o.sun_whole;
        sun_part += o.sun_part;
    }

    class KnownLamps::Tile {
    public:
        explicit Tile(const KnownLamps& known) : known_(known) {}

        void clear() {
            groups_.clear();
            events_.clear();
            met_.clear();
        }
        // An event at the pixel (x, y) of the wide tile.
        void add(Landed* at, int x, int y) {
            const Vec3 n =
                known_.carrier_.cell(at->cell).placement.to_world_direction(at->answer.visibility.geometric_normal);
            // The group of the plane of a surface that was met before is known.
            const auto [seen, first] =
                met_.try_emplace({at->cell, at->answer.visibility.side, at->answer.visibility.key}, 0);
            if (first) {
                const auto found = std::find_if(groups_.begin(), groups_.end(), [&](const LampGroup& g) {
                    return on_plane_of(g, at->cell, at->point, n);
                });
                seen->second = static_cast<int>(found - groups_.begin());
                if (found == groups_.end()) {
                    LampGroup made;
                    made.of = &known_;
                    made.cell = at->cell;
                    made.point = at->point;
                    made.normal = n;
                    std::tie(made.u, made.v) = across(n);
                    groups_.push_back(std::move(made));
                }
            }
            take_in(&groups_[static_cast<std::size_t>(seen->second)], at->point);
            events_.push_back({at, x, y, seen->second});
        }
        // The lists of all groups, from the widest to those of the tiles, which are put to `tiles(x, y)`, x and y
        // counting tiles inside the wide one; and the events are told theirs.
        template <class Tiles>
        void learn(const std::unordered_map<int, std::vector<int>>* seen, const Tiles& tiles, Counts* counts) {
            const auto saw = [&](int cell) -> const std::vector<int>* {
                if (seen == nullptr) {
                    return nullptr;
                }
                const auto found = seen->find(cell);
                return found == seen->end() ? nullptr : &found->second;
            };
            std::vector<Counts> of(groups_.size());
            for (std::size_t g = 0; g < groups_.size(); ++g) {
                of[g] = known_.list_lamps(&groups_[g], nullptr, {}, saw(groups_[g].cell));
                known_.ask_sky(&groups_[g], nullptr);
            }
            // The events of a group that lie in one tile.
            std::vector<LampGroup> narrower;
            std::vector<int> from;
            std::map<std::array<int, 3>, int> places;
            for (At& e : events_) {
                const auto [place, first] = places.try_emplace({e.x / known_.tile_, e.y / known_.tile_, e.group},
                                                               static_cast<int>(narrower.size()));
                if (first) {
                    const LampGroup& g = groups_[static_cast<std::size_t>(e.group)];
                    narrower.push_back({g.of, g.cell, g.point, g.normal, g.u, g.v, {}, {}, 0, {}, {}, {}});
                    from.push_back(e.group);
                }
                e.group = place->second;
                take_in(&narrower[static_cast<std::size_t>(e.group)], e.at->point);
            }
            std::vector<Counts> now(narrower.size());
            for (std::size_t g = 0; g < narrower.size(); ++g) {
                const auto w = static_cast<std::size_t>(from[g]);
                if (narrower[g].events == groups_[w].events) {
                    narrower[g].whole = groups_[w].whole;
                    narrower[g].rest = groups_[w].rest;
                    narrower[g].sky = groups_[w].sky;
                    now[g] = of[w];
                } else {
                    now[g] = known_.list_lamps(&narrower[g], &groups_[w], of[w], saw(narrower[g].cell));
                    known_.ask_sky(&narrower[g], &groups_[w]);
                }
            }
            groups_ = std::move(narrower);
            of = std::move(now);
            for (const LampGroup& g : groups_) {
                known_.count_sky(g, counts);
            }
            std::vector<std::pair<std::vector<LampGroup>*, std::size_t>> stands(groups_.size(), {nullptr, 0});
            for (const At& e : events_) {
                auto& [tile, place] = stands[static_cast<std::size_t>(e.group)];
                if (tile == nullptr) {
                    tile = &tiles(e.x / known_.tile_, e.y / known_.tile_);
                    place = tile->size();
                    tile->push_back(std::move(groups_[static_cast<std::size_t>(e.group)]));
                }
            }
            for (const At& e : events_) {
                const auto& [tile, place] = stands[static_cast<std::size_t>(e.group)];
                e.at->group = &(*tile)[place];
            }
            for (const Counts& c : of) {
                counts->add(c);
            }
        }

    private:
        struct At {
            Landed* at = nullptr;
            int x = 0, y = 0, group = 0;
        };
        static void take_in(LampGroup* g, Vec3 point) {
            const Vec2 s = place_in(*g, point);
            const bool first = g->events == 0;
            g->lo = first ? s : Vec2{std::min(g->lo.x, s.x), std::min(g->lo.y, s.y)};
            g->hi = first ? s : Vec2{std::max(g->hi.x, s.x), std::max(g->hi.y, s.y)};
            ++g->events;
        }

        const KnownLamps& known_;
        std::vector<LampGroup> groups_;
        std::vector<At> events_;
        // By cell, side and surface: the group.
        std::map<std::tuple<int, int, std::uint64_t>, int> met_;
    };

    void KnownLamps::learn(std::vector<Landing>& landings, int width, int lines, int block,
                           const std::unordered_map<int, std::vector<int>>* seen) {
        width_ = width;
        const int pixels = static_cast<int>(landings.empty() ? 0 : landings.size() - 1) * block +
                           static_cast<int>(landings.empty() ? 0 : landings.back().first_event.size()) / lines;
        const int rows = (pixels + width - 1) / width, wide = (width + tile_ - 1) / tile_, side = WIDE * tile_,
                  across = (width + side - 1) / side, tiles = across * ((rows + side - 1) / side);
        groups_.assign(static_cast<std::size_t>(wide) * static_cast<std::size_t>((rows + tile_ - 1) / tile_), {});
#pragma omp parallel
        {
            Tile tile(*this);
            std::vector<Vec3> alone;
            Counts counts;
#pragma omp for schedule(dynamic, 1)
            for (int t = 0; t < tiles; ++t) {
                tile.clear();
                const int x0 = (t % across) * side, y0 = (t / across) * side;
                for (int k = 0; k < side * side; ++k) {
                    const int x = x0 + k % side, y = y0 + k / side, p = y * width + x;
                    if (x >= width || p >= pixels) {
                        continue;
                    }
                    Landing& landing = landings[static_cast<std::size_t>(p / block)];
                    const auto first = static_cast<std::size_t>(p % block) * static_cast<std::size_t>(lines);
                    for (std::size_t e = landing.first_event[first];
                         e < landing.events_end(first + static_cast<std::size_t>(lines) - 1); ++e) {
                        if (may_join(landing.events[e])) {
                            tile.add(&landing.events[e], x - x0, y - y0);
                        } else {
                            alone.push_back(landing.events[e].point);
                        }
                    }
                }
                tile.learn(
                    seen,
                    [&](int x, int y) -> std::vector<LampGroup>& {
                        return groups_[static_cast<std::size_t>((y0 / tile_ + y) * wide + x0 / tile_ + x)];
                    },
                    &counts);
            }
#pragma omp critical(bolt_known_lamps)
            {
                alone_.insert(alone_.end(), alone.begin(), alone.end());
                counts_.add(counts);
            }
        }
    }

    bool KnownLamps::nothing_of(const LampGroup& group, const std::vector<Vec3>& corners, int node, bool* dark) const {
        const SourceIndex::Branch b = index_->branch(node);
        const std::array<Vec3, 8> box = corners_of(b.lo, b.hi);
        const Real touch = Blockers::touch(box);
        *dark =
            std::all_of(box.begin(), box.end(), [&](Vec3 p) { return dot(group.normal, p - group.point) <= touch; });
        return *dark || blockers_.between(corners, box) == Blockers::Between::HIDDEN;
    }

    KnownLamps::Known KnownLamps::of_lamp(const LampGroup& group, const std::vector<Vec3>& corners, int cell,
                                          bool* dark) const {
        int whole = 0, hidden = 0;
        const auto c = static_cast<std::size_t>(cell);
        // A lamp of many polygons is hidden as the box about them or not at all.
        if (flats_[c].size() > MANY && blockers_.between(corners, boxes_[c]) == Blockers::Between::HIDDEN) {
            *dark = false;
            return Known::NONE;
        }
        for (const EvenFlat& flat : flats_[c]) {
            const Real touch = std::max(Blockers::touch(corners), Blockers::touch(flat.corners));
            Real least = dot(flat.normal, corners.front() - flat.corners.front()), most = least;
            for (const Vec3 p : corners) {
                const Real h = dot(flat.normal, p - flat.corners.front());
                least = std::min(least, h);
                most = std::max(most, h);
            }
            if (most <= touch) {
                continue;
            }
            const std::vector<Vec3> ahead = in_front(flat.corners, group.point, group.normal);
            if (std::none_of(ahead.begin(), ahead.end(),
                             [&](Vec3 p) { return dot(group.normal, p - group.point) > touch; })) {
                continue;
            }
            if (least < -touch) {
                return Known::PART;
            }
            switch (blockers_.between(corners, ahead)) {
                case Blockers::Between::HIDDEN:
                    if (flats_[c].size() > MANY) {
                        return Known::PART;
                    }
                    ++hidden;
                    break;
                case Blockers::Between::STOPPED:
                    return Known::PART;
                case Blockers::Between::OPEN:
                    if (hidden > 0 || !blockers_.clear(Shaft(corners, group.normal, ahead, flat.normal, touch))) {
                        return Known::PART;
                    }
                    ++whole;
                    break;
            }
            if (whole > 0 && hidden > 0) {
                return Known::PART;
            }
        }
        *dark = whole == 0 && hidden == 0;
        return whole > 0 ? Known::WHOLE : Known::NONE;
    }

    KnownLamps::Counts KnownLamps::list_lamps(LampGroup* group, const LampGroup* wider, const Counts& of_wider,
                                              const std::vector<int>* seen) const {
        Counts counts;
        counts.groups = 1;
        counts.events = group->events;
        const std::vector<Vec3> corners = corners_of(*group);
        const Vec3 centre = middle_of(*group);
        const Real reach = Real(0.5) * std::hypot(group->hi.x - group->lo.x, group->hi.y - group->lo.y);
        std::priority_queue<std::pair<Real, int>> open;
        const auto look = [&](int node) {
            const int held = held_[static_cast<std::size_t>(node)];
            if (held == 0) {
                return;
            }
            const Real bound = index_->bound_of_branch(node, centre, reach, group->normal);
            if (bound > 0) {
                open.push({bound, node});
            } else {
                counts.dark += held;
            }
        };
        if (wider != nullptr) {
            group->whole = wider->whole;
            counts.whole = of_wider.whole;
            counts.hidden = of_wider.hidden;
            counts.dark = of_wider.dark;
            for (const LampGroup::Rest& r : wider->rest) {
                look(r.node);
            }
        } else if (index_->root() >= 0) {
            look(index_->root());
        }
        while (!open.empty()) {
            const int node = open.top().second;
            const std::size_t entries = group->whole.size() + group->rest.size() + open.size();
            open.pop();
            const int held = held_[static_cast<std::size_t>(node)];
            const SourceIndex::Branch b = index_->branch(node);
            // A lamp of even flats is judged by them; another, and a branch the list has no room to open, by its box.
            const bool by_flats = b.left < 0 && !flats_[static_cast<std::size_t>(b.cell)].empty();
            const auto in_part = [&] {
                const bool saw =
                    b.left < 0 && seen != nullptr && std::binary_search(seen->begin(), seen->end(), b.cell);
                group->rest.push_back({node, b.left < 0 ? b.cell : -1, saw,
                                       by_flats ? &flats_[static_cast<std::size_t>(b.cell)] : nullptr});
                counts.part += held;
            };
            bool dark = false;
            if (b.left >= 0 && entries < longest_) {
                look(b.left);
                look(b.right);
                continue;
            }
            if (!by_flats && nothing_of(*group, corners, node, &dark)) {
                (dark ? counts.dark : counts.hidden) += held;
                continue;
            }
            if (b.left >= 0) {
                in_part();
                continue;
            }
            const std::vector<EvenFlat>& flats = flats_[static_cast<std::size_t>(b.cell)];
            const Known known = !by_flats ? Known::PART : of_lamp(*group, corners, b.cell, &dark);
            if (known == Known::NONE) {
                (dark ? counts.dark : counts.hidden) += 1;
            } else if (known == Known::WHOLE) {
                group->whole.push_back({b.cell, &flats});
                counts.whole += 1;
            } else {
                in_part();
            }
        }
        return counts;
    }

    void KnownLamps::ask_sky(LampGroup* group, const LampGroup* wider) const {
        if (sky_ != nullptr) {
            const long questions = std::max(group->events * sky_draws_ / QUESTION, 1L);
            group->sky = sky_->ask(blockers_, corners_of(*group), group->normal, static_cast<int>(questions),
                                   wider == nullptr ? nullptr : &wider->sky);
        }
    }

    void KnownLamps::count_sky(const LampGroup& group, Counts* counts) const {
        if (sky_ == nullptr) {
            return;
        }
        for (const int k : group.sky.whole) {
            const KnownSky::Square& s = sky_->square(k);
            counts->sky_whole += static_cast<long long>(s.rows[1] - s.rows[0]) * (s.columns[1] - s.columns[0]);
        }
        for (const int k : group.sky.open) {
            const KnownSky::Square& s = sky_->square(k);
            counts->sky_part += static_cast<long long>(s.rows[1] - s.rows[0]) * (s.columns[1] - s.columns[0]);
        }
        if (sky_->sun() >= 0) {
            counts->sun_whole += group.sky.sun == SkyOfGroup::Sun::WHOLE ? 1 : 0;
            counts->sun_part += group.sky.sun == SkyOfGroup::Sun::PART ? 1 : 0;
        }
    }

    const LampGroup* KnownLamps::find(int pixel, const Landed& at) const {
        if (!may_join(at)) {
            return nullptr;
        }
        const int wide = (width_ + tile_ - 1) / tile_, t = pixel / width_ / tile_ * wide + pixel % width_ / tile_;
        const Vec3 n = carrier_.cell(at.cell).placement.to_world_direction(at.answer.visibility.geometric_normal);
        const Real touch = Blockers::touch(std::array{at.point});
        for (const LampGroup& g : groups_[static_cast<std::size_t>(t)]) {
            const Vec2 s = place_in(g, at.point);
            if (s.x >= g.lo.x - touch && s.x <= g.hi.x + touch && s.y >= g.lo.y - touch && s.y <= g.hi.y + touch &&
                on_plane_of(g, at.cell, at.point, n)) {
                return &g;
            }
        }
        return nullptr;
    }

    void KnownLamps::recognise(int pixel, Landing& landing) const {
        for (Landed& at : landing.events) {
            at.group = find(pixel, at);
        }
    }

    std::map<int, long> KnownLamps::in_part(bool all, Real share) const {
        std::map<int, long> out;
        for (const std::vector<LampGroup>& groups : groups_) {
            for (const LampGroup& g : groups) {
                const Vec3 centre = middle_of(g);
                for (const LampGroup::Rest& r : g.rest) {
                    if (r.cell >= 0 && (all || index_->is_near(r.node, centre, g.normal, share * 2 * PI))) {
                        out[r.cell] += g.events;
                    }
                }
            }
        }
        return out;
    }

    std::string KnownLamps::report() const {
        const long long pairs = counts_.whole + counts_.hidden + counts_.dark + counts_.part;
        const auto share = [](long long n, long long all) {
            return std::to_string(all > 0 ? (1000 * n + all / 2) / all : 0) + " per mille ";
        };
        std::string out = "known lamps: " + std::to_string(counts_.groups) + " groups of " +
                          std::to_string(counts_.events) + " events, " + std::to_string(alone_.size()) + " alone";
        if (pairs > 0) {
            out += "; of " + std::to_string(pairs) + " pairs of a group and a lamp " + share(counts_.dark, pairs) +
                   "turned away, " + share(counts_.hidden, pairs) + "hidden, " + share(counts_.whole, pairs) +
                   "seen whole, " + share(counts_.part, pairs) + "in part";
        }
        if (sky_ != nullptr && sky_->source() >= 0) {
            const long long parts = counts_.groups * static_cast<long long>(sky_->parts().share.size());
            out += "; of the sky's parts " + share(counts_.sky_whole, parts) + "seen whole, " +
                   share(counts_.sky_part, parts) + "in part";
        }
        if (sky_ != nullptr && sky_->sun() >= 0) {
            out += "; the sun " + share(counts_.sun_whole, counts_.groups) + "whole, " +
                   share(counts_.sun_part, counts_.groups) + "in part";
        }
        return out + "\n";
    }

}  // namespace bolt::front
