#include "bolt/backend/read/front/lamps/known_lamps.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <queue>
#include <tuple>
#include <utility>

#include "bolt/core/frame.hpp"
#include "../../line_keys.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::front {

    using namespace line_keys;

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
        // Where light of the sky was found counts for the tiles so many tiles around as well (a structural count): far
        // openings look alike from there.
        constexpr int AROUND = 3;
        // The part of what was found somewhere that is laid on the eight places beside it: openings hang together.
        constexpr Real SMEAR = 0.5;
        // What a tile one further away counts for one, and the least cosine a part of the sky is given: its middle may
        // lie below the horizon that its border stands above.
        constexpr Real FARTHER = 0.25;
        constexpr Real FLAT = 0.05;
        // Surfaces whose normals have this cosine or more between them look at the same part of the sky.
        constexpr Real ALIKE = 0.9;
        // The lines by which a group tries whether the edge of a shadow passes (a structural count).
        constexpr int TRIAL = 16;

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
                           int sky_draws, bool mirror_images, GroupTrials trials)
        : carrier_(carrier), own_index_(index == nullptr ? std::make_unique<const SourceIndex>(carrier) : nullptr),
          index_(index == nullptr ? own_index_.get() : index), blockers_(carrier), tile_(tile), sky_draws_(sky_draws),
          trials_(trials), connector_(carrier) {
        place_of_.assign(static_cast<std::size_t>(carrier.count()), -1);
        for (std::size_t k = 0; k < connector_.sources().size(); ++k) {
            place_of_[static_cast<std::size_t>(connector_.sources()[k])] = static_cast<int>(k);
        }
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
        if (mirror_images) {
            mirrored_ = std::make_unique<const MirroredLamps>(carrier, flats_);
            if (mirrored_->empty()) {
                mirrored_ = nullptr;
            }
        }
        // (A branch stands behind its two in the index.)
        held_.assign(index_->branches(), 0);
        passes_.assign(index_->branches(), 0);
        for (std::size_t k = 0; k < held_.size(); ++k) {
            const SourceIndex::Branch b = index_->branch(static_cast<int>(k));
            held_[k] = b.left < 0 ? governed_[static_cast<std::size_t>(b.cell)]
                                  : held_[static_cast<std::size_t>(b.left)] + held_[static_cast<std::size_t>(b.right)];
            const bool passes = b.left < 0 ? carrier.cell(b.cell).abilities.has(Ability::PASSES_IN_PART)
                                           : passes_[static_cast<std::size_t>(b.left)] != 0 ||
                                                 passes_[static_cast<std::size_t>(b.right)] != 0;
            passes_[k] = passes ? 1 : 0;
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
        tried += o.tried;
        edges += o.edges;
        beside += o.beside;
        trial_lines += o.trial_lines;
        sky_lines += o.sky_lines;
        sky_found += o.sky_found;
        images += o.images;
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
                    narrower.push_back({g.of, g.cell, g.point, g.normal, g.u, g.v, {}, {}, 0, {}, {}, {}, {}});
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
                    narrower[g].images = groups_[w].images;
                    narrower[g].sky = groups_[w].sky;
                    now[g] = of[w];
                } else {
                    now[g] = known_.list_lamps(&narrower[g], &groups_[w], of[w], saw(narrower[g].cell));
                    known_.ask_sky(&narrower[g], &groups_[w]);
                }
            }
            groups_ = std::move(narrower);
            of = std::move(now);
            if (known_.trials_.edge_draws > 1 || known_.trials_.sky_one_in > 0) {
                try_out(counts);
            }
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
        // Whether the edge of a shadow passes where a group sees a source in part: by TRIAL lines from its events to
        // points of the source, with numbers that nothing else of the events uses, so that how many draws an event then
        // takes knows nothing of these draws.
        void try_out(Counts* counts) {
            std::vector<std::vector<const Landed*>> members(groups_.size());
            for (const At& e : events_) {
                members[static_cast<std::size_t>(e.group)].push_back(e.at);
            }
            ReadStats lines, sky_lines;
            const auto trial = [&](const std::vector<const Landed*>& events, int cell) {
                const int k = known_.place_of_[static_cast<std::size_t>(cell)];
                if (k < 0 || known_.trials_.edge_draws <= 1) {
                    return Trial::NONE;
                }
                // To ask more of so few events costs no more than to try.
                if (static_cast<long>(events.size()) * (known_.trials_.edge_draws - 1) <= TRIAL) {
                    return Trial::FEW;
                }
                counts->tried += 1;
                const Landed& first = *events.front();
                const std::uint64_t key = mix64(first.key ^ mix64(KEY_TRIAL + static_cast<std::uint64_t>(k)));
                const auto number = [&](std::uint64_t purpose) {
                    return keyed_uniform(first.stream, first.sample, key, purpose);
                };
                const Vec2 shift{number(PURPOSE_POINTS), number(PURPOSE_POINTS + 1)};
                bool some = false, none = false;
                for (int j = 0; j < TRIAL && !(some && none); ++j) {
                    // (Golden steps through the events, which stand row by row.)
                    const Landed& at = *events[golden_step(j, events.size())];
                    const auto light = [&](bool clear) {
                        return largest(known_.connector_.connection(at.cell, at.answer, at.point, {1, 1, 1}, key,
                                                                    static_cast<std::size_t>(k),
                                                                    lattice_point(j, shift), &lines, clear));
                    };
                    if (light(true) > 0) {
                        (light(false) > 0 ? some : none) = true;
                    }
                }
                counts->edges += some && none ? 1 : 0;
                return some && none ? Trial::EDGE : Trial::EVEN;
            };
            for (std::size_t g = 0; g < groups_.size(); ++g) {
                LampGroup& group = groups_[g];
                const KnownSky* const sky = known_.sky();
                if (known_.trials_.sky_one_in > 0 && group.sky.asked) {
                    look_for_sky(members[g], &group, &sky_lines);
                }
                if (sky != nullptr && sky->sun() >= 0 && sky->sun_has_disc() &&
                    group.sky.sun == SkyOfGroup::Sun::PART) {
                    group.sky.sun_trial = trial(members[g], sky->sun());
                }
                for (LampGroup::Rest& r : group.rest) {
                    if (known_.trials_.each_lamp && r.cell >= 0) {
                        r.trial = trial(members[g], r.cell);
                    }
                }
            }
            counts->trial_lines += lines.connections;
            counts->sky_lines += sky_lines.connections;
            counts->sky_found += sky_lines.connections - sky_lines.blocked;
        }
        // From which parts of the sky's grid light comes to the group, by one line for so many that its events will
        // send.
        void look_for_sky(const std::vector<const Landed*>& events, LampGroup* group, ReadStats* lines) {
            const KnownSky& sky = *known_.sky();
            const Placement& frame = known_.carrier_.cell(sky.source()).placement;
            const int n = static_cast<int>(events.size()) * known_.sky_draws_ / known_.trials_.sky_one_in;
            const Landed& first = *events.front();
            const std::uint64_t key = mix64(first.key ^ KEY_TRIAL);
            const auto number = [&](std::uint64_t purpose) {
                return keyed_uniform(first.stream, first.sample, key, purpose);
            };
            std::vector<Real> chance;
            Real all = 0;
            for (const int k : group->sky.open) {
                chance.push_back(KnownSky::may_bring(sky.square(k), group->normal));
                all += chance.back();
            }
            if (!(all > 0) || n <= 0) {
                return;
            }
            std::map<int, SkyOfGroup::Looked> looked;
            const Vec2 corner{number(PURPOSE_SKY_POINT), number(PURPOSE_SKY_POINT + 1)};
            at_even_steps(
                chance.size(), [&](std::size_t k) { return chance[k] / all; }, n, number(PURPOSE_SKY_CHOICE),
                [&](int j, std::size_t k, Real within) {
                    const Landed& at = *events[golden_step(j, events.size())];
                    const Vec3 from = frame.to_local(at.point);
                    Real of = chance[k] / all;
                    const int part = sky.part_in(sky.square(group->sky.open[k]), &within, &of);
                    const SourceToward t = sky.parts().toward(from, part, {within, lattice_point(j, corner).y});
                    const long before = lines->connections;
                    const bool through =
                        t.density > 0 && largest(known_.connector_.connect_to(at.cell, at.answer, at.point, {1, 1, 1},
                                                                              key, sky.source(), t, lines)) > 0;
                    // (A line below the event's horizon is none.)
                    if (lines->connections > before) {
                        SkyOfGroup::Looked& l = looked[sky.fine().of(normalize(t.point - from))];
                        l.lines += 1;
                        l.through += through ? 1 : 0;
                    }
                });
            for (const auto& [part, l] : looked) {
                group->sky.looked.push_back({part, l.lines, l.through});
            }
        }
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
        if (trials_.edge_draws > 1) {
            look_beside(wide);
        }
        if (trials_.sky_one_in > 0 && sky_ != nullptr && sky_->source() >= 0) {
            share_openings(wide);
        }
    }

    // An edge that is thin beside a tile may be missed by its few lines; it goes on in the next tile, whose lines find
    // it more often than not.
    void KnownLamps::look_beside(int wide) {
        const auto each_trial = [this](std::vector<LampGroup>* groups, const auto& take) {
            for (LampGroup& g : *groups) {
                if (sky_ != nullptr && sky_->sun() >= 0) {
                    take(sky_->sun(), &g.sky.sun_trial);
                }
                for (LampGroup::Rest& rest : g.rest) {
                    take(rest.cell, &rest.trial);
                }
            }
        };
        const int tiles = static_cast<int>(groups_.size()), high = tiles / wide;
        std::vector<std::vector<int>> edges(groups_.size());
#pragma omp parallel for schedule(static)
        for (int t = 0; t < tiles; ++t) {
            each_trial(&groups_[static_cast<std::size_t>(t)], [&](int cell, const Trial* found) {
                if (*found == Trial::EDGE) {
                    edges[static_cast<std::size_t>(t)].push_back(cell);
                }
            });
        }
        long long beside = 0;
#pragma omp parallel for schedule(static) reduction(+ : beside)
        for (int t = 0; t < tiles; ++t) {
            each_trial(&groups_[static_cast<std::size_t>(t)], [&](int cell, Trial* found) {
                if (*found != Trial::EVEN) {
                    return;
                }
                const int x = t % wide, y = t / wide;
                for (int v = std::max(y - 1, 0); v <= std::min(y + 1, high - 1); ++v) {
                    for (int u = std::max(x - 1, 0); u <= std::min(x + 1, wide - 1); ++u) {
                        const std::vector<int>& there = edges[static_cast<std::size_t>(v * wide + u)];
                        if (std::find(there.begin(), there.end(), cell) != there.end()) {
                            *found = Trial::BESIDE;
                            ++beside;
                            return;
                        }
                    }
                }
            });
        }
        counts_.beside += beside;
    }

    void KnownLamps::share_openings(int wide) {
        const BroadParts &fine = sky_->fine(), &parts = sky_->parts();
        const Placement& frame = carrier_.cell(sky_->source()).placement;
        const int tiles = static_cast<int>(groups_.size()), high = tiles / wide, rows = fine.rows,
                  columns = fine.columns;
        std::vector<int> part_of(fine.share.size());
        std::transform(fine.middle.begin(), fine.middle.end(), part_of.begin(), [&](Vec3 d) { return parts.of(d); });
#pragma omp parallel
        {
            std::vector<Vec2> noted, laid;  // by part: the lines, and those that came through
            std::vector<char> open;
#pragma omp for schedule(dynamic, 16)
            for (int t = 0; t < tiles; ++t) {
                for (LampGroup& g : groups_[static_cast<std::size_t>(t)]) {
                    if (!g.sky.asked) {
                        continue;
                    }
                    noted.assign(fine.share.size(), {0, 0});
                    const int x = t % wide, y = t / wide;
                    for (int v = std::max(y - AROUND, 0); v <= std::min(y + AROUND, high - 1); ++v) {
                        for (int u = std::max(x - AROUND, 0); u <= std::min(x + AROUND, wide - 1); ++u) {
                            // A near opening stands elsewhere from the next tiles: they count the less the farther.
                            const Real weight =
                                std::pow(FARTHER, static_cast<Real>(std::max(std::abs(u - x), std::abs(v - y))));
                            for (const LampGroup& o : groups_[static_cast<std::size_t>(v * wide + u)]) {
                                if (o.sky.looked.empty() || dot(o.normal, g.normal) < ALIKE) {
                                    continue;
                                }
                                for (const SkyOfGroup::Looked& l : o.sky.looked) {
                                    Vec2& at = noted[static_cast<std::size_t>(l.part)];
                                    at = at + Vec2{weight * static_cast<Real>(l.lines),
                                                   weight * static_cast<Real>(l.through)};
                                }
                            }
                        }
                    }
                    // Half of each stays, the other half is laid on the eight places beside.
                    laid.assign(fine.share.size(), {0, 0});
                    for (std::size_t k = 0; k < noted.size(); ++k) {
                        if (!(noted[k].x > 0)) {
                            continue;
                        }
                        const int row = static_cast<int>(k) / columns, column = static_cast<int>(k) % columns;
                        laid[k] = laid[k] + (1 - SMEAR - SMEAR / 8) * noted[k];
                        for (int a = std::max(row - 1, 0); a <= std::min(row + 1, rows - 1); ++a) {
                            for (int b = column - 1; b <= column + 1; ++b) {
                                Vec2& at = laid[static_cast<std::size_t>(a * columns + (b + columns) % columns)];
                                at = at + (SMEAR / 8) * noted[k];
                            }
                        }
                    }
                    // Of these what lies in the group's own squares in doubt.
                    open.assign(parts.share.size(), 0);
                    for (const int k : g.sky.open) {
                        const KnownSky::Square& s = sky_->square(k);
                        for (int a = s.rows[0]; a < s.rows[1]; ++a) {
                            std::fill_n(open.begin() + a * parts.columns + s.columns[0], s.columns[1] - s.columns[0],
                                        1);
                        }
                    }
                    // What a part would bring, times the root of the share of the lines toward it that came through: a
                    // draw there is all or nothing, and by the root the scatter is the least.
                    Real all = 0;
                    for (std::size_t k = 0; k < laid.size(); ++k) {
                        const Real cosine = dot(g.normal, frame.to_world_direction(fine.middle[k]));
                        const Real share =
                            laid[k].y > 0 && open[static_cast<std::size_t>(part_of[k])] != 0
                                ? fine.share[k] * std::max(cosine, FLAT) * std::sqrt(laid[k].y / laid[k].x)
                                : Real(0);
                        if (share > 0) {
                            g.sky.found.push_back({static_cast<int>(k), share});
                            all += share;
                        }
                    }
                    for (SkyOfGroup::Found& f : g.sky.found) {
                        f.share /= all;
                    }
                }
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
        if (mirrored_ != nullptr) {
            group->images = mirrored_->of(corners, group->normal, wider == nullptr ? nullptr : &wider->images);
            counts.images = static_cast<long long>(group->images.size());
        }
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
            // A closed node, and a branch that holds one, is asked about by the wide tile alone: a narrower one seldom
            // knows more.
            if (wider != nullptr && passes_[static_cast<std::size_t>(node)] != 0) {
                in_part();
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
        if (counts_.tried > 0) {
            out += "; of " + std::to_string(counts_.tried) + " sources in part " + share(counts_.edges, counts_.tried) +
                   "found with an edge, " + share(counts_.beside, counts_.tried) + "beside one, by " +
                   std::to_string(counts_.trial_lines) + " lines";
        }
        if (counts_.sky_lines > 0) {
            out += "; of " + std::to_string(counts_.sky_lines) + " lines that looked for openings to the sky " +
                   share(counts_.sky_found, counts_.sky_lines) + "came through";
        }
        if (mirrored_ != nullptr) {
            out += "; " + std::to_string(counts_.images) + " of a group and a lamp in a flat mirror";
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
