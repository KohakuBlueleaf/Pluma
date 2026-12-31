#include "bolt/backend/read/front/lamps/lamps.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <iterator>
#include <limits>
#include <numeric>
#include <stdexcept>

#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/backend/read/front/heard.hpp"
#include "bolt/backend/read/front/lamps/sky_seen.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/frame.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"

#include "../../line_keys.hpp"

namespace bolt::front {

    using namespace line_keys;

    namespace {

        // So few draws still come upon a weak source often enough where little is in doubt (a structural count).
        constexpr int LEAST_DRAWS = 4;
        // The share of the draws of the sky in doubt that go to where the tiles found light. The others keep the grain
        // low where they missed some: with more the misses come back as bright dots.
        constexpr Real FOUND_SHARE = 0.75;
        // The candidates among the lamps for one line of an event that knows nothing of them (a structural count).
        constexpr int CANDIDATES = 4;
        // One in so many of the draws of the sky goes along the event's own law where that is not Lambert's (a
        // structural count).
        constexpr int OWN_LAW = 3;
        // How often the lattice of an event's narrow lobes is laid to look for the sky, and the draws among its lines
        // each time (structural counts).
        constexpr int LOBE_LATTICES = 2, LOBE_DRAWS = 8;
        // The tangent of the angle to the normal of the flattest directions a response is asked along for its least.
        constexpr Real SLANT = 4;

        // The least, by channel, of a response over its cosine to `normal` along the directions given to it, those
        // above both horizons. Taken for all of a source it leaves a rest that is not negative wherever the response
        // over the cosine has no hollow between them.
        template <class Response> class LeastOverCosine {
        public:
            LeastOverCosine(const Response& response, Vec3 normal, Vec3 ground)
                : response_(response), normal_(normal), ground_(ground) {}
            void take(Vec3 w) {
                const Real cosine = dot(normal_, w);
                if (!(cosine > numerics().shaft_touch) || !(dot(ground_, w) > 0)) {
                    return;
                }
                const Colour c = (1 / cosine) * response_(w);
                least_ = any_ ? Colour{std::min(least_.x, c.x), std::min(least_.y, c.y), std::min(least_.z, c.z)} : c;
                any_ = true;
            }
            Colour least() const { return any_ ? least_ : Colour{}; }

        private:
            const Response& response_;
            const Vec3 normal_, ground_;
            Colour least_{};
            bool any_ = false;
        };

        // Makes a connection and tells of it where someone listens. (An answer of zero without a line is no
        // connection.)
        template <class Connect>
        Colour connected(ReadStats& stats, HeardDraw::Kind kind, int lamp, Vec2 point, Real probability,
                         const Connect& connect) {
            const long blocked = stats.blocked;
            const Colour light = connect();
            if (stats.heard != nullptr) {
                stats.heard->draws.push_back(
                    {stats.heard->event, kind, lamp, point, probability, light, stats.blocked > blocked});
            }
            return light;
        }

        // Tells of a direction toward the sky where someone listens. `lines`: the connections before it.
        Colour told(ReadStats& stats, HeardSky::Kind kind, Vec3 direction, Real expected, long lines, long blocked,
                    Colour light) {
            if (stats.heard != nullptr) {
                stats.heard->sky.push_back({stats.heard->event, kind, direction, expected, light,
                                            stats.connections > lines, stats.blocked > blocked});
            }
            return light;
        }

    }  // namespace

    std::vector<int> surface_sources(const Carrier& carrier) {
        std::vector<int> out;
        for (int i = 0; i < carrier.count(); ++i) {
            const UnifiedCell& c = carrier.cell(i);
            // (What stands in the place of a cell that is not there: no line comes to it.)
            if (!c.geometry.has_region() && !c.abilities.has(Ability::EMPTY)) {
                continue;
            }
            if (!c.rays.present() || !c.rays.transmit || c.declaration.gives == Gives::FIELD_ONLY ||
                // (Through a cell that light passes in part, a closed node, a line goes on straight with the share that
                // a connection takes there too, so the two part a lamp's light as they do past a cell that is not met.)
                !(c.abilities.has(Ability::EMPTY) || c.abilities.has(Ability::PASSES_UNCHANGED) ||
                  c.abilities.has(Ability::PASSES_IN_PART)) ||
                (c.rays.holds_medium && c.rays.holds_medium())) {
                return {};
            }
            if (c.source.toward_complete && c.source.toward && c.source.toward_density_lower && !c.source.sky &&
                !c.abilities.has(Ability::EMPTY)) {
                out.push_back(i);
            }
        }
        return out;
    }

    int drawable_lamps(const Carrier& carrier, const SourceIndex& index) {
        int count = 0;
        for (int c = 0; c < carrier.count(); ++c) {
            const Source& source = carrier.cell(c).source;
            count += source.toward && index.holds(c) && has_extent_alone(source) ? 1 : 0;
        }
        return count;
    }

    bool takes_each_lamp(const Carrier& carrier, const ReadOptions& options, const LampIndex* index) {
        return options.lamp_draws <= 0 || (index != nullptr && index->index != nullptr && !index->drawn &&
                                           drawable_lamps(carrier, *index->index) <= options.lamp_draws);
    }

    Real Event::uniform(std::uint64_t purpose) const {
        return keyed_uniform(stream, sample, key, purpose);
    }

    Lamps::Lamps(const Carrier& carrier, const LightMaps& maps, const ReadOptions& options, const LampIndex* index)
        : carrier_(carrier), maps_(maps), options_(options),
          connector_(carrier, index == nullptr ? nullptr : index->sky),
          surfaces_(options.lobe_lamps ? surface_sources(carrier) : std::vector<int>{}),
          by_maps_(options.arrival == ArrivalMode::MAP && !maps.mapped_cells().empty()) {
        if (by_maps_) {
            mapped_ = maps.mapped_cells();
        }
        seen_sky_ = index == nullptr ? nullptr : index->sky;
        for (int c = 0; c < carrier.count(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            if (cell.abilities.has(Ability::EMPTY) && cell.rays.present() && cell.source.toward_broad_parts) {
                empty_ = c;
                sky_along_ = cell.source.toward_broad_parts(1).along;
            }
        }
        for (std::size_t k = 0; k < connector_.sources().size(); ++k) {
            has_broad_ = has_broad_ || connector_.parts(k, false).broad;
        }
        if (options.lamp_draws <= 0) {
            return;
        }
        if (index == nullptr || index->index == nullptr) {
            throw std::invalid_argument("read: lamps are drawn from an index, and none is given");
        }
        int count = 0;
        place_of_.assign(static_cast<std::size_t>(carrier.count()), -1);
        const std::vector<int>& sources = connector_.sources();
        for (std::size_t k = 0; k < sources.size(); ++k) {
            if (index->index->holds(sources[k]) && has_extent_alone(carrier.cell(sources[k]).source)) {
                place_of_[static_cast<std::size_t>(sources[k])] = static_cast<int>(k);
                ++count;
            } else {
                others_.push_back(k);
                if (by_maps_ && maps.mapped(sources[k])) {
                    other_maps_.push_back(sources[k]);
                }
            }
        }
        // Where there are no more lamps than an event may spend connections on, it takes each of them once.
        index_ = index->drawn || count > options.lamp_draws ? index : nullptr;
    }

    bool Lamps::mapped(int cell) const {
        const std::vector<int>& cells = maps_.mapped_cells();
        return std::find(cells.begin(), cells.end(), cell) != cells.end();
    }

    bool Lamps::shared(int cell) const {
        return std::binary_search(surfaces_.begin(), surfaces_.end(), cell);
    }

    bool Lamps::by_map(const Event& e, int cell) const {
        return by_maps_ && maps_.mapped(cell) && (e.group == nullptr || !e.group->of->governs(cell));
    }

    bool Lamps::at_edge(const Event& e, int cell) {
        if (e.group == nullptr) {
            return false;
        }
        const KnownSky* const sky = e.group->of->sky();
        if (sky != nullptr && sky->sun() == cell) {
            return on_edge(e.group->sky.sun_trial);
        }
        return std::any_of(e.group->rest.begin(), e.group->rest.end(),
                           [cell](const LampGroup::Rest& r) { return r.cell == cell && on_edge(r.trial); });
    }

    Colour Lamps::one_source(const Event& e, std::size_t k, ReadStats& stats, bool& random, bool with_broad,
                             int least) const {
        const Colour unit{1.0, 1.0, 1.0};
        int draws = std::max(options_.g_direct * options_.g_direct, least);
        const int cell = connector_.sources()[k];
        const Real ou = e.uniform(purpose_points(k)), ov = e.uniform(purpose_points(k) + 1);
        // A sun is known to the event's group by itself.
        const bool sun = e.group != nullptr && e.group->of->sky() != nullptr && e.group->of->sky()->sun() == cell;
        // On the edge of a shadow, as wide as the source seems, one draw is all or nothing.
        const bool edge = at_edge(e, cell);
        const bool skip = by_map(e, cell);
        // A broad part that no pencil represents has its own draws, whether a map or a connection takes the rest.
        const Connector::Parts parts = connector_.parts(k, skip);
        Colour broad{};
        if (parts.broad) {
            random = true;
            if (with_broad) {
                broad = broad_part(e, k, Vec2{ou, ov}, stats);
            }
        }
        if (!parts.one) {
            return broad;  // The maps hold the rest, or there is none.
        }
        if (sun && e.group->sky.sun == SkyOfGroup::Sun::HIDDEN) {
            return broad;
        }
        const bool clear = sun && e.group->sky.sun == SkyOfGroup::Sun::WHOLE;
        if (edge) {
            draws = std::max(draws, options_.part_draws);
        }
        Colour sum{};
        for (int j = 0; j < draws; ++j) {
            const Vec2 u = lattice_point(j, Vec2{ou + Real(0.5), ov + Real(0.5)});
            sum = sum + connected(stats, HeardDraw::Kind::NEAR, cell, u, Real(1), [&] {
                      return connector_.connection(e.cell, e.answer, e.point, unit, e.key, k, u, &stats, clear);
                  });
        }
        // A lattice of connections is a keyed part, which the repetitions measure; a map is exact.
        random = true;
        return broad + (Real(1) / static_cast<Real>(draws)) * sum;
    }

    Colour Lamps::at_camera_event(const Event& e, const SkyEvent* sky, ReadStats& stats, bool& random, bool broad,
                                  Fixed* fixed) const {
        if (index_ != nullptr) {
            return by_place(e, sky, stats, random, broad, true);
        }
        Real whole = 0;
        Colour all = seen_whole(e, stats, random, &whole);
        for (std::size_t k = 0; k < connector_.sources().size(); ++k) {
            const int cell = connector_.sources()[k];
            if (!settled(e, cell)) {
                const bool lamp = has_extent_alone(carrier_.cell(cell).source);
                all = all + one_source(e, k, stats, random, broad, lamp ? LEAST_DRAWS : 1);
            }
        }
        all = all + by_mirrors(e, stats, random);
        if (by_maps_ && fixed != nullptr && fixed->known) {
            return all + fixed->light;
        }
        if (by_maps_) {
            // Those that the group's lists do not speak of; one_source took the others.
            thread_local std::vector<int> open;
            if (e.group != nullptr) {
                open.clear();
                std::copy_if(mapped_.begin(), mapped_.end(), std::back_inserter(open),
                             [&](int cell) { return by_map(e, cell); });
            }
            const Colour mapped = e.group != nullptr && open.empty()
                                      ? Colour{}
                                      : maps_.direct(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, &stats,
                                                     sky, e.group != nullptr ? &open : nullptr);
            if (fixed != nullptr && maps_.fixed_direct()) {
                *fixed = {mapped, true};
            }
            all = all + mapped;
        }
        return all;
    }

    Colour Lamps::by_place(const Event& e, const SkyEvent* sky, ReadStats& stats, bool& random, bool broad,
                           bool camera) const {
        if (!carrier_.cell(e.cell).rays.kernel) {
            return {};
        }
        Colour all{};
        for (const std::size_t k : others_) {
            all = all + one_source(e, k, stats, random, broad);
        }
        // The lamps in front alone where the cell says that no others are answered; else those of every side.
        const Vec3 normal =
            e.answer.front_side_only
                ? carrier_.cell(e.cell).placement.to_world_direction(e.answer.visibility.geometric_normal)
                : Vec3{};
        Real whole = 0;
        const Colour of_whole = seen_whole(e, stats, random, &whole);
        all = all + of_whole;
        std::vector<int> mapped;
        std::copy_if(other_maps_.begin(), other_maps_.end(), std::back_inserter(mapped),
                     [&](int cell) { return by_map(e, cell); });
        const ToDraw left = take_near(e, normal, &whole, stats, [&](int cell) {
            if (by_map(e, cell)) {
                mapped.push_back(cell);
                return 1;
            }
            const int least = camera ? LEAST_DRAWS : 1;
            all = all + one_source(e, static_cast<std::size_t>(place_of_[static_cast<std::size_t>(cell)]), stats,
                                   random, broad, least);
            return least;
        });
        if (!mapped.empty()) {
            all = all + maps_.direct(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, &stats, sky, &mapped);
        }
        const auto tell = [&](Colour light) {
            if (stats.heard != nullptr) {
                stats.heard->lamps.push_back({stats.heard->event, of_whole, light, whole, left.draws,
                                              static_cast<int>(left.near.size()), left.all, left.seen});
            }
            return light;
        };
        if (left.draws == 0) {
            return tell(all);
        }
        random = true;
        Colour sum{};
        const auto lamp = [&](std::size_t k, Real probability, Vec2 u) {
            sum = sum + (1 / probability) *
                            connected(stats, HeardDraw::Kind::IN_PART, connector_.sources()[k], u, probability, [&] {
                                return connector_.connection(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, k,
                                                             u, &stats);
                            });
        };
        if (e.group != nullptr) {
            draw_in_part(e, e.key, normal, left, stats, lamp, [&](const LampImage& of, Real probability, Vec2 u) {
                const auto place = static_cast<int>(&of - e.group->images.data());
                sum = sum + (1 / probability) * connected(stats, HeardDraw::Kind::MIRROR, place, u, probability,
                                                          [&] { return by_mirror(e, of, u, stats); });
            });
        } else if (camera) {
            return all + by_candidates(e, normal, left, stats);
        } else {
            draw(e, e.key, normal, left, stats, lamp);
        }
        return tell(all + (Real(1) / static_cast<Real>(left.draws)) * sum);
    }

    Colour Lamps::by_candidates(const Event& e, Vec3 normal, const ToDraw& left, ReadStats& stats) const {
        // By its place in the connector and its point; what it would bring over the chance that it was drawn.
        struct Candidate {
            std::size_t lamp = 0;
            Vec2 point;
            Real probability = 0, size = 0;
        };
        thread_local std::vector<Candidate> candidates;
        candidates.clear();
        const auto connection = [&](const Candidate& c, bool clear) {
            return (1 / c.probability) * connector_.connection(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key,
                                                               c.lamp, c.point, &stats, clear);
        };
        ToDraw many = left;
        many.draws = CANDIDATES * left.draws;
        Real all = 0;
        const long drawn = stats.lamps_drawn;
        draw(e, e.key, normal, many, stats, [&](std::size_t k, Real probability, Vec2 u) {
            Candidate c{k, u, probability, 0};
            c.size = largest(connection(c, true));
            if (c.size > 0) {
                candidates.push_back(c);
                all += c.size;
            }
        });
        stats.lamps_drawn = drawn + left.draws;
        // At even steps along what they would bring, in the order they were drawn in, which goes along the tree of the
        // lamps: the lines stay spread over it.
        const Real start = e.uniform(PURPOSE_LAMP_KEPT);
        Colour sum{};
        Real passed = 0;
        int j = 0;
        for (const Candidate& c : candidates) {
            passed += c.size;
            int times = 0;
            for (; j < left.draws && (static_cast<Real>(j) + start) * all < passed * static_cast<Real>(left.draws);
                 ++j) {
                ++times;
            }
            if (times > 0) {
                sum = sum + (static_cast<Real>(times) * all / c.size) * connection(c, false);
            }
        }
        return (Real(1) / (static_cast<Real>(many.draws) * static_cast<Real>(left.draws))) * sum;
    }

    Lamps::ToDraw Lamps::take_near(const Event& e, Vec3 normal, const Real* whole, ReadStats& stats,
                                   const std::function<int(int cell)>& one) const {
        const SourceIndex& index = *index_->index;
        const Real span = options_.lamp_near * 2 * PI;
        ToDraw out;
        Real in_part = 0;
        if (e.group == nullptr) {
            stats.lamp_tests += index.near(e.point, e.point, normal, span, &out.near);
        } else {
            // At the surface a lamp of even flats may bring what it gives where nothing stands in the way, which is
            // known; the index's bound is far over that for one seen from its edge, and takes the draws from the
            // others.
            const UnifiedCell& at = carrier_.cell(e.cell);
            const Vec3 ground = at.placement.to_world_direction(e.answer.visibility.geometric_normal);
            const EventLaw law = whole != nullptr && at.abilities.law ? at.abilities.law(e.answer.handle) : EventLaw{};
            const bool told = length(law.normal) > 0;
            const Vec3 about = told ? at.placement.to_world_direction(law.normal) : ground;
            Real known = 0, bounds = 0;
            for (const LampGroup::Rest& r : e.group->rest) {
                stats.lamp_tests += 1;
                out.bound.push_back(index.bound_of_branch(r.node, e.point, 0, normal));
                if (told && r.flats != nullptr) {
                    bounds += out.bound.back();
                    out.bound.back() = largest(unshadowed(*r.flats, e.point, about, ground));
                    known += out.bound.back();
                }
            }
            // What the others may bring is taken for as far below their bounds as these are, so that all are in one
            // measure.
            const Real below = known > 0 ? std::min(known / bounds, Real(1)) : Real(1);
            for (std::size_t k = 0; k < out.bound.size(); ++k) {
                const LampGroup::Rest& r = e.group->rest[k];
                Real& bound = out.bound[k];
                bound *= told && r.flats != nullptr ? Real(1) : below;
                in_part += bound;
                if (r.cell >= 0 && index.is_near(r.node, e.point, normal, span)) {
                    out.near.push_back({r.cell, -1});
                    bound = 0;
                }
                out.all += bound;
                out.seen += r.seen ? bound : Real(0);
            }
            if (whole != nullptr) {
                out.images = images_of(e);
                const Real sum = std::accumulate(out.images.begin(), out.images.end(), Real(0));
                in_part += sum;
                out.all += sum;
            }
        }
        int taken = 0;
        for (const SourceItem& lamp : out.near) {
            if (place_of_[static_cast<std::size_t>(lamp.cell)] >= 0) {
                ++stats.lamps_near;
                taken += one(lamp.cell);
            }
        }
        if (e.group != nullptr && !(out.all > 0)) {
            return out;
        }
        Real share = 1;
        if (e.group != nullptr && whole != nullptr) {
            share = in_part / (in_part + *whole);
        }
        const int most = std::max(std::min(LEAST_DRAWS, options_.lamp_draws),
                                  static_cast<int>(std::ceil(share * static_cast<Real>(options_.lamp_draws))));
        // (One at least: what is not near has light too.)
        out.draws = std::max(1, most - taken);
        return out;
    }

    bool Lamps::settled(const Event& e, int cell) const {
        return e.group != nullptr && e.group->of->governs(cell) &&
               std::none_of(e.group->rest.begin(), e.group->rest.end(),
                            [cell](const LampGroup::Rest& r) { return r.cell == cell; });
    }

    bool Lamps::sees_whole(const Event& e, int cell) const {
        return e.group != nullptr && std::any_of(e.group->whole.begin(), e.group->whole.end(),
                                                 [cell](const LampGroup::Whole& w) { return w.cell == cell; });
    }

    Colour Lamps::seen_whole(const Event& e, ReadStats& stats, bool& random, Real* irradiance) const {
        const UnifiedCell& at = carrier_.cell(e.cell);
        if (e.group == nullptr || e.group->whole.empty() || !at.rays.kernel) {
            return {};
        }
        const Vec3 ground = at.placement.to_world_direction(e.answer.visibility.geometric_normal);
        const EventLaw law = at.abilities.law ? at.abilities.law(e.answer.handle) : EventLaw{};
        const bool told = length(law.normal) > 0;
        const Vec3 normal = told ? at.placement.to_world_direction(law.normal) : ground;
        const auto response = [&](Vec3 d) {
            return at.rays.kernel(e.answer.handle, Toward{false, at.placement.to_local_direction(d)}).value;
        };
        // The integral of radiance times direction over the lamp above the horizon, a channel each.
        struct Moment {
            Vec3 of[3]{};
            void add(Vec3 m, Colour radiance) {
                for (int ch = 0; ch < 3; ++ch) {
                    of[ch] = of[ch] + radiance[ch] * m;
                }
            }
            Colour along(Vec3 d) const { return {dot(of[0], d), dot(of[1], d), dot(of[2], d)}; }
        };
        const auto add = [&](const LampGroup::Whole& lamp, Moment* to) {
            for (const EvenFlat& flat : *lamp.flats) {
                if (dot(flat.normal, e.point - flat.corners.front()) > 0) {
                    to->add(seen_moment(flat.corners, e.point, normal, ground), flat.radiance);
                }
            }
        };
        stats.lamps_whole += static_cast<long>(e.group->whole.size());
        if (law.lambert) {
            Moment all;
            for (const LampGroup::Whole& lamp : e.group->whole) {
                add(lamp, &all);
            }
            const Colour light = all.along(normal);
            *irradiance = largest(light);
            return response(normal) * light;
        }
        random = true;
        const int gd = options_.g_direct;
        Colour sum{}, light{};
        for (const LampGroup::Whole& lamp : e.group->whole) {
            Moment moment;
            add(lamp, &moment);
            const Vec3 m = moment.of[0] + moment.of[1] + moment.of[2];
            const Real size = length(m);
            // With the least of the response over the cosine toward its corners and its middle: in closed form; and the
            // rest by the points the source proposes.
            LeastOverCosine over(response, normal, ground);
            if (size > 0) {
                over.take((1 / size) * m);
                for (const EvenFlat& flat : *lamp.flats) {
                    if (dot(flat.normal, e.point - flat.corners.front()) > 0) {
                        for (const Vec3 corner : flat.corners) {
                            over.take(normalize(corner - e.point));
                        }
                    }
                }
            }
            const Colour ahead = over.least();
            sum = sum + ahead * moment.along(normal);
            light = light + moment.along(normal);
            const UnifiedCell& source = carrier_.cell(lamp.cell);
            const std::uint64_t purpose = purpose_points(static_cast<std::size_t>(lamp.cell));
            const Vec2 shift{e.uniform(purpose) + Real(0.5), e.uniform(purpose + 1) + Real(0.5)};
            Colour rest{};
            for (int j = 0; j < gd * gd; ++j) {
                const SourceToward t =
                    source.source.toward(source.placement.to_local(e.point), lattice_point(j, shift));
                const Vec3 to = source.placement.to_world(t.point) - e.point;
                const Real r2 = dot(to, to);
                if (!(t.density > 0) || !(r2 > 0)) {
                    continue;
                }
                const Vec3 w = (1 / std::sqrt(r2)) * to;
                Real share = 1 / t.density;
                if (t.measure == DensityMeasure::AREA) {
                    share *= std::max(Real(0), -dot(source.placement.to_world_direction(t.normal), w)) / r2;
                }
                const Real above = dot(ground, w) > 0 ? std::max(Real(0), dot(normal, w)) : Real(0);
                rest = rest + share * ((response(w) - above * ahead) * t.radiance);
            }
            sum = sum + (Real(1) / static_cast<Real>(gd * gd)) * rest;
        }
        *irradiance = largest(light);
        return sum;
    }

    void Lamps::draw_in_part(const Event& e, std::uint64_t key, Vec3 normal, const ToDraw& left, ReadStats& stats,
                             const std::function<void(std::size_t k, Real probability, Vec2 u)>& take,
                             const std::function<void(const LampImage& of, Real probability, Vec2 u)>& image) const {
        const auto number = [&](std::uint64_t purpose) { return keyed_uniform(e.stream, e.sample, key, purpose); };
        const SourceIndex& index = *index_->index;
        const std::vector<LampGroup::Rest>& rest = e.group->rest;
        const std::vector<Real>& bound = left.bound;
        const Real all = left.all, seen = left.seen;
        const int n = left.draws;
        stats.lamps_drawn += n;
        // The chance of each; half of it goes to those the faces of the event's cell saw, as far as these are drawn:
        // where all of them are taken for themselves the draws are the others'.
        const Real half = seen > 0 ? Real(0.5) : Real(0);
        const auto chance_of = [&](std::size_t k) {
            if (k >= rest.size()) {
                return (1 - half) * left.images[k - rest.size()] / all;
            }
            return (1 - half) * bound[k] / all + (half > 0 && rest[k].seen ? half * bound[k] / seen : Real(0));
        };
        const Vec2 corner{number(PURPOSE_LAMP_POINT) + Real(0.5), number(PURPOSE_LAMP_POINT + 1) + Real(0.5)};
        const std::size_t count = rest.size() + left.images.size();
        at_even_steps(count, chance_of, n, number(PURPOSE_LAMP_CHOICE), [&](int j, std::size_t k, Real within) {
            Real probability = chance_of(k);
            if (k >= rest.size()) {
                image(e.group->images[k - rest.size()], probability, {within, lattice_point(j, corner).y});
                return;
            }
            const LampGroup::Rest& r = rest[k];
            int cell = r.cell;
            if (cell < 0) {
                SourceDrawn lamp;
                if (!index.draw_in(r.node, e.point, 0, normal, within, &lamp, &stats.lamp_tests)) {
                    return;
                }
                cell = lamp.source.cell;
                probability *= lamp.probability;
                within = lamp.within;
            }
            if (place_of_[static_cast<std::size_t>(cell)] >= 0 && probability > 0) {
                take(static_cast<std::size_t>(place_of_[static_cast<std::size_t>(cell)]), probability,
                     {within, lattice_point(j, corner).y});
            }
        });
    }

    std::vector<Real> Lamps::images_of(const Event& e) const {
        std::vector<Real> out;
        const UnifiedCell& at = carrier_.cell(e.cell);
        if (e.group == nullptr || e.group->images.empty() || !at.rays.kernel) {
            return out;
        }
        const Vec3 ground = at.placement.to_world_direction(e.answer.visibility.geometric_normal);
        const EventLaw law = at.abilities.law ? at.abilities.law(e.answer.handle) : EventLaw{};
        const Vec3 normal = length(law.normal) > 0 ? at.placement.to_world_direction(law.normal) : ground;
        for (const LampImage& image : e.group->images) {
            out.push_back(largest(e.group->of->mirrored()->unshadowed(image, e.point, normal, ground)));
        }
        return out;
    }

    Colour Lamps::by_mirror(const Event& e, const LampImage& of, Vec2 u, ReadStats& stats) const {
        const MirroredLamps& mirrored = *e.group->of->mirrored();
        const MirroredLamps::Point at = mirrored.point(of, e.point, u);
        const Vec3 way = at.on_lamp - at.from;
        const Real r2 = dot(way, way), cosine = -dot(at.normal, way);
        if (!(at.per_area > 0) || !(cosine > 0)) {
            return {};
        }
        const UnifiedCell& cell = carrier_.cell(e.cell);
        const KernelValue k = cell.rays.kernel(e.answer.handle, Toward{true, cell.placement.to_local(at.on_mirror)});
        if (!(largest(k.value) > 0)) {
            return {};
        }
        const int mirror = mirrored.mirror_cell(of);
        ++stats.connections;
        Colour passes = segment_transmittance(carrier_, e.cell, k.leaving, at.on_mirror, mirror, e.key);
        if (largest(passes) > 0) {
            ++stats.connections;
            passes = passes * general_transmittance(carrier_, mirror, at.on_mirror, at.on_lamp, of.lamp, e.key);
        }
        if (!(largest(passes) > 0)) {
            ++stats.blocked;
            return {};
        }
        // (The cosine and the square of the length are those of the whole way: way is not made a unit.)
        return (at.per_area * cosine / (r2 * std::sqrt(r2))) *
               (k.value * passes * mirrored.reflectance(of) * at.radiance);
    }

    Colour Lamps::by_mirrors(const Event& e, ReadStats& stats, bool& random) const {
        const std::vector<Real> brings = images_of(e);
        const Real all = std::accumulate(brings.begin(), brings.end(), Real(0));
        if (!(all > 0)) {
            return {};
        }
        random = true;
        const int count = static_cast<int>(brings.size()),
                  n = options_.lamp_draws > 0 ? std::min(count, options_.lamp_draws) : count;
        const Vec2 corner{e.uniform(PURPOSE_LAMP_POINT) + Real(0.5), e.uniform(PURPOSE_LAMP_POINT + 1) + Real(0.5)};
        Colour sum{};
        at_even_steps(
            brings.size(), [&](std::size_t k) { return brings[k] / all; }, n, e.uniform(PURPOSE_LAMP_CHOICE),
            [&](int j, std::size_t k, Real within) {
                sum = sum +
                      (all / brings[k]) * by_mirror(e, e.group->images[k], {within, lattice_point(j, corner).y}, stats);
            });
        return (Real(1) / static_cast<Real>(n)) * sum;
    }

    Colour Lamps::broad_part(const Event& e, std::size_t k, Vec2 shift, ReadStats& stats) const {
        const KnownSky* const sky = e.group == nullptr ? nullptr : e.group->of->sky();
        if (sky != nullptr && sky->source() == connector_.sources()[k] && e.group->sky.asked) {
            return by_squares(e, *sky, stats);
        }
        if (sky_along_ && connector_.sources()[k] == empty_) {
            return by_both_laws(e, empty_, shift, stats);
        }
        return connector_.broad(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, k, shift, options_.sky_draws,
                                &stats);
    }

    Lamps::SkyThere Lamps::sky_told(const Event& e, Vec3 d) const {
        if (e.group == nullptr || !e.group->sky.asked) {
            return SkyThere::PERHAPS;
        }
        const KnownSky& known = *e.group->of->sky();
        const int part = known.parts().of(d), row = part / known.parts().columns, column = part % known.parts().columns;
        const auto holds = [&](int k) {
            const KnownSky::Square& s = known.square(k);
            return row >= s.rows[0] && row < s.rows[1] && column >= s.columns[0] && column < s.columns[1];
        };
        const SkyOfGroup& of = e.group->sky;
        return std::any_of(of.whole.begin(), of.whole.end(), holds) ? SkyThere::WHOLE
               : std::any_of(of.open.begin(), of.open.end(), holds) ? SkyThere::PERHAPS
                                                                    : SkyThere::NONE;
    }

    bool Lamps::asks_sky(const Event& e, Real direct) const {
        const UnifiedCell &at = carrier_.cell(e.cell), &empty = carrier_.cell(empty_);
        const int count = std::clamp(e.answer.handle.lattice, 0, e.answer.lines), first = e.answer.lines - count;
        const Vec3 from = empty.placement.to_local(e.point);
        // Along a lattice of its own, always laid the same.
        Handle handle = e.answer.handle;
        handle.shift = {Real(0.5), Real(0.5)};
        Colour open{};
        for (int i = first; i < first + count; ++i) {
            const LineDraw way = at.rays.line(handle, i, {Real(0.5), Real(0.5)});
            const Vec3 d = empty.placement.to_local_direction(at.placement.to_world_direction(way.direction));
            if (largest(way.weight) > 0 && sky_told(e, d) != SkyThere::NONE) {
                open = open + way.weight * sky_seen_along(from, d);
            }
        }
        return largest(open) > direct;
    }

    Colour Lamps::sky_through_lobes(const Event& e, ReadStats& stats) const {
        const UnifiedCell &at = carrier_.cell(e.cell), &empty = carrier_.cell(empty_);
        const int count = std::clamp(e.answer.handle.lattice, 0, e.answer.lines), first = e.answer.lines - count;
        if (count == 0 || !at.rays.kernel || !at.rays.line) {
            return {};
        }
        const Vec3 from = empty.placement.to_local(e.point);
        const auto light_along = [&](const LineDraw& way) {
            const Vec3 d = empty.placement.to_local_direction(at.placement.to_world_direction(way.direction));
            const SkyThere seen = sky_told(e, d);
            if (seen == SkyThere::NONE) {
                return Colour{};
            }
            if (seen == SkyThere::PERHAPS) {
                const Vec3 target = empty.placement.to_world(sky_along_(from, d).point);
                const LineSegment leaving =
                    at.rays.kernel(e.answer.handle, Toward{true, at.placement.to_local(target)}).leaving;
                ++stats.connections;
                ++stats.broad_walks;
                const Colour passes = segment_transmittance(carrier_, e.cell, leaving, target, empty_, e.key);
                if (!(largest(passes) > 0)) {
                    ++stats.blocked;
                    ++stats.broad_blocked;
                    return Colour{};
                }
                return passes * sky_seen_along(from, d);
            }
            return sky_seen_along(from, d);
        };
        thread_local std::vector<LineDraw> lines;
        Handle handle = e.answer.handle;
        Colour sum{};
        for (int l = 0; l < LOBE_LATTICES; ++l) {
            // (The first is the event's own.)
            handle.shift = lattice_point(l, e.answer.handle.shift);
            lines.clear();
            Real all = 0;
            for (int i = first; i < first + count; ++i) {
                const std::uint64_t purpose = PURPOSE_LINE + 2 * static_cast<std::uint64_t>(i);
                lines.push_back(at.rays.line(handle, i, {e.uniform(purpose), e.uniform(purpose + 1)}));
                all += largest(lines.back().weight);
            }
            // At even steps along the weights: a line that several of them fall on is asked once.
            const Real shift = lattice_point(l, {e.uniform(PURPOSE_LOBE_SKY), 0}).x;
            Real before = 0;
            int j = 0;
            for (const LineDraw& way : lines) {
                const Real own = largest(way.weight);
                int times = 0;
                for (; j < LOBE_DRAWS && (static_cast<Real>(j) + shift) * all < (before + own) * LOBE_DRAWS; ++j) {
                    ++times;
                }
                before += own;
                if (times > 0) {
                    const long asked = stats.connections, stopped = stats.blocked;
                    const Real share = static_cast<Real>(times) * all / (own * LOBE_DRAWS * LOBE_LATTICES);
                    const Colour light = share * (way.weight * light_along(way));
                    sum = sum + told(stats, HeardSky::Kind::LOBE, at.placement.to_world_direction(way.direction),
                                     1 / share, asked, stopped, light);
                }
            }
        }
        return sum;
    }

    Colour Lamps::sky_seen_along(Vec3 from, Vec3 d) const {
        Line line;
        line.start = Line::Start::INSIDE;
        line.carries = Line::Carries::RADIANCE;
        line.weight = {1, 1, 1};
        line.origin = from;
        line.direction = d;
        class Nothing final : public bolt::Receiver {
            void add(const Unknown&, Colour) override {}
        } nothing;
        const Answer a = carrier_.cell(empty_).rays.answer(line, nothing);
        return a.kind == Answer::Kind::EMIT ? a.radiance : Colour{};
    }

    bool Lamps::draws_by_cosine(const Event& e) const {
        const UnifiedCell& at = carrier_.cell(e.cell);
        if (options_.lamp_tile > 0 && at.abilities.law) {
            return at.abilities.law(e.answer.handle).lambert;
        }
        // Such a density is linear in the direction: on either side of the normal it is as much more as it is less.
        const Vec3 n = e.answer.visibility.geometric_normal;
        const auto density = [&](Vec3 d) { return at.rays.kernel(e.answer.handle, Toward{false, d}).density; };
        const auto [u, v] = across(n);
        const Real middle = density(n), size = std::sqrt(Real(2));
        const auto linear = [&](Vec3 t) {
            const Real both = density((1 / size) * (n + t)) + density((1 / size) * (n - t));
            return std::abs(both - size * middle) <= std::sqrt(std::numeric_limits<Real>::epsilon()) * size * middle;
        };
        return middle > 0 && linear(u) && linear(v);
    }

    Colour Lamps::by_both_laws(const Event& e, int source_cell, Vec2 shift, ReadStats& stats) const {
        const UnifiedCell &at = carrier_.cell(e.cell), &source = carrier_.cell(source_cell);
        if (!at.rays.kernel) {
            return {};
        }
        const Vec3 from = source.placement.to_local(e.point);
        const Vec3 normal =
            e.answer.front_side_only ? at.placement.to_world_direction(e.answer.visibility.geometric_normal) : Vec3{};
        // What the solve saw of the sky from here, where it says something.
        thread_local SkySeen::Chances chances;
        const bool by_seen = seen_sky_ != nullptr && seen_sky_->of_source(source_cell) &&
                             seen_sky_->chances(e.cell, e.point, normal, options_.sky_draws, &chances);
        const int by_law = at.rays.line && !e.answer.handle.collision && !draws_by_cosine(e)
                               ? options_.sky_draws / OWN_LAW
                               : 0,
                  by_sky = options_.sky_draws - by_law;
        const auto law_density = [&](Vec3 d) {
            const Vec3 w = at.placement.to_local_direction(source.placement.to_world_direction(d));
            return by_law > 0 ? static_cast<Real>(by_law) * at.rays.kernel(e.answer.handle, Toward{false, w}).density
                              : Real(0);
        };
        const long before = stats.connections, blocked = stats.blocked;
        Colour sum{};
        // `density`: with which a draw by the sky's law comes to the direction.
        const auto line = [&](HeardSky::Kind kind, SourceToward t, Vec3 d, Real density) {
            t.density = static_cast<Real>(by_sky) * density + law_density(d);
            if (t.density > 0) {
                const long lines = stats.connections, stopped = stats.blocked;
                const Colour light = connector_.connect_to(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key,
                                                           source_cell, t, &stats);
                sum = sum + told(stats, kind, source.placement.to_world_direction(d), t.density, lines, stopped, light);
            }
        };
        // The points of a lattice of so many, spread evenly for every count.
        for (int i = 0; i < by_sky; ++i) {
            const Real x = (static_cast<Real>(i) + Real(0.5)) / static_cast<Real>(by_sky) + shift.x;
            const Vec2 u{x - std::floor(x), lattice_point(i, shift).y};
            const SourceToward t =
                by_seen ? seen_sky_->toward(source.source, from, u, chances) : source.source.toward_broad(from, u);
            if (t.density > 0) {
                line(HeardSky::Kind::SKY_LAW, t, normalize(t.point - from), t.density);
            }
        }
        const Vec2 corner{e.uniform(PURPOSE_SKY_LOBE) + Real(0.5), e.uniform(PURPOSE_SKY_LOBE + 1) + Real(0.5)};
        for (int j = 0; j < by_law; ++j) {
            const LineDraw draw = at.rays.line(e.answer.handle, e.answer.lines, even_point(j, by_law, corner));
            if (!(draw.density > 0)) {
                continue;
            }
            const Vec3 d = source.placement.to_local_direction(at.placement.to_world_direction(draw.direction));
            const SourceToward t = sky_along_(from, d);
            Real chance = 1;
            if (by_seen) {
                const auto part = static_cast<std::size_t>(seen_sky_->parts().of(d));
                const Real share = seen_sky_->parts().share[part];
                chance = share > 0 ? chances.part[part] / share : Real(0);
            }
            line(HeardSky::Kind::OWN_LAW, t, d, chance * t.density);
        }
        stats.broad_draws += by_sky + by_law;
        stats.broad_walks += stats.connections - before;
        stats.broad_blocked += stats.blocked - blocked;
        return sum;
    }

    Colour Lamps::by_squares(const Event& e, const KnownSky& sky, ReadStats& stats) const {
        const UnifiedCell& at = carrier_.cell(e.cell);
        const SkyOfGroup& known = e.group->sky;
        if (!at.rays.kernel || (known.whole.empty() && known.open.empty())) {
            return {};
        }
        const UnifiedCell& source = carrier_.cell(sky.source());
        const Vec3 ground = at.placement.to_world_direction(e.answer.visibility.geometric_normal);
        const EventLaw law = at.abilities.law ? at.abilities.law(e.answer.handle) : EventLaw{};
        const Vec3 normal = length(law.normal) > 0 ? at.placement.to_world_direction(law.normal) : ground;
        const auto response = [&](Vec3 d) {
            return at.rays.kernel(e.answer.handle, Toward{false, at.placement.to_local_direction(d)}).value;
        };
        const auto along = [&](const std::array<Vec3, 3>& moment) {
            return Colour{dot(moment[0], normal), dot(moment[1], normal), dot(moment[2], normal)};
        };
        // Those above both horizons in closed form; the others, whole or in part, by draws.
        struct Square {
            int number = -1;
            Real chance = 0;
            // What is likely to come from it, of all the sky's light.
            Real light = 0;
        };
        thread_local std::vector<Square> closed, drawn;
        closed.clear();
        drawn.clear();
        Colour closed_moment{};
        Real closed_sum = 0, drawn_sum = 0;
        // The share of the draws of the whole sky's law that would fall on the first.
        Real closed_draws = 0;
        for (const int k : known.whole) {
            const KnownSky::Square& s = sky.square(k);
            const Real brings = KnownSky::may_bring(s, ground);
            if (s.above(ground) && s.above(normal)) {
                closed_moment = closed_moment + along(s.moment);
                closed.push_back({k, brings, s.share});
                closed_sum += brings;
                closed_draws += s.share;
            } else if (brings > 0) {
                drawn.push_back({k, brings, s.share});
                drawn_sum += brings;
            }
        }
        const std::size_t clear = drawn.size();
        // One value of the response over the cosine for all of the first: exact where the law is Lambert's, else the
        // least over directions spread about its normal.
        Colour over_cosine{};
        if (!closed.empty()) {
            LeastOverCosine over(response, normal, ground);
            over.take(normal);
            const auto [u, v] = across(normal);
            for (const Vec3 d : {u, v, -1.0 * u, -1.0 * v}) {
                if (!law.lambert) {
                    over.take(normalize(normal + d));
                    over.take(normalize(normal + SLANT * d));
                }
            }
            over_cosine = over.least();
        }
        Colour sum = over_cosine * closed_moment;
        thread_local SkySeen::Chances chances;
        std::call_once(squares_named_, [&] {
            for (std::size_t k = 0; seen_sky_ != nullptr && k < sky.squares(); ++k) {
                seen_part_.push_back(
                    seen_sky_->parts().of(source.placement.to_local_direction(sky.square(static_cast<int>(k)).middle)));
            }
        });
        const bool by_seen = seen_sky_ != nullptr && !known.open.empty() && seen_sky_->of_source(sky.source()) &&
                             seen_sky_->chances(e.cell, e.point, ground, options_.sky_draws, &chances);
        for (const int k : known.open) {
            const KnownSky::Square& s = sky.square(k);
            Real likely = 1;
            if (by_seen) {
                const BroadParts& seen = seen_sky_->parts();
                const auto part = static_cast<std::size_t>(seen_part_[static_cast<std::size_t>(k)]);
                likely = seen.share[part] > 0 ? chances.part[part] / seen.share[part] : Real(1);
            }
            const Real brings = likely * KnownSky::may_bring(s, ground);
            if (brings > 0) {
                drawn.push_back({k, brings, likely * s.share});
                drawn_sum += brings;
            }
        }
        // Where the law is not Lambert's, half of each chance goes by the response toward the square's middle: a gloss
        // makes much of some squares that a cosine does not tell from others.
        const auto by_response = [&](std::vector<Square>* squares, Real* all) {
            Real answered = 0;
            for (Square& q : *squares) {
                q.light *= largest(response(sky.square(q.number).middle));
                answered += q.light;
            }
            if (!(answered > 0)) {
                return;
            }
            for (Square& q : *squares) {
                q.chance = Real(0.5) * (q.chance / *all + q.light / answered);
            }
            *all = 1;
        };
        if (!law.lambert) {
            by_response(&drawn, &drawn_sum);
            by_response(&closed, &closed_sum);
        }
        const Vec3 local = source.placement.to_local(e.point);
        // A point of the part, by the source's own law within it.
        const auto point_of = [&](int part, Real within, int j, Vec2 corner) {
            return sky.parts().toward(local, part, {within, lattice_point(j, corner).y});
        };
        const auto number = [&](std::uint64_t purpose) { return e.uniform(purpose); };
        const auto draws_for = [&](Real share) {
            const int least = std::min(LEAST_DRAWS, options_.sky_draws);
            return std::clamp(static_cast<int>(std::ceil(share * static_cast<Real>(options_.sky_draws))), least,
                              options_.sky_draws);
        };
        // As many as the law of the whole sky would send above the surface: below it no line leaves.
        const Real seen = by_seen ? SkySeen::by_seen(chances.open) : Real(0);
        int open_draws = drawn_sum > 0 ? draws_for(seen + (1 - seen) * known.in_front) : 0;
        const int closed_count = !law.lambert && closed_sum > 0 ? draws_for(closed_draws) : 0;
        // Where the law is not Lambert's some of them go along the event's own law, for the peak of a gloss is come
        // upon by few of the others: a direction is then weighed by the chances that either has of it, together.
        const int own = !law.lambert && at.rays.line ? std::max(open_draws, closed_count) / OWN_LAW : 0;
        open_draws -= open_draws > own ? own : 0;
        const auto by_own = [&](Vec3 d) {
            return own > 0
                       ? static_cast<Real>(own) *
                             at.rays.kernel(e.answer.handle, Toward{false, at.placement.to_local_direction(d)}).density
                       : Real(0);
        };
        const auto toward = [&](const SourceToward& t) {
            return normalize(source.placement.to_world(t.point) - e.point);
        };
        // Of the chance of the squares in doubt most goes to the parts of the sky's grid where lines of the group's
        // own, and of those around, came through: a square is far wider than an opening. (What is known to be whole
        // keeps its own.) A direction is weighed by the chances of all kinds, together.
        const std::vector<SkyOfGroup::Found>& found = known.found;
        Real sought = 0;
        for (std::size_t k = clear; k < drawn.size() && !found.empty(); ++k) {
            sought += FOUND_SHARE * drawn[k].chance;
            drawn[k].chance *= 1 - FOUND_SHARE;
        }
        // The density of the draws toward a direction in the frame of the sky for what was found.
        const auto by_found = [&](Vec3 d) {
            if (!(sought > 0)) {
                return Real(0);
            }
            const int part = sky.fine().of(d);
            const auto at = std::lower_bound(found.begin(), found.end(), part,
                                             [](const SkyOfGroup::Found& f, int p) { return f.part < p; });
            const Real share = sky.fine().share[static_cast<std::size_t>(part)];
            return at != found.end() && at->part == part && share > 0
                       ? static_cast<Real>(open_draws) * sought / drawn_sum * at->share *
                             sky.parts().along(local, d).density / share
                       : Real(0);
        };
        const long before = stats.connections, blocked = stats.blocked;
        const auto line = [&](HeardSky::Kind kind, SourceToward t, Real expected, bool clear_way) {
            t.density = expected;
            const long lines = stats.connections, stopped = stats.blocked;
            return told(stats, kind, toward(t), expected, lines, stopped,
                        connector_.connect_to(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, sky.source(), t,
                                              &stats, clear_way));
        };
        // What the law departs from its closed form, without a line.
        const auto rest = [&](const SourceToward& t, Vec3 w, Real expected) {
            return told(stats, HeardSky::Kind::REST, w, expected, stats.connections, stats.blocked,
                        (1 / expected) * ((response(w) - dot(normal, w) * over_cosine) * t.radiance));
        };
        // How often draws come to a direction by the chance of its square, where the source's own law has that density.
        const auto often = [&](const Square& q, int count, Real all, Real density) {
            return static_cast<Real>(count) * (q.chance / all) * density / sky.square(q.number).share;
        };
        const auto holds_part = [&](const Square& q, int part) { return sky.holds(sky.square(q.number), part); };
        if (open_draws > 0) {
            // In one row, the squares and then what was found: so the few draws of an event stay spread over all of it.
            const Vec2 corner{number(PURPOSE_SKY_POINT) + Real(0.5), number(PURPOSE_SKY_POINT + 1) + Real(0.5)};
            const std::size_t squares = drawn.size();
            const auto chance_of = [&](std::size_t k) {
                return (k < squares ? drawn[k].chance : sought * found[k - squares].share) / drawn_sum;
            };
            at_even_steps(
                squares + (sought > 0 ? found.size() : 0), chance_of, open_draws, number(PURPOSE_SKY_CHOICE),
                [&](int j, std::size_t k, Real within) {
                    SourceToward t;
                    if (k < squares) {
                        Real chance = 1;
                        const int part = sky.part_in(sky.square(drawn[k].number), &within, &chance);
                        t = point_of(part, within, j, corner);
                    } else {
                        t = sky.fine().toward(local, found[k - squares].part, {within, lattice_point(j, corner).y});
                    }
                    if (!(t.density > 0)) {
                        return;
                    }
                    const Vec3 d = normalize(t.point - local);
                    const auto q = k < squares ? drawn.begin() + static_cast<std::ptrdiff_t>(k)
                                               : std::find_if(
                                                     drawn.begin(), drawn.end(),
                                                     [&](const Square& o) { return holds_part(o, sky.parts().of(d)); });
                    if (q == drawn.end()) {
                        return;  // (A fine part may reach over the border of the squares in doubt.)
                    }
                    sum = sum + line(HeardSky::Kind::SQUARE, t,
                                     often(*q, open_draws, drawn_sum, sky.parts().along(local, d).density) +
                                         by_found(d) + by_own(toward(t)),
                                     static_cast<std::size_t>(q - drawn.begin()) < clear);
                });
        }
        if (closed_count > 0) {
            const Vec2 corner{number(PURPOSE_SKY_REST) + Real(0.5), number(PURPOSE_SKY_REST + 1) + Real(0.5)};
            at_even_steps(
                closed.size(), [&](std::size_t k) { return closed[k].chance / closed_sum; }, closed_count,
                number(PURPOSE_SKY_REST + 2),
                [&](int j, std::size_t k, Real within) {
                    Real chance = closed[k].chance / closed_sum;
                    const int part = sky.part_in(sky.square(closed[k].number), &within, &chance);
                    const SourceToward t = point_of(part, within, j, corner);
                    if (t.density > 0) {
                        const Vec3 w = toward(t);
                        sum = sum + rest(t, w, static_cast<Real>(closed_count) * chance * t.density + by_own(w));
                    }
                });
        }
        const Vec2 shift{number(PURPOSE_SKY_LOBE) + Real(0.5), number(PURPOSE_SKY_LOBE + 1) + Real(0.5)};
        for (int j = 0; j < own; ++j) {
            const LineDraw draw = at.rays.line(e.answer.handle, e.answer.lines, even_point(j, own, shift));
            if (!(draw.density > 0)) {
                continue;
            }
            const Vec3 w = at.placement.to_world_direction(draw.direction);
            const SourceToward t = sky.parts().along(local, source.placement.to_local_direction(w));
            const int part = sky.parts().of(source.placement.to_local_direction(w));
            const auto holds = [&](const Square& q) { return holds_part(q, part); };
            if (const auto q = std::find_if(drawn.begin(), drawn.end(), holds); q != drawn.end()) {
                sum = sum + line(HeardSky::Kind::OWN_LAW, t,
                                 often(*q, open_draws, drawn_sum, t.density) +
                                     by_found(source.placement.to_local_direction(w)) + by_own(w),
                                 static_cast<std::size_t>(q - drawn.begin()) < clear);
            } else if (const auto c = std::find_if(closed.begin(), closed.end(), holds); c != closed.end()) {
                sum = sum + rest(t, w, often(*c, closed_count, closed_sum, t.density) + by_own(w));
            }
        }
        stats.broad_draws += drawn_sum > 0 ? open_draws + own : 0;
        stats.broad_walks += stats.connections - before;
        stats.broad_blocked += stats.blocked - blocked;
        stats.squares_whole += static_cast<long>(known.whole.size());
        if (stats.heard != nullptr) {
            stats.heard->squares.push_back(
                {stats.heard->event, over_cosine * closed_moment, sum, open_draws, closed_count, own});
        }
        return sum;
    }

    void Lamps::draw(const Event& e, std::uint64_t key, Vec3 normal, const ToDraw& left, ReadStats& stats,
                     const std::function<void(std::size_t k, Real probability, Vec2 u)>& take) const {
        if (e.group != nullptr) {
            // (Asked for a narrow lobe, whose lines see to the lamps in mirrors.)
            draw_in_part(e, key, normal, left, stats, take, [](const LampImage&, Real, Vec2) {});
            return;
        }
        const std::vector<SourceItem>& near = left.near;
        const int n = left.draws;
        const auto number = [&](std::uint64_t purpose) { return keyed_uniform(e.stream, e.sample, key, purpose); };
        const SourceIndex& index = *index_->index;
        const auto left_out = [&](int cell) {
            return place_of_[static_cast<std::size_t>(cell)] < 0 ||
                   std::any_of(near.begin(), near.end(), [cell](const SourceItem& l) { return l.cell == cell; });
        };
        // The lamps the cell's faces saw, with their bounds here. Half of the draws go to them.
        std::vector<std::pair<int, Real>> seen;
        Real bounds = 0;
        if (const auto known = index_->seen.find(e.cell); known != index_->seen.end()) {
            for (const int cell : known->second) {
                const Real bound = left_out(cell) ? Real(0) : index.bound_of_lamp(e.point, 0, normal, cell);
                ++stats.lamp_tests;
                if (bound > 0) {
                    seen.push_back({cell, bound});
                    bounds += bound;
                }
            }
        }
        const Real half = seen.empty() ? Real(0) : Real(0.5);
        const auto chance_seen = [&](int cell) {
            const auto at = std::lower_bound(seen.begin(), seen.end(), cell,
                                             [](const std::pair<int, Real>& s, int c) { return s.first < c; });
            return at != seen.end() && at->first == cell ? at->second / bounds : Real(0);
        };
        const Real shift = number(PURPOSE_LAMP_CHOICE);
        const Vec2 corner{number(PURPOSE_LAMP_POINT) + Real(0.5), number(PURPOSE_LAMP_POINT + 1) + Real(0.5)};
        for (int j = 0; j < n; ++j) {
            Real u = (static_cast<Real>(j) + shift) / static_cast<Real>(n);
            int cell = -1;
            Real chance = 0;  // of the index
            if (u < half) {
                Real at = u / half * bounds;
                std::size_t s = 0;
                while (s + 1 < seen.size() && at >= seen[s].second) {
                    at -= seen[s++].second;
                }
                cell = seen[s].first;
                chance = index.chance_of_lamp(e.point, 0, normal, cell, &stats.lamp_tests).probability;
            } else {
                SourceDrawn lamp;
                u = (u - half) / (1 - half);
                if (!index.draw_lamp(e.point, 0, normal, u, &lamp, &stats.lamp_tests)) {
                    continue;
                }
                cell = lamp.source.cell;
                chance = lamp.probability;
            }
            const Real probability = half * chance_seen(cell) + (1 - half) * chance;
            if (left_out(cell) || !(probability > 0)) {
                continue;
            }
            take(static_cast<std::size_t>(place_of_[static_cast<std::size_t>(cell)]), probability,
                 lattice_point(j, corner));
        }
        stats.lamps_drawn += n;
    }

    void Lamps::at_later_event(const Event& e, Colour weight, ReadStats& stats, bool& random,
                               const std::function<void(Colour)>& add, bool broad) const {
        if (index_ != nullptr) {
            add(weight * by_place(e, nullptr, stats, random, broad, false));
            return;
        }
        if (by_maps_) {
            add(maps_.direct(e.cell, e.answer, e.point, weight, e.key, &stats));
        }
        const std::vector<int>& sources = connector_.sources();
        for (std::size_t k = 0; k < sources.size(); ++k) {
            // The same rule as at the camera's event.
            const bool mapped = by_maps_ && maps_.mapped(sources[k]);
            const Connector::Parts parts = connector_.parts(k, mapped);
            if (!parts.broad && !parts.one) {
                continue;
            }
            const std::uint64_t purpose = purpose_connection(k);
            const Vec2 u{e.uniform(purpose), e.uniform(purpose + 1)};
            if (broad) {
                add(connector_.unmapped(e.cell, e.answer, e.point, weight, e.key, k, u, mapped, options_.sky_draws,
                                        &stats));
            } else if (parts.one) {
                add(connector_.connection(e.cell, e.answer, e.point, weight, e.key, k, u, &stats));
            }
            random = random || parts.broad;
        }
    }

    Colour Lamps::broad_at(const Event& e, bool camera, ReadStats& stats) const {
        Colour sum{};
        const auto take = [&](std::size_t k) {
            if (connector_.parts(k, false).broad) {
                const std::uint64_t purpose = camera || index_ != nullptr ? purpose_points(k) : purpose_connection(k);
                sum = sum + broad_part(e, k, {e.uniform(purpose), e.uniform(purpose + 1)}, stats);
            }
        };
        if (index_ != nullptr) {
            // A lamp that is drawn has no such part.
            std::for_each(others_.begin(), others_.end(), take);
            return sum;
        }
        for (std::size_t k = 0; k < connector_.sources().size(); ++k) {
            take(k);
        }
        return sum;
    }

    Colour Lamps::response(const Event& e, const ArrivalPlace& place, bool lobes) const {
        const UnifiedCell& c = carrier_.cell(e.cell);
        const Real spread = place.spread(e.point);
        if (!(spread > 0.0)) {
            return {};
        }
        const Toward to = place.far ? Toward{false, c.placement.to_local_direction(place.direction(e.point))}
                                    : Toward{true, c.placement.to_local(place.from)};
        Colour sum = c.rays.kernel ? c.rays.kernel(e.answer.handle, to).value : Colour{};
        // The last `lattice` lines are of so many narrow lobes, one after another, and those of a lobe are equal
        // shares.
        const Handle& at = e.answer.handle;
        const int lattice = std::clamp(at.lattice, 0, e.answer.lines), first = e.answer.lines - lattice,
                  shares = std::max(1, lattice / std::max(1, std::popcount(at.narrow)));
        for (int i = 0; lobes && c.rays.line_kernel && i < e.answer.lines; i += i < first ? 1 : shares) {
            if (const auto slot = c.rays.line_kernel(at, i, to)) {
                sum = sum + (i < first ? Real(1) : static_cast<Real>(shares)) * slot->value;
            }
        }
        return spread * sum;
    }

    Colour Lamps::through_slots(const Event& e, ReadStats& stats, const TurnedPairs* brought) const {
        Colour sum{};
        const RayPart& rays = carrier_.cell(e.cell).rays;
        if (!rays.line || !rays.line_kernel || e.answer.lines <= 0) {
            return sum;
        }
        const auto take = [&](std::size_t k) {
            if (brought != nullptr && brought->has_bare(connector_.sources()[k], e.cell)) {
                return;
            }
            const Vec2 u{e.uniform(purpose_points(k)), e.uniform(purpose_points(k) + 1)};
            sum = sum + connector_.discrete_slots(e.cell, e.answer, e.point, e.key, k, u, &stats);
        };
        if (index_ != nullptr) {
            // A lamp that is drawn has no point that a line cannot reach.
            std::for_each(others_.begin(), others_.end(), take);
            return sum;
        }
        for (std::size_t k = 0; k < connector_.sources().size(); ++k) {
            take(k);
        }
        return sum;
    }

    // The integrand is parted, not the mass of a stored node. For the slot's continuous density p and a common lower
    // bound b of the source proposal the line keeps p / (p + b); the complement is connected with the actual density.
    Lamps::SlotShare Lamps::share_slot(const Event& e, const GoesOn& g, Vec3 direction, std::uint64_t slot_key,
                                       Real& floor, ReadStats& stats) const {
        SlotShare out = line_share(carrier_.cell(e.cell), e, g, direction, floor);
        if (out.taken) {
            out.light = slot_light(e, g, slot_key, floor, stats);
        }
        return out;
    }

    Lamps::SlotShare Lamps::line_share(const UnifiedCell& at, const Event& e, const GoesOn& g, Vec3 direction,
                                       Real& floor) const {
        SlotShare out;
        const Handle& handle = e.answer.handle;
        if (surfaces_.empty() || !at.rays.line_kernel) {
            return out;
        }
        const auto response = at.rays.line_kernel(handle, g.index, Toward{false, direction});
        if (!response) {
            return out;
        }
        if (index_ != nullptr) {
            out.taken = true;
            out.density = response->density;
            return out;
        }
        if (floor < 0) {
            floor = std::numeric_limits<Real>::infinity();
            for (const int s : surfaces_) {
                const UnifiedCell& src = carrier_.cell(s);
                const Real b = src.source.toward_density_lower(src.placement.to_local(e.point));
                if (!(b > 0) || !std::isfinite(b)) {
                    floor = 0;
                    break;
                }
                floor = std::min(floor, b);
            }
        }
        if (!(floor > 0)) {
            return out;
        }
        const auto lamp_share = [&](Real density) {
            return density >= 0 && std::isfinite(density) ? Real(1) / (1 + density / floor) : Real(0);
        };
        // No cancellation for a small share of the line that is not zero.
        const Real pdf = response->density;
        out.hit_share = pdf >= 0 && pdf < floor ? (pdf / floor) / (1 + pdf / floor) : 1 - lamp_share(pdf);
        out.taken = true;
        return out;
    }

    Colour Lamps::slot_light(const Event& e, const GoesOn& g, std::uint64_t slot_key, Real floor, ReadStats& stats,
                             const TurnedPairs* brought) const {
        if (index_ != nullptr) {
            return slot_by_place(e, g, slot_key, stats, brought);
        }
        Colour light{};
        const int gs = options_.g_direct_surface;
        const Real scale = Real(1) / (static_cast<Real>(gs) * gs);
        for (const int s : surfaces_) {
            const bool whole = sees_whole(e, s);
            if ((!whole && settled(e, s)) || (brought != nullptr && brought->has(s, e.cell, Way::ONE_LOBE))) {
                continue;
            }
            const std::uint64_t seed = mix64(slot_key ^ mix64(static_cast<std::uint64_t>(s)));
            const Vec2 u{keyed_uniform(e.stream, e.sample, seed, PURPOSE_POINTS),
                         keyed_uniform(e.stream, e.sample, seed, PURPOSE_POINTS + 1)};
            // gs x gs points a surface source: one is the keyed draw itself, more are a lattice shifted by it on the
            // torus, each point uniform and the mean unbiased.
            for (int k = 0; k < gs * gs; ++k) {
                const SlotTerm term = slot_term(e, g, s, lattice_point(k, u), floor);
                if (!(largest(term.response) > 0)) {
                    continue;
                }
                if (whole) {
                    light = light + term.light(scale, Colour{1.0, 1.0, 1.0});
                    continue;
                }
                ++stats.connections;
                const Colour T = segment_transmittance(carrier_, e.cell, term.leaving, term.target, s, slot_key);
                if (!(largest(T) > 0)) {
                    ++stats.blocked;
                    continue;
                }
                light = light + term.light(scale, T);
            }
        }
        return light;
    }

    Real Lamps::density_floor(int cell, Vec3 x) const {
        const UnifiedCell& c = carrier_.cell(cell);
        const Real floor = c.source.toward_density_lower(c.placement.to_local(x));
        return floor > 0 && std::isfinite(floor) ? floor : Real(0);
    }

    Real Lamps::kept(int cell, Vec3 from, Real density) const {
        const Real floor = density_floor(cell, from);
        // No cancellation for a small share that is not zero.
        return !(floor > 0) || !std::isfinite(density) ? Real(1)
               : density < floor                       ? (density / floor) / (1 + density / floor)
                                                       : 1 - 1 / (1 + density / floor);
    }

    Lamps::SlotTerm Lamps::slot_term(const Event& e, const GoesOn& g, int cell, Vec2 u, Real floor) const {
        SlotTerm out;
        const UnifiedCell &c = carrier_.cell(e.cell), &src = carrier_.cell(cell);
        const SourceToward t = src.source.toward(src.placement.to_local(e.point), u);
        if (!t.reachable || !(t.density > 0) || !(largest(t.radiance) > 0)) {
            return out;
        }
        out.target = src.placement.to_world(t.point);
        const Vec3 d = out.target - e.point;
        const Real r2 = dot(d, d);
        if (!(r2 > 0)) {
            return out;
        }
        Real inv_pdf = 1 / t.density;
        if (t.measure == DensityMeasure::AREA) {
            const Real cosine = -dot(src.placement.to_world_direction(t.normal), d) / std::sqrt(r2);
            if (!(cosine > 0)) {
                return out;
            }
            inv_pdf *= cosine / r2;
        }
        const auto kv = c.rays.line_kernel(e.answer.handle, g.index, Toward{true, c.placement.to_local(out.target)});
        if (!kv || !(largest(kv->value) > 0)) {
            return out;
        }
        const Real share =
            kv->density >= 0 && std::isfinite(kv->density) ? Real(1) / (1 + kv->density / floor) : Real(0);
        out.factor = share * inv_pdf;
        out.response = kv->value;
        out.radiance = t.radiance;
        out.leaving = kv->leaving;
        return out;
    }

    // Each lamp parts its own light: the line keeps p / (p + b) of the lamp it hits and the connection takes
    // b / (p + b), b the floor of that lamp's own density. So no least of all lamps is needed. Of the lamps drawn one
    // is kept, in proportion to what each would send through the lobe if nothing stood in the way, and stands for all.
    Colour Lamps::slot_by_place(const Event& e, const GoesOn& g, std::uint64_t slot_key, ReadStats& stats,
                                const TurnedPairs* brought) const {
        const auto floor_of = [&](int cell) {
            return shared(cell) && !(brought != nullptr && brought->has(cell, e.cell, Way::ONE_LOBE))
                       ? density_floor(cell, e.point)
                       : Real(0);
        };
        const auto number = [&](std::uint64_t key, std::uint64_t purpose) {
            return keyed_uniform(e.stream, e.sample, key, purpose);
        };
        const auto sent = [&](const SlotTerm& term, Real scale, int cell, bool whole = false) {
            if (whole) {
                return term.light(scale, Colour{1.0, 1.0, 1.0});
            }
            ++stats.connections;
            const Colour T = segment_transmittance(carrier_, e.cell, term.leaving, term.target, cell, slot_key);
            stats.blocked += largest(T) > 0 ? 0 : 1;
            return term.light(scale, T);
        };
        const int gs = options_.g_direct_surface;
        Colour light{};
        const auto one_lamp = [&](int cell, bool whole = false) {
            const Real floor = floor_of(cell);
            if (!(floor > 0)) {
                return;
            }
            const std::uint64_t seed = mix64(slot_key ^ mix64(static_cast<std::uint64_t>(cell)));
            const Vec2 u{number(seed, PURPOSE_POINTS), number(seed, PURPOSE_POINTS + 1)};
            for (int k = 0; k < gs * gs; ++k) {
                const SlotTerm term = slot_term(e, g, cell, lattice_point(k, u), floor);
                if (term.factor > 0) {
                    light = light + sent(term, Real(1) / static_cast<Real>(gs * gs), cell, whole);
                }
            }
        };
        for (const std::size_t k : others_) {
            one_lamp(connector_.sources()[k]);
        }
        // A lobe can send through the surface as well as from it: the lamps of every side.
        const Vec3 every_side{};
        if (e.group != nullptr) {
            for (const LampGroup::Whole& lamp : e.group->whole) {
                one_lamp(lamp.cell, true);
            }
        }
        // Beside the near ones all the draws, whatever the share in doubt: they send one line together, and what a lobe
        // sees is not what the surface does.
        const ToDraw left = take_near(e, every_side, nullptr, stats, [&](int cell) {
            one_lamp(cell);
            return 1;
        });
        if (left.draws == 0) {
            return light;
        }
        SlotTerm chosen;
        int chosen_cell = -1;
        Real all = 0, chosen_size = 0, u = number(slot_key, PURPOSE_LAMP_KEPT);
        draw(e, slot_key, every_side, left, stats, [&](std::size_t k, Real probability, Vec2 point) {
            const int cell = connector_.sources()[k];
            const Real floor = floor_of(cell);
            if (!(floor > 0)) {
                return;
            }
            SlotTerm term = slot_term(e, g, cell, point, floor);
            term.factor /= probability;
            const Real size = largest(term.light(1, Colour{1.0, 1.0, 1.0}));
            if (!(size > 0)) {
                return;
            }
            // One of all in proportion to its size, with one number: kept here with the chance size / all.
            all += size;
            const Real chance = size / all;
            if (u < chance) {
                chosen = term;
                chosen_cell = cell;
                chosen_size = size;
                u /= chance;
            } else {
                u = (u - chance) / (1 - chance);
            }
        });
        if (chosen_cell >= 0) {
            light = light + sent(chosen, all / (chosen_size * static_cast<Real>(left.draws)), chosen_cell);
        }
        return light;
    }

}  // namespace bolt::front
