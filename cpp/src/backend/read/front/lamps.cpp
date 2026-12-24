#include "bolt/backend/read/front/lamps.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>

#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/backend/read/front/sky_seen.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/frame.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"

#include "../line_keys.hpp"

namespace bolt::front {

    using namespace line_keys;

    namespace {

        // So few draws still come upon a weak source often enough where little is in doubt (a structural count).
        constexpr int LEAST_DRAWS = 4;
        // The tangent of the angle to the normal of the flattest directions a response is asked along for its least.
        constexpr Real SLANT = 4;

        // `n` draws at even steps, moved by `shift`, along the chances of `count` things, which add to 1: calls `take`
        // with the draw's number, the thing it falls on, and where inside the thing's own it falls. That is as good as
        // a number of its own, and even over the thing for the draws that share it.
        template <class Chance, class Take>
        void at_even_steps(std::size_t count, const Chance& chance_of, int n, Real shift, const Take& take) {
            std::size_t k = 0, last = 0;
            Real before = 0, chance = chance_of(0);
            for (int j = 0; j < n; ++j) {
                const Real u = (static_cast<Real>(j) + shift) / static_cast<Real>(n);
                while (k + 1 < count && !(u < before + chance)) {
                    last = chance > 0 ? k : last;
                    before += chance;
                    chance = chance_of(++k);
                }
                // (Rounding may leave the last draw behind the last thing that has a chance.)
                if (chance > 0) {
                    take(j, k, std::clamp((u - before) / chance, Real(0), Real(1)));
                } else {
                    take(j, last, Real(1));
                }
            }
        }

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

    }  // namespace

    std::vector<int> surface_sources(const Carrier& carrier) {
        std::vector<int> out;
        for (int i = 0; i < carrier.count(); ++i) {
            const UnifiedCell& c = carrier.cell(i);
            if (!c.rays.present() || !c.rays.transmit || c.declaration.gives == Gives::FIELD_ONLY ||
                !(c.abilities.has(Ability::EMPTY) || c.abilities.has(Ability::PASSES_UNCHANGED)) ||
                (c.rays.medium_boxes ? !c.rays.medium_boxes().centre.empty()
                                     : (c.rays.medium_row || c.rays.collision_handle))) {
                return {};
            }
            if (c.source.toward_complete && c.source.toward && c.source.toward_density_lower && !c.source.sky &&
                !c.abilities.has(Ability::EMPTY)) {
                out.push_back(i);
            }
        }
        return out;
    }

    Real Event::uniform(std::uint64_t purpose) const {
        return keyed_uniform(stream, sample, key, purpose);
    }

    Lamps::Lamps(const Carrier& carrier, const LightMaps& maps, const ReadOptions& options, const LampIndex* index)
        : carrier_(carrier), maps_(maps), options_(options),
          connector_(carrier, index == nullptr ? nullptr : index->sky), surfaces_(surface_sources(carrier)),
          by_maps_(options.arrival == ArrivalMode::MAP && !maps.mapped_cells().empty()) {
        if (by_maps_) {
            mapped_ = maps.mapped_cells();
        }
        seen_sky_ = index == nullptr ? nullptr : index->sky;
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
        index_ = count > options.lamp_draws ? index : nullptr;
    }

    bool Lamps::mapped(int cell) const {
        const std::vector<int>& cells = maps_.mapped_cells();
        return std::find(cells.begin(), cells.end(), cell) != cells.end();
    }

    bool Lamps::shared(int cell) const {
        return std::binary_search(surfaces_.begin(), surfaces_.end(), cell);
    }

    Colour Lamps::one_source(const Event& e, std::size_t k, ReadStats& stats, bool& random, bool with_broad) const {
        const Colour unit{1.0, 1.0, 1.0};
        const int gd = options_.g_direct;
        const int cell = connector_.sources()[k];
        const Real ou = e.uniform(purpose_points(k)), ov = e.uniform(purpose_points(k) + 1);
        const bool skip = by_maps_ && maps_.mapped(cell);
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
        // A sun that the event's group knows to be hidden, or to be seen whole.
        const bool sun = e.group != nullptr && e.group->of->sky() != nullptr && e.group->of->sky()->sun() == cell;
        if (sun && e.group->sky.sun == SkyOfGroup::Sun::HIDDEN) {
            return broad;
        }
        const bool clear = sun && e.group->sky.sun == SkyOfGroup::Sun::WHOLE;
        Colour sum{};
        for (int j = 0; j < gd * gd; ++j) {
            const Vec2 u = lattice_point(j, Vec2{ou + Real(0.5), ov + Real(0.5)});
            sum = sum + connector_.connection(e.cell, e.answer, e.point, unit, e.key, k, u, &stats, clear);
        }
        // A lattice of connections is a keyed part, which the repetitions measure; a map is exact.
        random = true;
        return broad + (1.0 / (static_cast<Real>(gd) * gd)) * sum;
    }

    Colour Lamps::at_camera_event(const Event& e, const SkyEvent* sky, ReadStats& stats, bool& random, bool broad,
                                  Fixed* fixed) const {
        if (index_ != nullptr) {
            return by_place(e, sky, stats, random, broad);
        }
        Real whole = 0;
        Colour all = seen_whole(e, stats, random, &whole);
        for (std::size_t k = 0; k < connector_.sources().size(); ++k) {
            if (!settled(e, connector_.sources()[k])) {
                all = all + one_source(e, k, stats, random, broad);
            }
        }
        if (by_maps_ && fixed != nullptr && fixed->known) {
            return all + fixed->light;
        }
        if (by_maps_) {
            thread_local std::vector<int> open;
            if (e.group != nullptr) {
                open.clear();
                std::copy_if(mapped_.begin(), mapped_.end(), std::back_inserter(open),
                             [&](int cell) { return !settled(e, cell); });
            }
            const Colour mapped = maps_.direct(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, &stats, sky,
                                               e.group != nullptr ? &open : nullptr);
            if (fixed != nullptr && maps_.fixed_direct()) {
                *fixed = {mapped, true};
            }
            all = all + mapped;
        }
        return all;
    }

    Colour Lamps::by_place(const Event& e, const SkyEvent* sky, ReadStats& stats, bool& random, bool broad) const {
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
        all = all + seen_whole(e, stats, random, &whole);
        std::vector<int> mapped = other_maps_;
        const ToDraw left = take_near(e, normal, &whole, stats, [&](int cell) {
            if (by_maps_ && maps_.mapped(cell)) {
                mapped.push_back(cell);
            } else {
                const auto k = static_cast<std::size_t>(place_of_[static_cast<std::size_t>(cell)]);
                all = all + one_source(e, k, stats, random, broad);
            }
        });
        if (!mapped.empty()) {
            all = all + maps_.direct(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, &stats, sky, &mapped);
        }
        if (left.draws == 0) {
            return all;
        }
        random = true;
        Colour sum{};
        draw(e, e.key, normal, left, stats, [&](std::size_t k, Real probability, Vec2 u) {
            sum = sum + (1 / probability) * connector_.connection(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0},
                                                                  e.key, k, u, &stats);
        });
        return all + (Real(1) / static_cast<Real>(left.draws)) * sum;
    }

    Lamps::ToDraw Lamps::take_near(const Event& e, Vec3 normal, const Real* whole, ReadStats& stats,
                                   const std::function<void(int cell)>& one) const {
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
        }
        int taken = 0;
        for (const SourceItem& lamp : out.near) {
            if (place_of_[static_cast<std::size_t>(lamp.cell)] >= 0) {
                ++stats.lamps_near;
                ++taken;
                one(lamp.cell);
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
                             const std::function<void(std::size_t k, Real probability, Vec2 u)>& take) const {
        const auto number = [&](std::uint64_t purpose) { return keyed_uniform(e.stream, e.sample, key, purpose); };
        const SourceIndex& index = *index_->index;
        const std::vector<LampGroup::Rest>& rest = e.group->rest;
        const std::vector<Real>& bound = left.bound;
        const Real all = left.all, seen = left.seen;
        const int n = left.draws;
        stats.lamps_drawn += n;
        // The chance of each; half of it goes to those the faces of the event's cell saw.
        const Real half = seen > 0 ? Real(0.5) : Real(0);
        const auto chance_of = [&](std::size_t k) {
            return (1 - half) * bound[k] / all + (rest[k].seen ? half * bound[k] / seen : Real(0));
        };
        const Vec2 corner{number(PURPOSE_LAMP_POINT) + Real(0.5), number(PURPOSE_LAMP_POINT + 1) + Real(0.5)};
        at_even_steps(rest.size(), chance_of, n, number(PURPOSE_LAMP_CHOICE), [&](int j, std::size_t k, Real within) {
            const LampGroup::Rest& r = rest[k];
            Real probability = chance_of(k);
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

    Colour Lamps::broad_part(const Event& e, std::size_t k, Vec2 shift, ReadStats& stats) const {
        const KnownSky* const sky = e.group == nullptr ? nullptr : e.group->of->sky();
        if (sky != nullptr && sky->source() == connector_.sources()[k] && e.group->sky.asked) {
            return by_squares(e, *sky, stats);
        }
        return connector_.broad(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, k, shift, options_.sky_draws,
                                &stats);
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
                closed.push_back({k, brings});
                closed_sum += brings;
                closed_draws += s.share;
            } else if (brings > 0) {
                drawn.push_back({k, brings});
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
                drawn.push_back({k, brings});
                drawn_sum += brings;
            }
        }
        const Vec3 local = source.placement.to_local(e.point);
        // A point of the part, by the source's own law within it.
        const auto point_of = [&](int part, Real within, int j, Vec2 corner) {
            return sky.parts().toward(local, part, {within, lattice_point(j, corner).y});
        };
        // One of the parts of a square by its share, `within` goes on within it; its chance is multiplied on.
        const auto part_in = [&](const KnownSky::Square& s, Real* within, Real* chance) {
            Real left = *within * s.share;
            int last = -1;
            for (int r = s.rows[0]; r < s.rows[1]; ++r) {
                for (int c = s.columns[0]; c < s.columns[1]; ++c) {
                    const int part = r * sky.parts().columns + c;
                    const Real share = sky.parts().share[static_cast<std::size_t>(part)];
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
            *chance *= sky.parts().share[static_cast<std::size_t>(last)] / s.share;
            return last;
        };
        const auto number = [&](std::uint64_t purpose) { return e.uniform(purpose); };
        const auto draws_for = [&](Real share) {
            const int least = std::min(LEAST_DRAWS, options_.sky_draws);
            return std::clamp(static_cast<int>(std::ceil(share * static_cast<Real>(options_.sky_draws))), least,
                              options_.sky_draws);
        };
        if (drawn_sum > 0) {
            // As many as the law of the whole sky would send above the surface: below it no line leaves.
            const Real seen = by_seen ? SkySeen::by_seen(chances.open) : Real(0);
            const int n = draws_for(seen + (1 - seen) * known.in_front);
            const Vec2 corner{number(PURPOSE_SKY_POINT) + Real(0.5), number(PURPOSE_SKY_POINT + 1) + Real(0.5)};
            const long before = stats.connections, blocked = stats.blocked;
            Colour light{};
            at_even_steps(
                drawn.size(), [&](std::size_t k) { return drawn[k].chance / drawn_sum; }, n, number(PURPOSE_SKY_CHOICE),
                [&](int j, std::size_t k, Real within) {
                    Real chance = drawn[k].chance / drawn_sum;
                    const bool whole = k < clear;
                    const int part = part_in(sky.square(drawn[k].number), &within, &chance);
                    const SourceToward t = point_of(part, within, j, corner);
                    if (t.density > 0) {
                        light = light + (1 / chance) * connector_.connect_to(e.cell, e.answer, e.point,
                                                                             Colour{1.0, 1.0, 1.0}, e.key, sky.source(),
                                                                             t, &stats, whole);
                    }
                });
            sum = sum + (Real(1) / static_cast<Real>(n)) * light;
            stats.broad_draws += n;
            stats.broad_walks += stats.connections - before;
            stats.broad_blocked += stats.blocked - blocked;
        }
        if (!law.lambert && closed_sum > 0) {
            // What the law departs from its closed form, without a line.
            const int n = draws_for(closed_draws);
            const Vec2 corner{number(PURPOSE_SKY_REST) + Real(0.5), number(PURPOSE_SKY_REST + 1) + Real(0.5)};
            Colour rest{};
            at_even_steps(
                closed.size(), [&](std::size_t k) { return closed[k].chance / closed_sum; }, n,
                number(PURPOSE_SKY_REST + 2),
                [&](int j, std::size_t k, Real within) {
                    Real chance = closed[k].chance / closed_sum;
                    const int part = part_in(sky.square(closed[k].number), &within, &chance);
                    const SourceToward t = point_of(part, within, j, corner);
                    if (t.density > 0) {
                        const Vec3 w = normalize(source.placement.to_world(t.point) - e.point);
                        const Colour apart = response(w) - dot(normal, w) * over_cosine;
                        rest = rest + (1 / (chance * t.density)) * (apart * t.radiance);
                    }
                });
            sum = sum + (Real(1) / static_cast<Real>(n)) * rest;
        }
        stats.squares_whole += static_cast<long>(known.whole.size());
        return sum;
    }

    void Lamps::draw(const Event& e, std::uint64_t key, Vec3 normal, const ToDraw& left, ReadStats& stats,
                     const std::function<void(std::size_t k, Real probability, Vec2 u)>& take) const {
        if (e.group != nullptr) {
            draw_in_part(e, key, normal, left, stats, take);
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
            add(weight * by_place(e, nullptr, stats, random, broad));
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

    bool Lamps::has_broad() const {
        for (std::size_t k = 0; k < connector_.sources().size(); ++k) {
            if (connector_.parts(k, false).broad) {
                return true;
            }
        }
        return false;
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

    Colour Lamps::response(const Event& e, const ArrivalPlace& place) const {
        const UnifiedCell& c = carrier_.cell(e.cell);
        const Real spread = place.spread(e.point);
        if (!(spread > 0.0)) {
            return {};
        }
        const Toward to = place.far ? Toward{false, c.placement.to_local_direction(place.direction(e.point))}
                                    : Toward{true, c.placement.to_local(place.from)};
        Colour sum = c.rays.kernel ? c.rays.kernel(e.answer.handle, to).value : Colour{};
        for (int i = 0; c.rays.line_kernel && i < e.answer.lines; ++i) {
            if (const auto slot = c.rays.line_kernel(e.answer.handle, i, to)) {
                sum = sum + slot->value;
            }
        }
        return spread * sum;
    }

    Colour Lamps::through_slots(const Event& e, ReadStats& stats) const {
        Colour sum{};
        const RayPart& rays = carrier_.cell(e.cell).rays;
        if (!rays.line || !rays.line_kernel || e.answer.lines <= 0) {
            return sum;
        }
        const auto take = [&](std::size_t k) {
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

    Colour Lamps::slot_light(const Event& e, const GoesOn& g, std::uint64_t slot_key, Real floor,
                             ReadStats& stats) const {
        if (index_ != nullptr) {
            return slot_by_place(e, g, slot_key, stats);
        }
        Colour light{};
        const int gs = options_.g_direct_surface;
        const Real scale = Real(1) / (static_cast<Real>(gs) * gs);
        for (const int s : surfaces_) {
            const bool whole = sees_whole(e, s);
            if (!whole && settled(e, s)) {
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
    Colour Lamps::slot_by_place(const Event& e, const GoesOn& g, std::uint64_t slot_key, ReadStats& stats) const {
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
            const Real floor = shared(cell) ? density_floor(cell, e.point) : Real(0);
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
        const ToDraw left = take_near(e, every_side, nullptr, stats, [&](int cell) { one_lamp(cell); });
        if (left.draws == 0) {
            return light;
        }
        SlotTerm chosen;
        int chosen_cell = -1;
        Real all = 0, chosen_size = 0, u = number(slot_key, PURPOSE_LAMP_KEPT);
        draw(e, slot_key, every_side, left, stats, [&](std::size_t k, Real probability, Vec2 point) {
            const int cell = connector_.sources()[k];
            const Real floor = shared(cell) ? density_floor(cell, e.point) : Real(0);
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
