#include "bolt/backend/read/front/lamps.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"

#include "../line_keys.hpp"

namespace bolt::front {

    using namespace line_keys;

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
            const Source& s = carrier.cell(sources[k]).source;
            // A lamp with extent alone: every point its connection gives is one a line can reach.
            const bool extent = index->index->holds(sources[k]) && !s.toward_rays && s.unmapped.empty() &&
                                std::all_of(s.pencils.begin(), s.pencils.end(),
                                            [](const SourcePencil& p) { return p.in_field || p.spacing > 0; });
            if (extent) {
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
                broad = connector_.broad(e.cell, e.answer, e.point, unit, e.key, k, Vec2{ou, ov}, options_.sky_draws,
                                         &stats);
            }
        }
        if (!parts.one) {
            return broad;  // The maps hold the rest, or there is none.
        }
        Colour sum{};
        for (int j = 0; j < gd * gd; ++j) {
            const Vec2 u = lattice_point(j, Vec2{ou + Real(0.5), ov + Real(0.5)});
            sum = sum + connector_.connection(e.cell, e.answer, e.point, unit, e.key, k, u, &stats);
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
        Colour all{};
        for (std::size_t k = 0; k < connector_.sources().size(); ++k) {
            all = all + one_source(e, k, stats, random, broad);
        }
        if (by_maps_ && fixed != nullptr && fixed->known) {
            return all + fixed->light;
        }
        if (by_maps_) {
            const Colour mapped = maps_.direct(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, &stats, sky);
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
        std::vector<SourceItem> near;
        stats.lamp_tests += index_->index->near(e.point, e.point, normal, options_.lamp_near * 2 * PI, &near);
        std::vector<int> mapped = other_maps_;
        int taken = 0;
        for (const SourceItem& lamp : near) {
            const int k = place_of_[static_cast<std::size_t>(lamp.cell)];
            if (k < 0) {
                continue;
            }
            ++stats.lamps_near;
            ++taken;
            if (by_maps_ && maps_.mapped(lamp.cell)) {
                mapped.push_back(lamp.cell);
            } else {
                all = all + one_source(e, static_cast<std::size_t>(k), stats, random, broad);
            }
        }
        if (!mapped.empty()) {
            all = all + maps_.direct(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, &stats, sky, &mapped);
        }
        random = true;
        // (One at least: what is not near has light too.)
        const int n = std::max(1, options_.lamp_draws - taken);
        Colour sum{};
        draw(e, e.key, normal, near, n, stats, [&](std::size_t k, Real probability, Vec2 u) {
            sum = sum + (1 / probability) * connector_.connection(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0},
                                                                  e.key, k, u, &stats);
        });
        return all + (Real(1) / static_cast<Real>(n)) * sum;
    }

    void Lamps::draw(const Event& e, std::uint64_t key, Vec3 normal, const std::vector<SourceItem>& near, int n,
                     ReadStats& stats, const std::function<void(std::size_t k, Real probability, Vec2 u)>& take) const {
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
                sum = sum + connector_.broad(e.cell, e.answer, e.point, Colour{1.0, 1.0, 1.0}, e.key, k,
                                             {e.uniform(purpose), e.uniform(purpose + 1)}, options_.sky_draws, &stats);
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
        const auto sent = [&](const SlotTerm& term, Real scale, int cell) {
            ++stats.connections;
            const Colour T = segment_transmittance(carrier_, e.cell, term.leaving, term.target, cell, slot_key);
            stats.blocked += largest(T) > 0 ? 0 : 1;
            return term.light(scale, T);
        };
        const int gs = options_.g_direct_surface;
        Colour light{};
        const auto one_lamp = [&](int cell) {
            const Real floor = shared(cell) ? density_floor(cell, e.point) : Real(0);
            if (!(floor > 0)) {
                return;
            }
            const std::uint64_t seed = mix64(slot_key ^ mix64(static_cast<std::uint64_t>(cell)));
            const Vec2 u{number(seed, PURPOSE_POINTS), number(seed, PURPOSE_POINTS + 1)};
            for (int k = 0; k < gs * gs; ++k) {
                const SlotTerm term = slot_term(e, g, cell, lattice_point(k, u), floor);
                if (term.factor > 0) {
                    light = light + sent(term, Real(1) / static_cast<Real>(gs * gs), cell);
                }
            }
        };
        for (const std::size_t k : others_) {
            one_lamp(connector_.sources()[k]);
        }
        // A lobe can send through the surface as well as from it: the lamps of every side.
        const Vec3 every_side{};
        std::vector<SourceItem> near;
        stats.lamp_tests += index_->index->near(e.point, e.point, every_side, options_.lamp_near * 2 * PI, &near);
        int taken = 0;
        for (const SourceItem& lamp : near) {
            if (place_of_[static_cast<std::size_t>(lamp.cell)] >= 0) {
                ++stats.lamps_near;
                ++taken;
                one_lamp(lamp.cell);
            }
        }
        // As many as an event draws beside its near ones.
        const int n = std::max(1, options_.lamp_draws - taken);
        SlotTerm chosen;
        int chosen_cell = -1;
        Real all = 0, chosen_size = 0, u = number(slot_key, PURPOSE_LAMP_KEPT);
        draw(e, slot_key, every_side, near, n, stats, [&](std::size_t k, Real probability, Vec2 point) {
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
            light = light + sent(chosen, all / (chosen_size * static_cast<Real>(n)), chosen_cell);
        }
        return light;
    }

}  // namespace bolt::front
