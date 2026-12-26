#include "event.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/query_counts.hpp"

namespace bolt {

    using namespace line_keys;

    Colour Reader::Walk::Event::discrete_slots() {
        Colour sum{};
        if (!unified_.rays.line || !unified_.rays.line_kernel || answer_.lines <= 0) {
            return sum;
        }
        const Vec3 point = unified_.placement.to_world(answer_.point);
        if (reader_.lamps_by_place_) {
            return reader_.lamps_by_place_->through_slots({cell_, answer_, point, r_.stream, r_.sample, p_.key}, st_);
        }
        for (std::size_t k = 0; k < n_sources_; ++k) {
            const Vec2 u{w_.uniform(p_, purpose_points(k)), w_.uniform(p_, purpose_points(k) + 1)};
            sum = sum + reader_.connector_.discrete_slots(cell_, answer_, point, p_.key, k, u, &st_);
        }
        return sum;
    }

    void Reader::Walk::Event::next_slots(Packet& child, const GoesOn& g) {
        // In the split read the selected slot also estimates its next discrete term.
        // Its weight already includes the selection factor; do not divide it again.
        if ((reader_.options_.gather == GatherMode::SPLIT && r_.lookup) || !g.of_lattice || g.factor <= 1 ||
            n_sources_ == 0) {
            return;
        }
        child.slot_share = Real(1) / g.factor;
        for (int j = answer_.lines - static_cast<int>(g.factor); j < answer_.lines; ++j) {
            if (j == g.index) {
                continue;
            }
            const auto purpose = PURPOSE_LINE + 2 * j;
            const Vec2 u{w_.uniform(p_, purpose), w_.uniform(p_, purpose + 1)};
            if (auto* q = query_counts()) {
                ++q->slots;
            }
            const LineDraw d = unified_.rays.line(answer_.handle, j, u);
            Packet side = child;
            side.slots_only = true;
            side.point = unified_.placement.to_world(d.origin);
            side.direction = continues_straight(line_, d.direction)
                                 ? p_.direction
                                 : unified_.placement.to_world_direction(d.direction);
            side.weight = g.factor * (p_.weight * d.weight);
            side.key = mix64(p_.key ^ (KEY_LINE * (j + 1)));
            ++st_.chain_lines;
            light_ = light_ + reader_.run(side, r_, bare_);
        }
    }

    Real Reader::Walk::Event::lamp_share(Real density) const {
        return density >= 0 && std::isfinite(density) ? Real(1) / (1 + density / floor_) : Real(0);
    }

    void Reader::Walk::Event::find_floor(Vec3 x) {
        if (floor_ < 0) {
            floor_ = std::numeric_limits<Real>::infinity();
            for (const int s : reader_.surface_sources_) {
                const auto& src = reader_.carrier_.cell(s);
                const Real b = src.source.toward_density_lower(src.placement.to_local(x));
                if (!(b > 0) || !std::isfinite(b)) {
                    floor_ = 0;
                    break;
                }
                floor_ = std::min(floor_, b);
            }
        }
    }

    Colour Reader::Walk::Event::surface_points(const GoesOn& g, Vec3 x, std::uint64_t key) {
        Colour light{};
        const int gs = reader_.options_.g_direct_surface;
        const Real scale = Real(1) / (static_cast<Real>(gs) * gs);
        for (const int s : reader_.surface_sources_) {
            const auto& src = reader_.carrier_.cell(s);
            const auto seed = mix64(key ^ mix64(static_cast<std::uint64_t>(s)));
            const Vec2 u{keyed_uniform(r_.stream, r_.sample, seed, PURPOSE_POINTS),
                         keyed_uniform(r_.stream, r_.sample, seed, PURPOSE_POINTS + 1)};
            // gs x gs points a surface source: one is the keyed draw itself, more are a lattice shifted by
            // it on the torus, each point uniform and the mean unbiased.
            for (int k = 0; k < gs * gs; ++k) {
                const Vec2 point = lattice_point(k, u);
                const auto t = src.source.toward(src.placement.to_local(x), point);
                if (!t.reachable || !(t.density > 0) || !(largest(t.radiance) > 0)) {
                    continue;
                }
                const Vec3 target = src.placement.to_world(t.point);
                const Vec3 d = target - x;
                const Real r2 = dot(d, d);
                if (!(r2 > 0)) {
                    continue;
                }
                Real inv_pdf = 1 / t.density;
                if (t.measure == DensityMeasure::AREA) {
                    const Real cosine = -dot(src.placement.to_world_direction(t.normal), d) / std::sqrt(r2);
                    if (!(cosine > 0)) {
                        continue;
                    }
                    inv_pdf *= cosine / r2;
                }
                const auto kv = unified_.rays.line_kernel(answer_.handle, g.index,
                                                          Toward{true, unified_.placement.to_local(target)});
                if (!kv || !(largest(kv->value) > 0)) {
                    continue;
                }
                ++st_.connections;
                const Colour T = segment_transmittance(reader_.carrier_, cell_, kv->leaving, target, s, key);
                if (!(largest(T) > 0)) {
                    ++st_.blocked;
                    continue;
                }
                light = light + (scale * (lamp_share(kv->density) * inv_pdf)) * (kv->value * T * t.radiance);
            }
        }
        return light;
    }

    void Reader::Walk::Event::split_surface(Packet& child, const GoesOn& g, Vec3 direction, bool straight) {
        child.hit_share = straight ? p_.hit_share : Real(1);
        child.hit_density = straight ? p_.hit_density : Real(-1);
        if (reader_.surface_sources_.empty() || !unified_.rays.line_kernel || bare_) {
            return;
        }
        const auto response = unified_.rays.line_kernel(answer_.handle, g.index, Toward{false, direction});
        if (!response) {
            return;
        }
        const Vec3 x = unified_.placement.to_world(answer_.point);
        if (reader_.lamps_by_place_) {
            const front::Lamps::SlotShare share = reader_.lamps_by_place_->share_slot(
                {cell_, answer_, x, r_.stream, r_.sample, p_.key}, g, direction, child.key, floor_, st_);
            child.hit_density = share.density;
            child.hit_from = x;
            const Colour direct = g.factor * (p_.weight * share.light);
            light_ = light_ + p_.share * direct;
            w_.note(p_, direct);
            if (!p_.reader && r_.tally != nullptr) {
                r_.tally->carried = r_.tally->carried + p_.share * direct;
            }
            return;
        }
        find_floor(x);
        if (!(floor_ > 0)) {
            return;
        }
        // Avoid cancellation for a small but nonzero line share.
        const Real pdf = response->density;
        child.hit_share = pdf >= 0 && pdf < floor_ ? (pdf / floor_) / (1 + pdf / floor_) : 1 - lamp_share(pdf);
        const Colour light = surface_points(g, x, child.key);
        const Colour direct = g.factor * (p_.weight * light);
        light_ = light_ + p_.share * direct;
        w_.note(p_, direct);
        if (!p_.reader && r_.tally != nullptr) {
            r_.tally->carried = r_.tally->carried + p_.share * direct;
        }
    }

    Reader::Packet Reader::Walk::Event::slot_child(const GoesOn& g) {
        const int i = g.index;
        const std::uint64_t purpose = PURPOSE_LINE + 2 * i;
        const Vec2 u{w_.uniform(p_, purpose), w_.uniform(p_, purpose + 1)};
        if (auto* q = query_counts()) {
            ++q->slots;
        }
        const LineDraw d = unified_.rays.line(answer_.handle, i, u);
        Packet child = p_;
        child.at = Packet::At::LEAVE;
        child.point = unified_.placement.to_world(d.origin);
        const bool straight = continues_straight(line_, d.direction);
        child.direction = straight ? p_.direction : unified_.placement.to_world_direction(d.direction);
        child.handle = answer_.handle;
        child.weight = g.factor * (p_.weight * d.weight);
        child.lattice_spent = p_.lattice_spent || g.of_lattice;
        child.connected = straight && p_.connected;
        child.mapped_taken = straight && p_.mapped_taken;
        child.since = 0.0;
        child.key = mix64(p_.key ^ (KEY_LINE * (i + 1)));
        child.conditional = nullptr;
        split_surface(child, g, d.direction, straight);
        next_slots(child, g);
        return child;
    }

    bool Reader::Walk::Event::ray_only() {
        p_.events += 1;
        if (answer_.value && (answer_.handle.collision || reader_.counted(p_, cell_))) {
            light_ = light_ + p_.share * (hit_share_ * *answer_.value);
            w_.note(p_, hit_share_ * *answer_.value);
        }
        // Only the mixed component was read at the face. A discrete source
        // followed by a ray slot is part of the never-mixed tail.
        const Colour slots = slot_share_ * (p_.weight * discrete_slots());
        light_ = light_ + p_.share * slots;
        w_.note(p_, slots);
        // A walk by lines alone draws ONE line of a lobe's lattice at every event (the
        // classical rule: one line an event for what is drawn).
        // The HEAVIEST of the lines goes on in this same loop and only the others start a
        // run of their own: the others' weights fall by half or more a level (the lines
        // of an event share its weight), so the depth of the recursion is the logarithm of
        // the cut's weight, never a chain's length (light caught between the sides of a
        // glass solid goes on for a thousand events).
        const std::vector<GoesOn> on = lines_that_go_on(unified_.rays.line ? answer_.lines : 0, answer_.handle.lattice,
                                                        true, w_.uniform(p_, PURPOSE_LATTICE_PICK));
        if (on.empty()) {
            return false;
        }
        std::vector<Packet> children;
        children.reserve(on.size());
        std::size_t heaviest = 0;
        for (const GoesOn& g : on) {
            const int i = g.index;
            Packet child = slot_child(g);
            if (sharp_split(answer_.lines, answer_.handle.lattice, i) && !w_.selected(child)) {
                continue;
            }
            if (largest(child.weight) > largest(children.empty() ? Colour{} : children[heaviest].weight)) {
                heaviest = children.size();
            }
            children.push_back(child);
        }
        for (std::size_t k = 0; k < children.size(); ++k) {
            if (k != heaviest) {
                light_ = light_ + reader_.run(children[k], r_, bare_);
            }
        }
        if (children.empty()) {
            return false;
        }
        p_ = children[heaviest];
        return true;
    }

    void Reader::Walk::Event::send_slots() {
        // A lobe's lattice goes on whole the first time the chain meets one; after that one
        // line of a lattice, or the lattices would multiply at every event of the chain.
        for (GoesOn g : lines_that_go_on(unified_.rays.line ? answer_.lines : 0, answer_.handle.lattice,
                                         p_.lattice_spent, w_.uniform(p_, PURPOSE_LATTICE_PICK))) {
            // Stratify only lattice slots. A selected slot carries its stratum's multiplicity,
            // including at its next discrete response. Exact delta branches are never thinned here.
            if (reader_.options_.gather == GatherMode::SPLIT && r_.lookup && g.of_lattice && !p_.lattice_spent &&
                reader_.options_.lobes > 0 && answer_.handle.lattice > reader_.options_.lobes) {
                const int count = answer_.handle.lattice;
                const int j = g.index - (answer_.lines - count);
                const auto groups = static_cast<std::int64_t>(reader_.options_.lobes);
                const auto group = ((static_cast<std::int64_t>(j) + 1) * groups - 1) / count;
                const int begin = static_cast<int>(group * count / groups);
                const int size = static_cast<int>((group + 1) * count / groups) - begin;
                if (j - begin != static_cast<int>(mix64(p_.key ^ mix64(KEY_LATTICE + group)) % size)) {
                    continue;
                }
                g.factor = static_cast<Real>(size);
            }
            const int i = g.index;
            ++st_.chain_lines;
            if (r_.tally)
                r_.tally->random = true;
            Packet child = slot_child(g);
            if (!sharp_split(answer_.lines, answer_.handle.lattice, i) || w_.selected(child)) {
                r_.stack.push_back(child);
            }
        }
    }

}  // namespace bolt
