#include "event.hpp"

#include <algorithm>
#include <cmath>

#include "../angular/conditional.hpp"
#include "../angular/domains.hpp"
#include "../angular/split_domain.hpp"
#include "bolt/backend/read/angular.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/query_counts.hpp"

namespace bolt {

    using namespace line_keys;

    namespace {

        // The bare lines are lines of the read: the counts they made are the run's (their answers as
        // `bare_steps`, so that the answers of the picture and of the reader's own light stay apart),
        // the weight of the lines their cells ended by a budget and the reads they could not make included.
        void keep_bare_counts(ReadStats& to, const ReadStats& bare) {
            to.bare_steps += bare.steps;
            to.bare_walks += bare.outgoing_walks;
            to.map_unsure += bare.map_unsure;
            to.patch_unsure += bare.patch_unsure;
            to.patch_probes += bare.patch_probes;
            to.map_seen += bare.map_seen;
            to.map_hidden += bare.map_hidden;
            to.map_asked += bare.map_asked;
            to.bin_visibility += bare.bin_visibility;
            to.medium_probes += bare.medium_probes;
            to.support_triangles += bare.support_triangles;
            to.support_bounds += bare.support_bounds;
            to.box_tests += bare.box_tests;
            to.box_skipped += bare.box_skipped;
            to.support_requests += bare.support_requests;
            to.support_success += bare.support_success;
            to.area_draws += bare.area_draws;
            to.area_proposals += bare.area_proposals;
            to.area_accepted += bare.area_accepted;
            to.area_splits += bare.area_splits;
            to.shadow_clip_edges += bare.shadow_clip_edges;
            to.empty_stretches += bare.empty_stretches;
            to.connections += bare.connections;
            to.blocked += bare.blocked;
            to.unresolved_lines += bare.unresolved_lines;
            to.unresolved_weight = to.unresolved_weight + bare.unresolved_weight;
            to.field_only_ends += bare.field_only_ends;
            to.face_unheld += bare.face_unheld;
            to.row_item_missing += bare.row_item_missing;
            to.segment_rows += bare.segment_rows;
            to.arrival_map += bare.arrival_map;
        }

    }  // namespace

    void Reader::Walk::Event::go_on() {
        const int n = answer_.lines;
        // One draw of the field-law line continues the line; the reader's own
        // light stays the first event's.
        const Vec2 u = p_.conditional
                           ? p_.conditional->sample(cell_)
                           : Vec2{w_.uniform(p_, PURPOSE_LINE + 2 * n), w_.uniform(p_, PURPOSE_LINE + 2 * n + 1)};
        p_.conditional = nullptr;
        if (auto* q = query_counts()) {
            ++q->continuations;
        }
        const LineDraw d = unified_.rays.line(answer_.handle, n, u);
        p_.at = Packet::At::LEAVE;
        p_.point = unified_.placement.to_world(d.origin);
        p_.direction = unified_.placement.to_world_direction(d.direction);
        p_.handle = answer_.handle;
        p_.weight = p_.weight * d.weight;
        p_.connected = static_cast<bool>(unified_.rays.kernel);
        p_.since = 0.0;
        p_.key = mix64(p_.key ^ (KEY_LINE * (n + 1)));
        p_.pushes += 1;
        p_.mapped_taken = took_maps_;
    }

    Reader::Packet Reader::Walk::Event::reader_line(Vec3 point, Vec3 direction, Colour weight, bool connected) const {
        Packet child = p_;
        child.at = Packet::At::LEAVE;
        child.point = point;
        child.direction = direction;
        child.handle = answer_.handle;
        child.weight = weight;
        child.connected = connected;
        child.reader = true;
        child.pushes = p_.pushes + 1;
        child.mapped_taken = took_maps_;
        child.origin_weight = p_.weight;
        child.since = 0;
        return child;
    }

    Reader::Packet Reader::Walk::Event::drawn_line(const LineDraw& d) const {
        return reader_line(unified_.placement.to_world(d.origin), unified_.placement.to_world_direction(d.direction),
                           p_.weight * d.weight, static_cast<bool>(unified_.rays.kernel));
    }

    void Reader::Walk::Event::by_angle() {
        const int n = answer_.lines;
        ++st_.angular_events;
        if (reader_.in_.projection && reader_.options_.push == 2 && p_.pushes == 0 && !answer_.lines &&
            !answer_.segment_row_items && !answer_.value && reader_.connectable_ && unified_.rays.kernel &&
            unified_.abilities.has(Ability::DIFFUSE_SURFACE_POINT) && unified_.abilities.diffuse_point) {
            Colour field{};
            if (const auto point = unified_.abilities.diffuse_point(answer_.handle);
                point && reader_.in_.projection->read(unified_.placement.to_world(point->point),
                                                      unified_.placement.to_world_direction(point->geometric_normal),
                                                      point->reflectance, field, st_)) {
                light_ = light_ + p_.share * (p_.weight * field);
                return;
            }
        }
        if (r_.tally) {
            r_.tally->random = true;
        }
        Run inner;
        inner.lookup = true;
        inner.stats = &st_;
        inner.stream = r_.stream;
        inner.sample = r_.sample;
        angular::Conditional conditional;
        const bool paired = reader_.options_.push == 2 && !p_.pushes;
        auto* counts = query_counts();
        const auto draw = [&](Vec2 u, std::uint64_t key, bool pilot, Real area) {
            if (counts) {
                ++counts->angular_draws;
            }
            ++(pilot ? st_.angular_pilots : st_.angular_domains);
            const LineDraw d = unified_.rays.line(answer_.handle, n, u);
            Packet child = drawn_line(d);
            child.key = key;
            child.share = pilot ? Real(1) : p_.share * area;
            child.conditional = paired ? &conditional : nullptr;
            return child;
        };
        const auto carry = [&](const Packet& child, bool pilot) {
            if (!(largest(child.weight) > 0)) {
                return Colour{};
            }
            ++st_.angular_lines;
            ++st_.lattice_lines;
            inner.tally = pilot ? nullptr : r_.tally;
            inner.stack.push_back(child);
            Colour answer{};
            while (!inner.stack.empty()) {
                const auto next = inner.stack.back();
                inner.stack.pop_back();
                answer = answer + reader_.run(next, inner, false);
            }
            return answer;
        };
        if (paired) {
            // Use 4g² equal-weight root draws at two pushes.
            // Each cell gets a conditional sequence, independent
            // of the first lattice and of the per-draw transport keys.
            const int g = 2 * reader_.options_.g;
            const int count = g * g, stride = rank_stride(g);
            const Real ou = w_.uniform(p_, PURPOSE_LATTICE), ov = w_.uniform(p_, PURPOSE_LATTICE + 1);
            conditional.seed = mix64(p_.key ^ 0x099db15e69305dabULL);
            std::vector<Packet> roots;
            // Buffer at most one block. Noncompact carriers stream one root at a time.
            const int block = reader_.carrier_.compact_view() ? std::min(count, 64) : 1;
            roots.reserve(block);
            Colour sum{};
            for (int j = 0; j < count; ++j) {
                const int k = static_cast<int>((static_cast<std::uint64_t>(j) * stride) % count);
                const Vec2 u{shifted(j, count, ou), shifted(k, count, ov)};
                auto root = draw(u, mix64(p_.key ^ (KEY_LATTICE * (j + 1))), false, Real(1) / count);
                if (largest(root.weight) > 0) {
                    roots.push_back(root);
                }
                if (static_cast<int>(roots.size()) == block || j + 1 == count) {
                    inner.view.prepare(cell_, roots);
                    for (const auto& child : roots) {
                        sum = sum + carry(child, false);
                    }
                    roots.clear();
                }
            }
            light_ = light_ + sum;
            return;
        }
        const auto evaluate = [&](Vec2 u, std::uint64_t key, bool pilot, Real area) {
            return carry(draw(u, key, pilot, area), pilot);
        };
        light_ = light_ + angular::integrate(reader_.options_.g, mix64(p_.key ^ KEY_LATTICE), evaluate);
    }

    bool Reader::Walk::Event::by_split(int g, SplitDomain& domain, bool& projected, std::vector<Packet>& lines) {
        bool complete = false;
        if (reader_.in_.split && !answer_.lines && !answer_.value && !answer_.segment_row_items &&
            reader_.connectable_ && unified_.rays.kernel && unified_.abilities.has(Ability::DIFFUSE_SURFACE_POINT) &&
            unified_.abilities.diffuse_point) {
            Colour complement{};
            if (const auto pt = unified_.abilities.diffuse_point(answer_.handle);
                pt && reader_.in_.split->read(at_, unified_.placement.to_world_direction(pt->geometric_normal),
                                              pt->reflectance, complement, domain, st_)) {
                projected = true;
                light_ = light_ + p_.share * (p_.weight * complement);
                complete = domain.planes.empty();
                const Real mu = domain.measure;
                if (!complete && mu > 0 && mu <= 1) {
                    const int goal = std::max(1, int(std::ceil(mu * g * g - Real(.5))));
                    int tries = 0;
                    // Never trace a partial batch: rejection failure uses the independently shifted rank lattice.
                    for (; tries < 4 * g * g + 16 && int(lines.size()) < goal; ++tries) {
                        const auto purpose = 0x23f8c0b01a4fe02dULL + 2 * tries;
                        Vec3 w;
                        if (!domain.propose(w_.uniform(p_, purpose), w_.uniform(p_, purpose + 1), w)) {
                            continue;
                        }
                        Packet child = reader_line(at_, w, p_.weight * pt->reflectance, true);
                        child.share = p_.share * mu / goal;
                        child.key = mix64(p_.key ^ (KEY_LATTICE * (1 + lines.size())));
                        lines.push_back(child);
                    }
                    st_.angular_pilots += tries;
                    if (auto* counts = query_counts()) {
                        counts->rank_draws += tries;
                    }
                    if (int(lines.size()) == goal) {
                        complete = true;
                        ++st_.angular_domains;
                        if (r_.tally) {
                            r_.tally->random = true;
                        }
                    } else {
                        lines.clear();
                        ++st_.angular_lines;
                    }
                }
            }
        }
        return complete;
    }

    void Reader::Walk::Event::draw_lattice(int g, bool split, bool rank, const SplitDomain* domain,
                                           std::vector<Packet>& lines) {
        const int n = answer_.lines;
        const Real ou = w_.uniform(p_, PURPOSE_LATTICE), ov = w_.uniform(p_, PURPOSE_LATTICE + 1);
        const int stride = rank ? rank_stride(g) : 0;
        if (auto* counts = query_counts()) {
            (rank ? counts->rank_draws : counts->grid_draws) += static_cast<long long>(g) * g;
        }
        // Both lattices use a random shift. Decide before
        // discarding zero weights: a different repetition may reach a nonzero direction.
        if (r_.lookup && !bare_ && r_.tally != nullptr) {
            r_.tally->random = true;
        }
        lines.reserve(static_cast<std::size_t>(g) * static_cast<std::size_t>(g));
        for (int b = 0; b < g; ++b) {
            for (int aa = 0; aa < g; ++aa) {
                Vec2 u;
                if (rank) {
                    const int count = g * g, j = aa + g * b;
                    // One per quadrant and per quarter strip before the common shift.
                    constexpr int quarter[4] = {1, 3, 2, 0};
                    const int k = split && reader_.options_.shell > 1 && g == 2
                                      ? quarter[j]
                                      : static_cast<int>((static_cast<std::uint64_t>(j) * stride) % count);
                    u = {shifted(j, count, ou), shifted(k, count, ov)};
                } else {
                    u = {shifted(aa, g, ou), shifted(b, g, ov)};
                }
                const LineDraw d = unified_.rays.line(answer_.handle, n, u);
                Packet child = drawn_line(d);
                child.share = p_.share / (static_cast<Real>(g) * g);
                child.key = mix64(p_.key ^ (KEY_LATTICE * (1 + aa + g * b)));
                if (!domain || domain->contains(child.direction, 0, domain->planes.size())) {
                    lines.push_back(child);
                }
            }
        }
    }

    Colour Reader::Walk::Event::own_light(int g, const std::vector<Packet>& lines) {
        Colour sum{};
        for (const Packet& q : lines) {
            Packet unit = q;
            unit.weight = ratio(q.weight, p_.weight);
            unit.origin_weight = Colour{1.0, 1.0, 1.0};
            unit.share = 1.0;
            sum = sum + reader_.run(unit, r_, true);
        }
        const Colour lref = direct_ + slot_response_ + (1.0 / (static_cast<Real>(g) * g)) * sum;
        // The reader's own light's lines are lines of the read: their answers, empty stretches and
        // connections are kept (the bare run's counts go into the run's).
        keep_bare_counts(*r_.stats, r_.scratch);
        r_.scratch = ReadStats{};
        return lref;
    }

    void Reader::Walk::Event::by_lattice() {
        // A camera event: the lattice of g x g draws of the field-law line, shifted
        // by a keyed offset, each carried on as a line that may read.
        const int g = r_.probe ? 1 : reader_.options_.g;
        const bool split = reader_.options_.gather == GatherMode::SPLIT;
        const bool rank = (split || reader_.options_.gather == GatherMode::RANK) && pushing_ && !bare_;
        SplitDomain domain;
        bool projected = false;
        std::vector<Packet> lines;
        if (!(split && rank && by_split(g, domain, projected, lines))) {
            draw_lattice(g, split, rank, projected ? &domain : nullptr, lines);
        }
        // A draw of weight 0 carries nothing (an event whose field law has no weight:
        // a glass ball, a forward-peaked medium): it is not carried.
        lines.erase(
            std::remove_if(lines.begin(), lines.end(), [](const Packet& q) { return !(largest(q.weight) > 0.0); }),
            lines.end());
        st_.lattice_lines += static_cast<long>(lines.size());
        // The reader's own light (section 7), needed only where the boundary is
        // neither end: the direct light and the same lines read at their first face,
        // per unit weight.
        const Colour lref = !bare_ && e_ > 0.0 && !std::isinf(e_) ? own_light(g, lines) : Colour{};
        if (rank && reader_.carrier_.compact_view()) {
            r_.view.prepare(cell_, lines);
        }
        for (Packet& q : lines) {
            q.shell_pending =
                !r_.probe && split && rank && reader_.options_.shell > 1 && q.connected && !q.slots_only && !q.ray_only;
            q.lref = lref;
            r_.stack.push_back(q);
        }
    }

}  // namespace bolt
