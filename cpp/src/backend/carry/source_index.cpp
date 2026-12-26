#include "bolt/backend/carry/source_index.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>
#include <utility>

#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"

namespace bolt {

    namespace {

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        Real angle_of(Real cosine) {
            return std::acos(std::clamp(cosine, Real(-1), Real(1)));
        }

        Vec3 lower(Vec3 a, Vec3 b) {
            return {std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)};
        }
        Vec3 upper(Vec3 a, Vec3 b) {
            return {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)};
        }

        // The empty space's light found by a line that leaves the scene: a sky, by its function or, where
        // it gives none, by a connection that a line can reach.
        bool is_sky(const UnifiedCell& cell) {
            if (cell.source.sky) {
                return true;
            }
            if (!cell.source.toward || !cell.source.pencils.empty() || !cell.source.unmapped.empty()) {
                return false;
            }
            const SourceBounds& b = cell.source.bounds;
            return cell.source.toward(Real(0.5) * (b.box_lo + b.box_hi), {Real(0.5), Real(0.5)}).reachable;
        }

    }  // namespace

    void SourceIndex::take_pencils(const UnifiedCell& cell, int c, std::vector<Emitters>* narrow,
                                   std::vector<SourceItem>* everywhere) {
        const std::size_t mapped = cell.source.pencils.size();
        for (std::size_t k = 0; k < mapped + cell.source.unmapped.size(); ++k) {
            const SourcePencil& p = k < mapped ? cell.source.pencils[k] : cell.source.unmapped[k - mapped];
            // A pencil of light that is in the field form, or a point that stands for a piece of an emitter with
            // extent, is no source of its own here.
            if (p.in_field || p.spacing > 0) {
                continue;
            }
            const SourceItem item{c, static_cast<int>(k)};
            if (p.shape == SourcePencil::Shape::PARALLEL) {
                everywhere->push_back(item);
                continue;
            }
            Emitters e;
            e.source = item;
            e.lo = e.hi = cell.placement.to_world(p.origin);
            e.power = largest(p.power);
            if (p.shape != SourcePencil::Shape::SPHERE && length(p.axis) > 0) {
                e.axis = normalize(cell.placement.to_world_direction(p.axis));
                e.cone_cosine = p.shape == SourcePencil::Shape::HEMISPHERE ? Real(0) : std::cos(p.cone_angle);
            }
            narrow->push_back(e);
        }
    }

    void SourceIndex::take_empty_space(const UnifiedCell& cell, int c, std::vector<Emitters>* narrow) {
        const SourceBounds& b = cell.source.bounds;
        if (is_sky(cell)) {
            // The irradiance under a sky is at most its power over the disc of the sphere that holds the scene; the
            // power stated is the whole space's, a sun's and a lamp's without extent too.
            const Real radius = Real(0.5) * (b.box_hi.x - b.box_lo.x);
            Colour power = b.power;
            for (const SourcePencil& p : cell.source.pencils) {
                power = p.in_field ? power : power - p.power;
            }
            for (const SourcePencil& p : cell.source.unmapped) {
                power = power - p.power;
            }
            sky_cells_.push_back(c);
            skies_.push_back({{c, -1}, radius > 0 ? largest(power) / (PI * radius * radius) : Real(0), 0});
        } else if (cell.source.pencils.empty() && cell.source.unmapped.empty()) {
            everywhere_.push_back({c, -1});
        }
        take_pencils(cell, c, narrow, &everywhere_);
    }

    SourceIndex::Emitters SourceIndex::emitters_of(const UnifiedCell& cell, int c) {
        Emitters e;
        e.source = {c, -1};
        e.power = largest(cell.source.bounds.power);
        e.radiance = cell.source.bounds.radiance;
        for (const AnalyticEmitter& a : cell.abilities.emitters) {
            e.radiance = std::max(e.radiance, largest(a.radiance));
        }
        bool first = true;
        for (const FaceGeometry& f : cell.geometry.faces) {
            for (const Vec2 st : f.polygon) {
                const Vec3 p = cell.placement.to_world(f.point(st));
                e.lo = first ? p : lower(e.lo, p);
                e.hi = first ? p : upper(e.hi, p);
                first = false;
            }
        }
        e.lamp_lo = e.lo;
        e.lamp_hi = e.hi;
        return e;
    }

    namespace {

        std::vector<const UnifiedCell*> cells_of(const Carrier& carrier) {
            std::vector<const UnifiedCell*> cells;
            for (int c = 0; c < carrier.count(); ++c) {
                cells.push_back(&carrier.cell(c));
            }
            return cells;
        }

        bool has_source(const UnifiedCell& cell) {
            return cell.source.present() || cell.callbacks.express_source;
        }

    }  // namespace

    SourceIndex::SourceIndex(const Carrier& carrier)
        : SourceIndex(carrier, cells_of(carrier),
                      {std::vector<int>(static_cast<std::size_t>(carrier.count()), -1),
                       std::vector<char>(static_cast<std::size_t>(carrier.count()), 0)}) {
    }

    SourceIndex::SourceIndex(const Carrier& carrier, const std::vector<const UnifiedCell*>& cells,
                             const ScaleTree& tree) {
        std::vector<Emitters> narrow;
        for (int c = 0; c < carrier.count(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            if (!has_source(cell)) {
                continue;
            }
            if (cell.abilities.has(Ability::EMPTY)) {
                take_empty_space(cell, c, &narrow);
            } else {
                take_pencils(cell, c, &narrow, &everywhere_);
            }
        }
        build_lamps(carrier, cells, tree);
        if (!narrow.empty()) {
            const Place place = [&](const Emitters& leaf) {
                narrow_.nodes.push_back(leaf);
                return static_cast<int>(narrow_.nodes.size()) - 1;
            };
            narrow_.root = build(narrow, 0, static_cast<int>(narrow.size()), place, &narrow_);
        }
    }

    void SourceIndex::build_lamps(const Carrier& carrier, const std::vector<const UnifiedCell*>& cells,
                                  const ScaleTree& tree) {
        const auto lit = [&](std::size_t c) {
            return has_source(*cells[c]) && !cells[c]->abilities.has(Ability::EMPTY) &&
                   largest(cells[c]->source.bounds.power) > 0;
        };
        // The box of the lamps in each node, however deep they lie.
        std::unordered_map<int, std::pair<Vec3, Vec3>> lamps_in;
        for (std::size_t c = 0; c < cells.size(); ++c) {
            if (!lit(c) || tree.is_node(static_cast<int>(c)) || tree.parent[c] < 0) {
                continue;
            }
            const Emitters e = emitters_of(*cells[c], static_cast<int>(c));
            for (int in = tree.parent[c]; in >= 0; in = tree.parent[static_cast<std::size_t>(in)]) {
                const auto [found, first] = lamps_in.try_emplace(in, e.lo, e.hi);
                if (!first) {
                    found->second = {lower(found->second.first, e.lo), upper(found->second.second, e.hi)};
                }
            }
        }
        // What has light, by the node it lies in, whether it stands or not; last, what lies in none.
        std::vector<std::vector<Emitters>> inside(cells.size() + 1);
        for (std::size_t c = 0; c < cells.size(); ++c) {
            if (!lit(c)) {
                continue;
            }
            Emitters e = emitters_of(*cells[c], static_cast<int>(c));
            if (const auto of = lamps_in.find(static_cast<int>(c)); of != lamps_in.end()) {
                std::tie(e.lamp_lo, e.lamp_hi) = of->second;
                // How much is sent on is known when the node is made, and that waits until it is asked: not more than
                // its lamps send.
                e.sent_on = e.power;
                places_[static_cast<int>(c)] = e;
            }
            const int in = tree.parent[c];
            inside[in >= 0 ? static_cast<std::size_t>(in) : cells.size()].push_back(e);
        }
        const auto put = [&](const Emitters& e, int left, int right) {
            lamps_.nodes.push_back(e);
            lamps_.nodes.back().left = left;
            lamps_.nodes.back().right = right;
            return static_cast<int>(lamps_.nodes.size()) - 1;
        };
        const Place place = [&](const Emitters& leaf) {
            const int c = leaf.source.cell;
            std::vector<Emitters>& held = inside[static_cast<std::size_t>(c)];
            if (!tree.is_node(c) || has_source(carrier.cell(c))) {
                node_of_[c] = put(leaf, -1, -1);
                return node_of_[c];
            }
            // An open node: the branch of what it holds, with the node's own bound.
            Emitters own = leaf;
            own.source = {};
            const int branch = build(held, 0, static_cast<int>(held.size()), place, &lamps_);
            if (held.size() == 1) {
                return put(own, branch, -1);
            }
            Emitters& top = lamps_.nodes[static_cast<std::size_t>(branch)];
            own.left = top.left;
            own.right = top.right;
            top = own;
            return branch;
        };
        std::vector<Emitters>& outermost = inside.back();
        if (outermost.empty()) {
            return;
        }
        lamps_.root = build(outermost, 0, static_cast<int>(outermost.size()), place, &lamps_);
        lamps_.parent.assign(lamps_.nodes.size(), -1);
        for (std::size_t k = 0; k < lamps_.nodes.size(); ++k) {
            for (const int under : {lamps_.nodes[k].left, lamps_.nodes[k].right}) {
                if (under >= 0) {
                    lamps_.parent[static_cast<std::size_t>(under)] = static_cast<int>(k);
                }
            }
        }
    }

    SourceIndex::Emitters SourceIndex::joined(const Emitters& a, const Emitters& b) {
        Emitters e;
        e.lo = lower(a.lo, b.lo);
        e.hi = upper(a.hi, b.hi);
        e.lamp_lo = lower(a.lamp_lo, b.lamp_lo);
        e.lamp_hi = upper(a.lamp_hi, b.lamp_hi);
        e.power = a.power + b.power;
        e.sent_on = a.sent_on + b.sent_on;
        // A radiance not stated bounds nothing.
        e.radiance = a.radiance > 0 && b.radiance > 0 ? std::max(a.radiance, b.radiance) : Real(0);
        // The cone about the mean axis that holds both.
        const Vec3 sum = a.axis + b.axis;
        if (a.cone_cosine > -1 && b.cone_cosine > -1 && length(sum) > 0) {
            e.axis = normalize(sum);
            const Real half = std::max(angle_of(dot(e.axis, a.axis)) + angle_of(a.cone_cosine),
                                       angle_of(dot(e.axis, b.axis)) + angle_of(b.cone_cosine));
            e.cone_cosine = half < PI ? std::cos(half) : Real(-1);
        }
        return e;
    }

    int SourceIndex::build(std::vector<Emitters>& leaves, int begin, int end, const Place& place, Tree* tree) {
        if (end - begin == 1) {
            return place(leaves[static_cast<std::size_t>(begin)]);
        }
        Vec3 lo = leaves[static_cast<std::size_t>(begin)].lo, hi = leaves[static_cast<std::size_t>(begin)].hi;
        for (int i = begin; i < end; ++i) {
            lo = lower(lo, leaves[static_cast<std::size_t>(i)].lo);
            hi = upper(hi, leaves[static_cast<std::size_t>(i)].hi);
        }
        const Vec3 size = hi - lo;
        const int axis = size.x >= size.y && size.x >= size.z ? 0 : size.y >= size.z ? 1 : 2;
        const int middle = (begin + end) / 2;
        std::nth_element(leaves.begin() + begin, leaves.begin() + middle, leaves.begin() + end,
                         [axis](const Emitters& a, const Emitters& b) {
                             const Real ca = a.lo[axis] + a.hi[axis], cb = b.lo[axis] + b.hi[axis];
                             return ca != cb ? ca < cb
                                             : std::pair(a.source.cell, a.source.pencil) <
                                                   std::pair(b.source.cell, b.source.pencil);
                         });
        const int left = build(leaves, begin, middle, place, tree);
        const int right = build(leaves, middle, end, place, tree);
        Emitters e = joined(tree->nodes[static_cast<std::size_t>(left)], tree->nodes[static_cast<std::size_t>(right)]);
        e.left = left;
        e.right = right;
        tree->nodes.push_back(e);
        return static_cast<int>(tree->nodes.size()) - 1;
    }

    // The largest cosine with which light from the box comes to a place with the normal n (0: from every side), and the
    // least distance from the sphere round the place. At most the farthest that a corner of the box lies in front of
    // the face's plane, over that distance: both are of the box, so a larger box has never a smaller cosine.
    Real SourceIndex::cosine_from(Vec3 lo, Vec3 hi, Vec3 x, Real reach, Vec3 n, Real* distance) {
        const bool every_side = n.x == 0 && n.y == 0 && n.z == 0;
        Real ahead = 0, d2 = 0;
        for (int a = 0; a < 3; ++a) {
            ahead += n[a] * ((n[a] > 0 ? hi[a] : lo[a]) - x[a]);
            const Real out = std::max({lo[a] - x[a], x[a] - hi[a], Real(0)});
            d2 += out * out;
        }
        const Real d = std::max(Real(0), std::sqrt(d2) - reach);
        *distance = d;
        return every_side || (ahead > 0 && ahead >= d) ? Real(1) : ahead > 0 ? ahead / d : Real(0);
    }

    // A flat source of flux F sends at most F / pi per steradian; on the face that is at most (F / pi) cos_x / d^2, d
    // the least distance to the box; and about pi L cos_x at the most where the radiance L is stated. Where the two
    // meet and no radiance is stated the sum of their radii stands for d. Of a node the sum of two: the light of its
    // lamps, and what else in it sends on, which is taken as far away as the lamps where it began, with the cosine of
    // the node's whole box (docs/gaze.md 13). So a branch of stated radiance never promises less than a part of it.
    Real SourceIndex::bound(const Emitters& e, Vec3 x, Real reach, Vec3 n) {
        Real d = 0, unused = 0;
        const Real straight = cosine_from(e.lamp_lo, e.lamp_hi, x, reach, n, &d);
        const Real sent_on = e.sent_on > 0 ? cosine_from(e.lo, e.hi, x, reach, n, &unused) : Real(0);
        if (!(straight + sent_on > 0)) {
            return 0;
        }
        const Real least = e.radiance > 0 ? d : std::max(d, Real(0.5) * length(e.lamp_hi - e.lamp_lo) + reach);
        const auto light = [&](Real power, Real cosine) {
            if (!(cosine > 0)) {
                return Real(0);
            }
            const Real by_power =
                least > 0 ? power / PI * cosine / (least * least) : std::numeric_limits<Real>::infinity();
            return e.radiance > 0 ? std::min(PI * e.radiance * cosine, by_power) : by_power;
        };
        return light(e.power, straight) + light(e.sent_on, sent_on);
    }

    bool SourceIndex::draw(Vec3 x, Real reach, Vec3 n, Real u, SourceDrawn* drawn, long* tested) const {
        const auto bound_of = [&](int id) {
            ++*tested;
            return bound(lamps_.nodes[static_cast<std::size_t>(id)], x, reach, n);
        };
        // First the sky or the lamps, then down the lamps' tree.
        const Real lamps = lamps_.root >= 0 ? bound_of(lamps_.root) : Real(0);
        Real all = lamps;
        for (const SourceDrawn& s : skies_) {
            all += s.bound;
        }
        if (!(all > 0)) {
            return false;
        }
        Real at = u * all;
        for (const SourceDrawn& s : skies_) {
            if (at < s.bound || !(lamps > 0)) {
                *drawn = {s.source, s.bound, s.bound / all, std::min(at / s.bound, Real(1))};
                return true;
            }
            at -= s.bound;
        }
        return descend(lamps_.root, x, reach, n, std::clamp(at / lamps, Real(0), Real(1)), lamps, lamps / all, drawn,
                       tested);
    }

    bool SourceIndex::draw_lamp(Vec3 x, Real reach, Vec3 n, Real u, SourceDrawn* drawn, long* tested) const {
        if (lamps_.root < 0) {
            return false;
        }
        ++*tested;
        const Real lamps = bound(lamps_.nodes[static_cast<std::size_t>(lamps_.root)], x, reach, n);
        return lamps > 0 && descend(lamps_.root, x, reach, n, u, lamps, 1, drawn, tested);
    }

    bool SourceIndex::draw_in(int id, Vec3 x, Real reach, Vec3 n, Real u, SourceDrawn* drawn, long* tested) const {
        ++*tested;
        const Real here = bound(lamps_.nodes[static_cast<std::size_t>(id)], x, reach, n);
        return here > 0 && descend(id, x, reach, n, u, here, 1, drawn, tested);
    }

    bool SourceIndex::descend(int id, Vec3 x, Real reach, Vec3 n, Real u, Real here, Real probability,
                              SourceDrawn* drawn, long* tested) const {
        const auto bound_of = [&](int id) {
            ++*tested;
            return bound(lamps_.nodes[static_cast<std::size_t>(id)], x, reach, n);
        };
        while (lamps_.nodes[static_cast<std::size_t>(id)].left >= 0) {
            const Emitters& e = lamps_.nodes[static_cast<std::size_t>(id)];
            const Real l = bound_of(e.left), r = e.right >= 0 ? bound_of(e.right) : Real(0);
            if (!(l + r > 0)) {
                return false;
            }
            const Real share = l / (l + r);
            const bool left = u < share || !(r > 0);
            u = std::clamp(left ? u / share : (u - share) / (1 - share), Real(0), Real(1));
            probability *= left ? share : 1 - share;
            id = left ? e.left : e.right;
            here = left ? l : r;
        }
        *drawn = {lamps_.nodes[static_cast<std::size_t>(id)].source, here, probability, u};
        return true;
    }

    SourceDrawn SourceIndex::chance(Vec3 x, Real reach, Vec3 n, int cell, long* tested) const {
        const auto bound_of = [&](int id) {
            ++*tested;
            return bound(lamps_.nodes[static_cast<std::size_t>(id)], x, reach, n);
        };
        const Real lamps = lamps_.root >= 0 ? bound_of(lamps_.root) : Real(0);
        Real all = lamps;
        for (const SourceDrawn& s : skies_) {
            all += s.bound;
        }
        for (const SourceDrawn& s : skies_) {
            if (s.source.cell == cell) {
                return {s.source, s.bound, all > 0 ? s.bound / all : Real(0)};
            }
        }
        if (!(lamps > 0)) {
            return {{cell, -1}, 0, 0};
        }
        return climb(x, reach, n, cell, lamps / all, tested);
    }

    Real SourceIndex::bound_of_place(Vec3 x, Real reach, Vec3 n, int node) const {
        const auto found = places_.find(node);
        return found == places_.end() ? Real(0) : bound(found->second, x, reach, n);
    }

    Real SourceIndex::bound_of_lamp(Vec3 x, Real reach, Vec3 n, int cell) const {
        const auto found = node_of_.find(cell);
        return found == node_of_.end() ? Real(0)
                                       : bound(lamps_.nodes[static_cast<std::size_t>(found->second)], x, reach, n);
    }

    SourceDrawn SourceIndex::chance_of_lamp(Vec3 x, Real reach, Vec3 n, int cell, long* tested) const {
        return climb(x, reach, n, cell, 1, tested);
    }

    SourceDrawn SourceIndex::climb(Vec3 x, Real reach, Vec3 n, int cell, Real probability, long* tested) const {
        const auto found = node_of_.find(cell);
        if (found == node_of_.end()) {
            return {{cell, -1}, 0, 0};
        }
        const auto bound_of = [&](int id) {
            ++*tested;
            return bound(lamps_.nodes[static_cast<std::size_t>(id)], x, reach, n);
        };
        // From the lamp up: the share of each branch beside its sibling.
        const Real own = bound_of(found->second);
        probability = own > 0 ? probability : Real(0);
        for (int id = found->second; probability > 0 && id != lamps_.root;) {
            const int up = lamps_.parent[static_cast<std::size_t>(id)];
            const Emitters& e = lamps_.nodes[static_cast<std::size_t>(up)];
            const int beside = e.left == id ? e.right : e.left;
            const Real mine = bound_of(id), other = beside >= 0 ? bound_of(beside) : Real(0);
            probability *= mine > 0 ? mine / (mine + other) : Real(0);
            id = up;
        }
        return {{cell, -1}, own, probability};
    }

    bool SourceIndex::within(const Emitters& e, Vec3 lo, Vec3 hi, Vec3 n, Real sine) {
        const Vec3 x = Real(0.5) * (lo + hi);
        const Real wide = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z});
        // The gap between the two boxes, the distance from the piece's middle, and how far the box lies ahead.
        const bool every_side = n.x == 0 && n.y == 0 && n.z == 0;
        Real gap2 = 0, d2 = 0, ahead = 0;
        for (int a = 0; a < 3; ++a) {
            const Real between = std::max({e.lo[a] - hi[a], lo[a] - e.hi[a], Real(0)});
            const Real out = std::max({e.lo[a] - x[a], x[a] - e.hi[a], Real(0)});
            gap2 += between * between;
            d2 += out * out;
            ahead += n[a] * ((n[a] > 0 ? e.hi[a] : e.lo[a]) - x[a]);
        }
        const Real radius = Real(0.5) * length(e.hi - e.lo);
        const Real touch = numerics().shared_plane_gap * std::max(wide, 2 * radius);
        if (!every_side && !(ahead > touch)) {
            return false;
        }
        // A region in the branch is no larger than its box and no nearer than the box's near side.
        const Real away = e.left < 0 ? length(Real(0.5) * (e.lo + e.hi) - x) : std::sqrt(d2);
        return !(std::sqrt(gap2) > std::max(wide, touch) && radius < sine * away);
    }

    // The sine of the half angle of a cone of the solid angle `span`.
    static Real sine_of(Real span) {
        const Real cosine = std::clamp(1 - span / (2 * PI), Real(0), Real(1));
        return std::sqrt(1 - cosine * cosine);
    }

    bool SourceIndex::is_near(int id, Vec3 x, Vec3 n, Real span) const {
        return within(lamps_.nodes[static_cast<std::size_t>(id)], x, x, n, sine_of(span));
    }

    long SourceIndex::near(Vec3 lo, Vec3 hi, Vec3 n, Real span, std::vector<SourceItem>* sources) const {
        const Real sine = sine_of(span);
        long tested = 0;
        std::vector<int> stack;
        if (lamps_.root >= 0) {
            stack.push_back(lamps_.root);
        }
        while (!stack.empty()) {
            const Emitters& e = lamps_.nodes[static_cast<std::size_t>(stack.back())];
            stack.pop_back();
            ++tested;
            if (!within(e, lo, hi, n, sine)) {
                continue;
            }
            if (e.left < 0) {
                sources->push_back(e.source);
            } else {
                if (e.right >= 0) {
                    stack.push_back(e.right);
                }
                stack.push_back(e.left);
            }
        }
        return tested;
    }

    long SourceIndex::narrow_toward(Vec3 lo, Vec3 hi, std::vector<SourceItem>* sources) const {
        sources->insert(sources->end(), everywhere_.begin(), everywhere_.end());
        long tested = static_cast<long>(everywhere_.size());
        const Vec3 centre = Real(0.5) * (lo + hi);
        const Real reach = Real(0.5) * length(hi - lo);
        std::vector<int> stack;
        if (narrow_.root >= 0) {
            stack.push_back(narrow_.root);
        }
        while (!stack.empty()) {
            const Emitters& e = narrow_.nodes[static_cast<std::size_t>(stack.back())];
            stack.pop_back();
            ++tested;
            // Whether a direction of the cone from a point of the source's box can meet the box's sphere.
            const Vec3 to = centre - Real(0.5) * (e.lo + e.hi);
            const Real radii = Real(0.5) * length(e.hi - e.lo) + reach, away = length(to);
            if (e.cone_cosine > -1 && away > radii &&
                angle_of(dot(e.axis, (1 / away) * to)) > angle_of(e.cone_cosine) + std::asin(radii / away)) {
                continue;
            }
            if (e.left < 0) {
                sources->push_back(e.source);
            } else {
                stack.push_back(e.right);
                stack.push_back(e.left);
            }
        }
        return tested;
    }

}  // namespace bolt
