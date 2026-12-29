// What closing a node with lamps costs those who see it (docs/gaze.md 13): nothing where they see it whole or not at all; the
// weight times f (1 - f) where a wall leaves the share f of it, against the closed form of that share; and a quarter
// from near. What a closed node saves the reads, against the pairs of a receiver and a lamp counted by hand. And that no draw of a lamp changes but those that go to a node, when that node opens.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "../../../apps/backend/gaze/truth_cases.hpp"
#include "../../../src/backend/gaze/demand/lamp_nodes.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/group/group_cell.hpp"
#include "bolt/frontend/group/world_tree.hpp"
#include "bolt/frontend/handmade/lambert_box.hpp"
#include "bolt/frontend/handmade/lamp.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;
    using truth::MINUS_Y;
    using truth::PLUS_Y;

    int failures = 0;
    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-78s %.6f  expected %.6f  allowed %.1e%s\n", what.c_str(), double(got), double(expected), double(allowed), good ? "" : "  FAILED");
    }

    UnifiedCell box(Vec3 lo, Vec3 hi) {
        LambertFaces f;
        f.lit.fill(true);
        HandmadeCell h = lambert_box(Real(0.5) * (hi - lo), 2, 2, f);
        h.cell.placement.origin = Real(0.5) * (lo + hi);
        return std::move(h.cell);
    }
    UnifiedCell lamp_down(Vec3 lo, Vec3 hi) {
        HandmadeCell h = lamp(Real(0.5) * (hi - lo), 2, 2, MINUS_Y, {0, 0}, {1, 1}, {3, 3, 3});
        h.cell.placement.origin = Real(0.5) * (lo + hi);
        return std::move(h.cell);
    }

    // A lamp and four black bodies in the box [0, 1] x [4, 5] x [0, 1], a receiver under its middle, and between them, at a height
    // of 2, a wall over x < edge. Returns the cost of the node.
    Real cost(Real edge, Real height) {
        std::vector<UnifiedCell> cells{box({-6, -0.5, -5}, {7, 0, 6})};
        if (edge > -5) {
            cells.push_back(box({-5, 2, -4}, {edge, 2.1, 5}));
        }
        const std::size_t first = cells.size();
        cells.push_back(lamp_down({0.4, 4.4, 0.4}, {0.6, 4.6, 0.6}));
        for (int k = 0; k < 4; ++k) {
            const Vec3 at{Real(0.8) * (k & 1), Real(4) + Real(0.8) * (k >> 1), Real(0.8) * (k == 1 || k == 2 ? 1 : 0)};
            cells.push_back(box(at, at + Vec3{0.2, 0.2, 0.2}));
        }
        const std::size_t last = cells.size();
        cells.push_back(EmptySpace({0, 0, 0}, 40).unified());
        // The node of the lamp and the bodies.
        cells.reserve(cells.size() + 1);
        const int node = static_cast<int>(cells.size());
        ScaleTree tree;
        tree.parent.assign(cells.size() + 1, -1);
        tree.node.assign(cells.size() + 1, 0);
        tree.node.back() = 1;
        std::vector<const UnifiedCell*> members;
        for (std::size_t c = first; c < last; ++c) {
            members.push_back(&cells[c]);
            tree.parent[c] = node;
        }
        cells.push_back(group_when_asked(std::move(members), {0, 4, 0}, {1, 5, 1}, {2, 4, 8, 8, 16, 1024, 9}, nullptr, nullptr));
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& c : cells) {
            pointers.push_back(&c);
        }
        AssetStore store;
        World world(pointers, tree, FieldBuildCounts{}, 1, store);
        Measurement m;
        m.receivers.push_back({0, {0.5, height, 0.5}, {0, 1, 0}, 2});
        m.landed_in = &world.carrier();
        m.lamps_there = &world.source_index();
        const LampNodes lamps(world, m);
        const std::vector<int> standing = lamps.standing();
        hold("  the node stands among those with lamps", std::count(standing.begin(), standing.end(), node), 1, 0);
        return lamps.closed(node).seen_in_part;
    }

    // A node with three lamps, one with a single lamp and two bodies, and a lamp in no node, all looking down at receivers on the
    // floor; of four receivers one looks up from above all lamps, and one looks up between the nodes' heights: only the first
    // node lies before it.
    void saves() {
        std::vector<UnifiedCell> cells{box({-6, -0.5, -5}, {12, 0, 6})};
        const auto put = [&](Vec3 at, bool lit) {
            cells.push_back(lit ? lamp_down(at, at + Vec3{0.2, 0.2, 0.2}) : box(at, at + Vec3{0.2, 0.2, 0.2}));
        };
        for (int k = 0; k < 3; ++k) {
            put({Real(0.4) * k, 6, 0}, true);
        }
        put({5, 4, 0}, true);
        put({5.4, 4, 0}, false);
        put({5.8, 4, 0}, false);
        put({9, 4, 0}, true);
        cells.push_back(EmptySpace({0, 0, 0}, 40).unified());
        const std::size_t leaves = cells.size();
        cells.reserve(leaves + 2);
        ScaleTree tree;
        tree.parent.assign(leaves + 2, -1);
        tree.node.assign(leaves + 2, 0);
        const auto node = [&](std::size_t first, Vec3 lo, Vec3 hi) {
            const std::size_t number = cells.size();
            tree.node[number] = 1;
            std::vector<const UnifiedCell*> members;
            for (std::size_t c = first; c < first + 3; ++c) {
                members.push_back(&cells[c]);
                tree.parent[c] = static_cast<int>(number);
            }
            cells.push_back(group_when_asked(std::move(members), lo, hi, {2, 4, 8, 8, 16, 1024, 9}, nullptr, nullptr));
            return static_cast<int>(number);
        };
        const int three = node(1, {0, 6, 0}, {1, 6.2, 0.2}), one = node(4, {5, 4, 0}, {6, 4.2, 0.2});
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& c : cells) {
            pointers.push_back(&c);
        }
        AssetStore store;
        World world(pointers, tree, FieldBuildCounts{}, 1, store);
        Measurement m;
        for (const Real height : {Real(0), Real(0), Real(5), Real(8)}) {
            m.receivers.push_back({0, {3, height, 3}, {0, 1, 0}, 1});
        }
        m.landed_in = &world.carrier();
        m.lamps_there = &world.source_index();
        const LampNodes lamps(world, m);
        const std::vector<int>& nothing = lamps.saving_nothing();
        std::printf("a node with three lamps, one with one, and a lamp in none:\n");
        hold("the node with one lamp saves nothing", std::count(nothing.begin(), nothing.end(), one), 1, 0);
        hold("and that with three is not named", std::count(nothing.begin(), nothing.end(), three), 0, 0);
        // Two receivers have five lamps before them, one has three, one none: 13 pairs; closed, the node takes two from each of three.
        hold("the share of the pairs that it saves", lamps.closed(three).saves, Real(6) / 13, numerics().check_two_level);
    }

    // A street of lamps, each among four bodies.
    std::vector<UnifiedCell> street(int lamps) {
        std::vector<UnifiedCell> cells{box({-6, -0.5, -5}, {130, 0, 6})};
        for (int l = 0; l < lamps; ++l) {
            const Vec3 at{Real(2) * static_cast<Real>(l), 4, l % 3 == 0 ? Real(0) : Real(2)};
            UnifiedCell lamp = lamp_down(at + Vec3{0.4, 0.4, 0.4}, at + Vec3{0.6, 0.6, 0.6});
            lamp.source.bounds.radiance = 3;
            cells.push_back(std::move(lamp));
            for (int k = 0; k < 4; ++k) {
                const Vec3 by = at + Vec3{Real(0.8) * (k & 1), Real(0.8) * (k >> 1), Real(0.8) * (k == 1 || k == 2 ? 1 : 0)};
                cells.push_back(box(by, by + Vec3{0.2, 0.2, 0.2}));
            }
        }
        cells.push_back(EmptySpace({0, 0, 0}, 400).unified());
        return cells;
    }
    std::vector<const UnifiedCell*> pointers_to(const std::vector<UnifiedCell>& cells) {
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& c : cells) {
            pointers.push_back(&c);
        }
        return pointers;
    }

    // That street with the world's own nodes, of which the share `opened` is open. No branch of the
    // lamps' index promises less than one of its two parts, wherever it is asked: else a list that opens the largest first passes
    // over a lamp that stands beside, and it is drawn with a chance far below what it gives.
    void branches(Real opened) {
        std::vector<UnifiedCell> cells = street(64);
        const ScaleTree tree = add_nodes({2, 4, 8, 8, 1, 1024, 9}, &cells);
        const std::vector<const UnifiedCell*> pointers = pointers_to(cells);
        std::vector<char> open;
        for (std::size_t c = 0; c < cells.size(); ++c) {
            const int in = tree.parent[c];
            const bool above = in < 0 || in < static_cast<int>(c);
            open.push_back(tree.is_node(static_cast<int>(c)) && keyed_uniform(31, 0, c, 1) < opened && (above || opened >= 1) ? 1 : 0);
        }
        AssetStore store;
        World world(pointers, tree, FieldBuildCounts{}, 1, store);
        world.open(open);
        const SourceIndex& index = world.source_index();
        long nodes = 0, asked = 0, under = 0;
        Real most = 0;
        for (std::size_t b = 0; b < index.branches(); ++b) {
            const SourceIndex::Branch here = index.branch(static_cast<int>(b));
            nodes += here.left < 0 && tree.is_node(here.cell) ? 1 : 0;
            for (int k = 0; here.left >= 0 && k < 256; ++k) {
                const auto u = [&](std::uint64_t what) { return keyed_uniform(37, b, static_cast<std::uint64_t>(k), what); };
                const Vec3 x{Real(130) * u(1), Real(6) * u(2), Real(8) * u(3) - Real(3)};
                const Vec3 n = k % 4 == 0 ? Vec3{} : normalize(Vec3{u(4) - Real(0.5), u(5) - Real(0.3), u(6) - Real(0.5)});
                const Real part = std::max(index.bound_of_branch(here.left, x, 0, n), here.right >= 0 ? index.bound_of_branch(here.right, x, 0, n) : Real(0)),
                           whole = index.bound_of_branch(static_cast<int>(b), x, 0, n);
                ++asked;
                if (part > whole * (1 + numerics().check_two_level)) {
                    ++under;
                    most = std::max(most, whole > 0 ? part / whole : std::numeric_limits<Real>::infinity());
                }
            }
        }
        std::printf("a street, the share %.2f of its nodes open: %zu lamps in the index, %ld of them closed nodes; a part over its branch by %.3g at most\n",
                    double(opened), index.lamps(), nodes, double(most));
        hold("  the questions where a branch promised less than a part of it, of " + std::to_string(asked), static_cast<Real>(under), 0, 0);
    }

    // Ten lamps of the street, and each node in turn closed and then open, with all that it lies in open and all others closed:
    // the draws that did not go to the node go to the same lamps with the same probability and the same rest of the number, those
    // that did go to what it holds, and the lamps keep their order, what the node holds in its place.
    void opened_in_place() {
        std::vector<UnifiedCell> cells = street(10);
        const ScaleTree tree = add_nodes({2, 4, 8, 8, 1, 1024, 9}, &cells);
        const auto in_node = [&](int c, int node) {
            while (c >= 0 && c != node) {
                c = tree.parent[static_cast<std::size_t>(c)];
            }
            return c == node;
        };
        AssetStore store;
        World shut(pointers_to(cells), tree, FieldBuildCounts{}, 1, store), wide(pointers_to(cells), tree, FieldBuildCounts{}, 1, store);
        long nodes = 0, single = 0, elsewhere = 0, inside = 0, moved = 0, strayed = 0, disordered = 0;
        for (int node = 0; node < static_cast<int>(cells.size()); ++node) {
            if (!tree.is_node(node) || !cells[static_cast<std::size_t>(node)].source.present()) {
                continue;
            }
            std::vector<char> open(cells.size());
            for (int up = tree.parent[static_cast<std::size_t>(node)]; up >= 0; up = tree.parent[static_cast<std::size_t>(up)]) {
                open[static_cast<std::size_t>(up)] = 1;
            }
            shut.open(open);
            open[static_cast<std::size_t>(node)] = 1;
            wide.open(open);
            const SourceIndex &before = shut.source_index(), &after = wide.source_index();
            ++nodes;
            single += after.lamps() == before.lamps() ? 1 : 0;
            for (int k = 0; k < 4096; ++k) {
                const auto u = [&](std::uint64_t what) { return keyed_uniform(41, static_cast<std::uint64_t>(node), static_cast<std::uint64_t>(k), what); };
                const Vec3 x{Real(24) * u(1) - Real(2), Real(6) * u(2), Real(8) * u(3) - Real(3)};
                const Vec3 n = normalize(Vec3{u(4) - Real(0.5), u(5) - Real(0.3), u(6) - Real(0.5)});
                SourceDrawn a, b;
                long tested = 0;
                const bool found = before.draw(x, Real(0.1), n, u(7), &a, &tested), still = after.draw(x, Real(0.1), n, u(7), &b, &tested);
                if (found && a.source.cell == node) {
                    ++inside;
                    strayed += still && !in_node(b.source.cell, node) ? 1 : 0;
                } else {
                    ++elsewhere;
                    moved += found != still || (found && (a.source.cell != b.source.cell || a.probability != b.probability || a.within != b.within)) ? 1 : 0;
                }
            }
            for (int c = 0; c < static_cast<int>(cells.size()); ++c) {
                for (int d = 0; after.holds(c) && d < static_cast<int>(cells.size()); ++d) {
                    const int of_c = in_node(c, node) ? node : c, of_d = in_node(d, node) ? node : d;
                    if (after.holds(d) && of_c != of_d) {
                        disordered += (after.place(c) < after.place(d)) != (before.place(of_c) < before.place(of_d)) ? 1 : 0;
                    }
                }
            }
        }
        std::printf("ten lamps, %ld nodes opened in turn, %ld of them with one thing with light in it: %ld draws went elsewhere, %ld into the node\n", nodes, single, elsewhere, inside);
        hold("  a node was opened, and draws went there and elsewhere", nodes > 0 && elsewhere > 0 && inside > 0 ? 1 : 0, 1, 0);
        hold("  the draws elsewhere that changed", static_cast<Real>(moved), 0, 0);
        hold("  the draws of the node that left it", static_cast<Real>(strayed), 0, 0);
        hold("  the pairs of lamps that changed their order", static_cast<Real>(disordered), 0, 0);
    }

}  // namespace

int main() {
    saves();
    opened_in_place();
    for (const Real opened : {Real(0), Real(0.5), Real(0.8), Real(1)}) {
        branches(opened);
    }
    std::printf("the receiver has the weight 2, and no other lamp:\n");
    hold("seen whole", cost(-6, 0), 0, 0);
    hold("hidden", cost(3, 0), 0, 0);
    // Only the face below is seen from under its middle, as far as the side faces are: a wall at the height 2 whose edge is at x
    // cuts the plane of the face, at the height 4, at 0.5 + 2 (x - 0.5).
    for (const Real f : {Real(0.5), Real(0.25), Real(0.8)}) {
        const Real edge = Real(0.5) + Real(0.5) * (Real(1) - f - Real(0.5));
        hold("the share " + std::to_string(double(f)) + " of it seen", cost(edge, 0), 2 * f * (1 - f), Real(0.08));
    }
    hold("from nearer than it is wide", cost(-6, 3.2), Real(0.5), numerics().check_two_level);
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
