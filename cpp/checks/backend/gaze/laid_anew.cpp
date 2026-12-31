// The light of sources laid before the region had its end, and laid anew where the region changed since (docs/gaze.md 7):
// each way a region can change, against the closed form of the whole light.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/lit_region.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/empty/empty_space.hpp"
#include "bolt/frontend/handmade/arrangements.hpp"
#include "bolt/frontend/handmade/diffuse_slab.hpp"
#include "bolt/frontend/handmade/lamp.hpp"
#include "bolt/frontend/handmade/scattering_box.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int N = 4, K = 2, RUNS = 64, SLAB = 0, PLUS_Y = 3;
    // A mean of drawn numbers is held to this many of its standard errors.
    constexpr Real STANDARD_ERRORS = 4;
    constexpr Real RADIANCE = 0.8, TOP = 36;  // of the sky, and the area of the slab's upper face

    int failures = 0;

    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-86s %11.6f  expected %11.6f  allowed %.1e%s\n", what.c_str(), double(got), double(expected),
                    double(allowed), good ? "" : "  FAILED");
    }

    GazeCounts gaze_counts(std::uint64_t stream) {
        GazeCounts g;
        g.line_price = 0.1;
        g.source_price = 0.01;
        g.look_side = 8;
        g.look_points = 2;
        g.lamp_share = 2;  // more than a hemisphere: no lamp is near for what it spans
        g.line_steps = 256;
        g.max_tries = 1;
        g.branch_target = 1e-3;
        g.stream = stream;
        g.history = true;
        return g;
    }

    // The slab under an even sky: its upper face receives pi L A.
    struct Open {
        std::vector<UnifiedCell> cells;
        std::unique_ptr<Carrier> carrier;
        AssetStore store;
        std::unique_ptr<World> world;

        Open() {
            ArrangementCounts counts;
            counts.n = N;
            counts.K = K;
            counts.passage = {2, 2, 4, 1};
            for (HandmadeCell& h : make_arrangement("slab_env", 16, 9, counts).cells) {
                if (h.cell.geometry.has_region()) {
                    cells.push_back(std::move(h.cell));
                }
            }
            cells.push_back(EmptySpace({0, 0, 0}, 20).add(ConstantEnvironment{{RADIANCE, RADIANCE, RADIANCE}}).unified());
            std::vector<const UnifiedCell*> pointers;
            for (const UnifiedCell& c : cells) {
                pointers.push_back(&c);
            }
            carrier = std::make_unique<Carrier>(pointers);
            world = std::make_unique<World>(*carrier, counts.passage, 1, store);
        }
        const Asset& slab() { return world->asset(SLAB); }

        // The slab in the solve with the demand 1 on the in-entries that `has` names; its upper face asked or not.
        gaze::Region region(const std::function<bool(int entry)>& has, bool asked) {
            gaze::Region r;
            const Asset& a = slab();
            r.cells.push_back(SLAB);
            r.joined[SLAB] = 0;
            CellDemand& w = r.demand[SLAB] = no_demand(a);
            for (std::size_t i = 0; i < w.in.size(); ++i) {
                w.in[i] = has(static_cast<int>(i)) ? Colour{1, 1, 1} : Colour{};
            }
            for (const int i : a.face_in[PLUS_Y]) {
                if (asked && has(i)) {
                    r.asked.insert({SLAB, PLUS_Y});
                    Relation& seen = r.relations[{SLAB, i}];
                    seen.in = {SLAB, i};
                    seen.sky.push_back({{0, 1, 0}, a.entries.in_measure[static_cast<std::size_t>(i)]});
                }
            }
            return r;
        }
        Real top(const Sources& s) {
            Real sum = 0;
            for (const int i : slab().face_in[PLUS_Y]) {
                sum += s.laid.at(SLAB).in.at(static_cast<std::size_t>(i)).x;
            }
            return sum;
        }
    };

    // The largest gap between the light by its history (docs/gaze.md 11) and all of it, over an entry of the slab.
    Real gap_of(const Sources& s) {
        const std::vector<Colour>& whole = s.laid.at(SLAB).in;
        std::vector<Real> sum(whole.size());
        for (const auto& part : s.apart) {
            const auto found = part.find(SLAB);
            for (std::size_t i = 0; found != part.end() && i < found->second.in.size(); ++i) {
                sum[i] += found->second.in[i].x;
            }
        }
        Real gap = 0;
        for (std::size_t i = 0; i < whole.size(); ++i) {
            gap = std::max(gap, std::abs(sum[i] - whole[i].x));
        }
        return gap;
    }

    bool same(const Sources& a, const Sources& b) {
        const std::vector<Colour>&x = a.laid.at(SLAB).in, &y = b.laid.at(SLAB).in;
        return std::equal(x.begin(), x.end(), y.begin(), y.end(),
                          [](Colour p, Colour q) { return p.x == q.x && p.y == q.y && p.z == q.z; });
    }

    // The light after a region `before` has become `after`, in the mean over keyed runs; `pieces`: how many are laid anew.
    void changes(Open& open, const std::string& what, const gaze::Region& before, const gaze::Region& after,
                 long pieces) {
        Real sum = 0, squares = 0, gap = 0;
        long anew = 0;
        std::size_t relations = 0;
        for (int k = 0; k < RUNS; ++k) {
            const GazeCounts g = gaze_counts(static_cast<std::uint64_t>(k) + 1);
            gaze::Region region = after;
            Sources s = entry_sources(*open.world, before, g, nullptr);
            anew = lay_changed(*open.world, before, &region, g, &s);
            relations = region.relations.size();
            gap = std::max(gap, gap_of(s));
            const Real v = open.top(s);
            sum += v;
            squares += v * v;
        }
        const Real m = sum / RUNS, e = std::sqrt(std::max<Real>(0, squares / RUNS - m * m) / (RUNS - 1));
        const Real exact = PI * RADIANCE * TOP;
        hold(what, m, exact, STANDARD_ERRORS * e + numerics().check_two_level * exact);
        hold("  the light by its history against all of it, the largest gap", gap, 0, numerics().check_two_level);
        hold("  pieces laid anew", static_cast<Real>(anew), static_cast<Real>(pieces), 0);
        hold("  relations of the region, all given back", static_cast<Real>(relations),
             static_cast<Real>(after.relations.size()), 0);
    }

    // The floor [0, 4]^2, a region over it that lets all light pass, and a lamp over both that is not near. An entry of
    // the floor asked in the field takes the lamp's light from connections past that region, in the solve or not
    // (docs/gaze.md 7), and never from what leaves the region as well: of the lamp's light on its own faces the region
    // passes nothing on (CellSource::onward).
    struct Screened {
        enum Cell { FLOOR, CLEAR, LAMP };
        static constexpr Real SIDE = 4, CLEAR_TOP = 0.5, LAMP_LO = 1.5, LAMP_HI = 2.5, LAMP_AT = 3;
        std::vector<UnifiedCell> cells;
        std::unique_ptr<Carrier> carrier;
        AssetStore store;
        std::unique_ptr<World> world;

        Screened() {
            const FieldBuildCounts passage{4, 4, 16, 1};
            const auto add = [&](HandmadeCell h, Vec3 lo, Vec3 hi) {
                h.cell.placement.origin = Real(0.5) * (lo + hi);
                cells.push_back(std::move(h.cell));
            };
            const auto half = [](Vec3 lo, Vec3 hi) { return Real(0.5) * (hi - lo); };
            const Vec3 floor_lo{0, -0.2, 0}, floor_hi{SIDE, 0, SIDE}, clear_lo{0, 0, 0}, clear_hi{SIDE, CLEAR_TOP, SIDE},
                lamp_lo{LAMP_LO, LAMP_AT, LAMP_LO}, lamp_hi{LAMP_HI, LAMP_AT + Real(0.1), LAMP_HI};
            add(diffuse_slab(half(floor_lo, floor_hi), N, K, PLUS_Y, {0.5, 0.5, 0.5}, SlabParts::BOTH, passage), floor_lo,
                floor_hi);
            add(scattering_box(half(clear_lo, clear_hi), N, K, 0, {0, 0, 0}), clear_lo, clear_hi);
            constexpr int MINUS_Y = 2;
            add(lamp(half(lamp_lo, lamp_hi), N, K, MINUS_Y, {0, 0}, {1, 1}, {1, 1, 1}), lamp_lo, lamp_hi);
            cells.push_back(EmptySpace({2, 1, 2}, 20).unified());
            std::vector<const UnifiedCell*> pointers;
            for (const UnifiedCell& c : cells) {
                pointers.push_back(&c);
            }
            carrier = std::make_unique<Carrier>(pointers);
            world = std::make_unique<World>(*carrier, passage, 1, store);
        }

        // The floor asked in the field, with demand on the entries of the pieces that `has` names; the clear region in
        // the solve or not.
        gaze::Region region(const std::function<bool(int piece)>& has, bool clear, const GazeCounts& g) {
            gaze::Region r;
            const Asset& a = world->asset(FLOOR);
            r.cells.push_back(FLOOR);
            r.joined[FLOOR] = 0;
            CellDemand& w = r.demand[FLOOR] = no_demand(a);
            std::vector<Port> in;
            std::vector<Real> demand;
            for (const int i : a.face_in[PLUS_Y]) {
                if (has(a.entries.in_ref[static_cast<std::size_t>(i)].piece)) {
                    w.in[static_cast<std::size_t>(i)] = {1, 1, 1};
                    in.push_back({FLOOR, i});
                    demand.push_back(g.line_price / 2);
                }
            }
            r.asked.insert({FLOOR, PLUS_Y});
            for (Relation& found : look_out(*world, {FLOOR, PLUS_Y}, in, demand, g, nullptr)) {
                by_field += found.by == Through::FIELD ? 1 : 0;
                r.relations[found.in] = std::move(found);
            }
            if (clear) {
                r.cells.push_back(CLEAR);
                r.joined[CLEAR] = 1;
                CellDemand& c = r.demand[CLEAR] = no_demand(world->asset(CLEAR));
                std::fill(c.in.begin(), c.in.end(), Colour{1, 1, 1});
            }
            return r;
        }
        long by_field = 0;

        Real on(int cell, const Sources& s) {
            Real sum = 0;
            const auto found = s.laid.find(cell);
            for (std::size_t i = 0; found != s.laid.end() && i < found->second.in.size(); ++i) {
                sum += found->second.in[i].x;
            }
            return sum;
        }

        // The flux of the lamp on the floor: the integral of h^2 / r^4 over both, by the midpoints of M^4 parts.
        static Real by_midpoints(int M) {
            Real sum = 0;
            for (int i = 0; i < M * M; ++i) {
                const Real x = SIDE * (i % M + Real(0.5)) / M, z = SIDE * (i / M + Real(0.5)) / M;
                for (int k = 0; k < M * M; ++k) {
                    const Real dx = x - LAMP_LO - (k % M + Real(0.5)) / M, dz = z - LAMP_LO - (k / M + Real(0.5)) / M;
                    const Real r2 = dx * dx + dz * dz + LAMP_AT * LAMP_AT;
                    sum += LAMP_AT * LAMP_AT / (r2 * r2);
                }
            }
            return SIDE * SIDE * sum / (static_cast<Real>(M * M) * static_cast<Real>(M * M));
        }
        // Two of these without the error that goes as 1 / M^2.
        static Real exact() {
            static const Real flux = (4 * by_midpoints(48) - by_midpoints(24)) / 3;
            return flux;
        }

        // Puts into the region an entry of the clear region that sees the lamp.
        void met_late(gaze::Region* region) {
            Relation& r = region->relations[{CLEAR, 0}];
            r.in = {CLEAR, 0};
            r.seen.push_back({{LAMP, 0}, 1});
        }

        // `late`: the lamp is met after the sources have begun.
        void changes(const std::string& what, bool all_before, bool clear_before, bool clear_after, bool late = false) {
            bool hold_met = true;
            const auto half = [](int piece) { return piece % 2 == 0; };
            const auto all = [](int) { return true; };
            Real sum = 0, squares = 0, passed = 0, on_clear = 0;
            const auto add = [&](Real v) {
                sum += v;
                squares += v * v;
            };
            for (int k = 0; k < RUNS; ++k) {
                const GazeCounts g = gaze_counts(static_cast<std::uint64_t>(k) + 1);
                gaze::Region before = all_before ? region(all, clear_before, g) : region(half, clear_before, g);
                gaze::Region after = region(all, clear_after, g);
                // (No look comes to the lamp past the clear region while that is not in the solve.)
                Sources known;
                known.met = late ? std::set<int>{} : std::set<int>{LAMP};
                for (auto& [in, relation] : before.relations) {
                    std::erase_if(relation.emitted, [&](const EmissionMet& met) { return late && met.cell == LAMP; });
                }
                Sources s = entry_sources(*world, before, g, &known);
                if (late) {
                    met_late(&after);
                }
                lay_changed(*world, before, &after, g, &s);
                hold_met = hold_met && s.met.count(LAMP) == 1 && s.met_late == (late ? 1 : 0);
                if (clear_after) {
                    on_clear += on(CLEAR, s);
                    for (const Colour& c : s.laid.at(CLEAR).onward) {
                        passed += std::abs(c.x);
                    }
                }
                add(on(FLOOR, s) - exact());
            }
            const Real m = sum / RUNS, e = std::sqrt(std::max<Real>(0, squares / RUNS - m * m) / (RUNS - 1));
            hold(what, m, 0, STANDARD_ERRORS * e + numerics().check_two_level * exact());
            hold("  the lamp is met, and late where it is", hold_met ? 1 : 0, 1, 0);
            if (clear_after) {
                hold("  the lamp's light lies on the region's faces", on_clear > 0 ? 1 : 0, 1, 0);
                hold("  and of it the region passes on", passed / RUNS, 0, 0);
            }
        }
    };

}  // namespace

int main() {
    Open open;
    const Asset& slab = open.slab();
    std::vector<char> on_top(static_cast<std::size_t>(slab.entries.in_count()));
    for (const int i : slab.face_in[PLUS_Y]) {
        on_top[static_cast<std::size_t>(i)] = 1;
    }
    const auto top = [&](int i) { return on_top[static_cast<std::size_t>(i)] != 0; };
    const auto piece = [&](int i) { return slab.entries.in_ref[static_cast<std::size_t>(i)].piece; };
    const auto square = [&](int i) { return slab.entries.in_ref[static_cast<std::size_t>(i)].square; };
    const long pieces = static_cast<long>(slab.face_in[PLUS_Y].size()) / (K * K);
    long even = 0;
    for (const int i : slab.face_in[PLUS_Y]) {
        even += square(i) == 0 && piece(i) % 2 == 0 ? 1 : 0;
    }
    const auto half = [&](int i) { return top(i) && piece(i) % 2 == 0; };
    const auto first = [&](int i) { return top(i) && square(i) == 0; };

    const gaze::Region unasked = open.region(top, false), asked = open.region(top, true);
    changes(open, "nothing changed, not asked", unasked, unasked, 0);
    changes(open, "nothing changed, asked", asked, asked, 0);
    changes(open, "pieces that had no demand", open.region(half, false), unasked, pieces - even);
    changes(open, "pieces that had no demand, on a face asked", open.region(half, true), asked, pieces - even);
    changes(open, "entries that had no demand, in pieces that had", open.region(first, false), unasked, pieces);
    changes(open, "entries that had no demand, in pieces of a face asked", open.region(first, true), asked, pieces);
    changes(open, "a face asked since: its light by connections goes, the sky it sees comes", unasked, asked, pieces);
    changes(open, "a face asked since, half of which had demand", open.region(half, false), asked, pieces);

    // A cell that joined since: laid as if it had always been in, to the bit.
    const GazeCounts g = gaze_counts(1);
    for (const bool with : {false, true}) {
        gaze::Region region = with ? asked : unasked;
        Sources late = entry_sources(*open.world, {}, g, nullptr);
        lay_changed(*open.world, {}, &region, g, &late);
        hold(with ? "a cell that joined since, asked: the same bits as from the start"
                  : "a cell that joined since, not asked: the same bits as from the start",
             same(late, entry_sources(*open.world, region, g, nullptr)) ? 1 : 0, 1, 0);
    }
    Screened screened;
    screened.changes("a lamp past a region not in the solve: connections, less the closed form", true, false, false);
    screened.changes("  and on pieces laid anew", false, false, false);
    screened.changes("past a region in the solve: connections, less the closed form", true, true, true);
    screened.changes("  and on pieces laid anew", false, true, true);
    screened.changes("past a region that joined since: what connections had brought stays", true, false, true);
    screened.changes("the lamp met after the sources began, less the closed form", true, false, false, true);
    screened.changes("  and with pieces laid anew", false, false, false, true);
    screened.changes("  and on pieces laid anew besides", false, false, true);
    hold("entries of the floor that took what comes through in the field", screened.by_field > 0 ? 1 : 0, 1, 0);
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
