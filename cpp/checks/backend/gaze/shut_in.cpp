// Light that goes round inside a cell (docs/gaze.md 2): a cell with a table of its own, all of whose light can be worked
// out by hand. One unknown takes what arrives and gives half of it out again. From it light falls into a pair that hands
// it round and loses a thousandth of it a round, back to the first; into a pair that light never leaves, which is left
// out; into a pair without a way out that absorbs, which keeps its light, for a line may end there; and into one that is
// such a trap for red alone. The same in the waves of a frame, for light that arrives and for light laid in a ring; and
// for a lamp in the cell, whose light is parted: what leaves as it was emitted, and what went round or was scattered
// first (docs/gaze.md 11).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/drive.hpp"
#include "bolt/backend/gaze/world.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/handmade/box.hpp"
#include "bolt/unified/field_part.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    enum Unknown { BROAD, SLOW, SLOW_BACK, TRAP, TRAP_BACK, ROOM, ROOM_BACK, RED_TRAP, UNKNOWNS };
    constexpr int WAVES = 64;
    // What the broad unknown gives: out, to the slow pair, the trap, the room and the red trap.
    constexpr Real OUT = 0.5, TO_SLOW = 0.25, TO_TRAP = 0.125, TO_ROOM = 0.0625, TO_RED = 0.0625;
    constexpr Real LEAK = Real(1) / 1024, ABSORBED = 0.125, GREEN = 0.5;
    int failures = 0;

    Block block(SetKind from, SetKind to, const SparseBlock& t) {
        Block b;
        b.from = {from, 0};
        b.to = {to, 0};
        b.payload = t;
        return b;
    }

    FieldPart table(const CellEntries& e) {
        FieldPart part;
        part.sets.push_back({"by hand", UNKNOWNS, 1});
        const Colour white{1, 1, 1};
        SparseBlock in, among, out;
        for (int i = 0; i < e.in_count(); ++i) {
            in.rows.push_back(BROAD);
            in.cols.push_back(i);
            in.vals.push_back(white);
        }
        const auto gives = [&](int from, int to, Colour share) {
            among.rows.push_back(to);
            among.cols.push_back(from);
            among.vals.push_back(share);
        };
        gives(BROAD, SLOW, TO_SLOW * white);
        gives(BROAD, TRAP, TO_TRAP * white);
        gives(BROAD, ROOM, TO_ROOM * white);
        gives(BROAD, RED_TRAP, TO_RED * white);
        gives(SLOW, SLOW_BACK, (1 - LEAK) * white);
        gives(SLOW, BROAD, LEAK * white);
        gives(SLOW_BACK, SLOW, white);
        gives(TRAP, TRAP_BACK, white);
        gives(TRAP_BACK, TRAP, white);
        gives(ROOM, ROOM_BACK, (1 - ABSORBED) * white);
        gives(ROOM_BACK, ROOM, white);
        gives(RED_TRAP, RED_TRAP, {1, GREEN, GREEN});
        gives(RED_TRAP, BROAD, {0, 1 - GREEN, 1 - GREEN});
        Real all = 0;
        for (const Real nu : e.out_measure) {
            all += nu;
        }
        for (int j = 0; j < e.out_count(); ++j) {
            out.rows.push_back(j);
            out.cols.push_back(BROAD);
            out.vals.push_back((OUT * e.out_measure[static_cast<std::size_t>(j)] / all) * white);
        }
        part.blocks = {block(SetKind::IN, SetKind::PRIVATE, in), block(SetKind::PRIVATE, SetKind::PRIVATE, among),
                       block(SetKind::PRIVATE, SetKind::OUT, out)};
        return part;
    }

    void hold(const char* what, Real got, Real expected) {
        const Real by = std::fabs(got - expected) / expected, allowed = 2 * numerics().solve_stop;
        const bool good = by <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-62s %.7f expected %.7f%s\n", what, static_cast<double>(got), static_cast<double>(expected),
                    good ? "" : "  FAILED");
    }

    // What the unknowns hold where `on_broad` light comes to the first and `in_ring` to the second of the slow pair.
    void all_of(const char* what, const std::vector<Colour>& held, Real on_broad, Real in_ring) {
        std::printf("%s\n", what);
        // (What falls into the ring comes back in the end, and so does what falls into the red trap in green.)
        const Real red = (on_broad + in_ring) / (1 - TO_SLOW), green = (on_broad + in_ring) / (1 - TO_SLOW - TO_RED);
        hold("  the broad unknown, red", held[BROAD].x, red);
        hold("  the broad unknown, green", held[BROAD].y, green);
        hold("  the slow ring", held[SLOW].x, (TO_SLOW * red + in_ring) / LEAK);
        hold("  the way back in it", held[SLOW_BACK].x, (TO_SLOW * red + in_ring) / LEAK - TO_SLOW * red);
        hold("  the pair that only absorbs", held[ROOM].x, TO_ROOM * red / ABSORBED);
        hold("  the red trap, green", held[RED_TRAP].y, TO_RED * green / (1 - GREEN));
        const Real left = held[TRAP].x + held[TRAP_BACK].x + held[RED_TRAP].x;
        failures += left == 0 ? 0 : 1;
        std::printf("  in the traps: %.3e%s\n", static_cast<double>(left), left == 0 ? "" : "  FAILED");
    }

    // A lamp that puts light 1 on the broad unknown, in the slow ring and in the trap.
    void a_lamp(UnifiedCell cell) {
        cell.callbacks.express_source = [](const CellEntries&) {
            SourceVector light;
            light.set = {SetKind::PRIVATE, 0};
            light.values.resize(UNKNOWNS);
            light.values[BROAD] = light.values[SLOW] = light.values[TRAP] = {1, 1, 1};
            return std::vector<SourceVector>{light};
        };
        const Carrier carrier({&cell});
        AssetStore store;
        FieldBuildCounts lines;
        lines.max_events = WAVES;
        World world(carrier, lines, 1, store);
        const Asset& asset = world.asset(0);
        const auto all = [](const std::vector<Colour>& of) {
            Real sum = 0;
            for (const Colour& c : of) {
                sum += c.x;
            }
            return sum;
        };
        std::printf("a lamp in the cell\n");
        const Real broad = 2 / (1 - TO_SLOW), ring = (TO_SLOW * broad + 1) / LEAK;
        const std::vector<Colour>&held = asset.emitted_private[0], &again = asset.emitted_again[0];
        hold("  the broad unknown", held[BROAD].x, broad);
        hold("  of it scattered", again[BROAD].x, broad - 1);
        hold("  the slow ring", held[SLOW].x, ring);
        hold("  of it gone round", again[SLOW].x, ring - 1);
        hold("  the trap keeps what was emitted there", held[TRAP].x, 1);
        hold("  leaves as it was emitted", all(asset.emitted_apart[DIRECT]), OUT);
        hold("  leaves scattered", all(asset.emitted_apart[SCATTERED]), OUT * (broad - 1));
        hold("  leaves in all", all(asset.emitted_out), OUT * broad);
    }
}  // namespace

int main() {
    UnifiedCell cell;
    cell.geometry = box_geometry({1, 1, 1}, 2, 2);
    // (No line is drawn here: the cell ends every one.)
    cell.rays.answer = [](const Line&, Receiver&) { return Answer{}; };
    cell.callbacks.express = table;
    const Carrier carrier({&cell});
    AssetStore store;
    FieldBuildCounts lines;
    lines.max_events = WAVES;
    World world(carrier, lines, 1, store);
    const Asset& asset = world.asset(0);
    Real all = 0;
    for (const Real nu : asset.entries.in_measure) {
        all += nu;
    }
    std::vector<Colour> held;
    for (const Colour& c : asset.private_measure[0]) {
        held.push_back((1 / all) * c);
    }
    all_of("light from everywhere", held, 1, 0);
    hold("what is left out of it", asset.shut_in, (TO_TRAP + TO_RED) / (1 - TO_SLOW));

    gaze::Region region;
    region.cells = {0};
    region.joined[0] = 0;
    Sources sources;
    CellSource& source = sources.laid[0];
    source.in.resize(static_cast<std::size_t>(asset.entries.in_count()));
    source.in[0] = {2, 2, 2};
    source.sets.assign(1, std::vector<Colour>(UNKNOWNS));
    source.sets[0][SLOW_BACK] = {1, 1, 1};
    const Light light = drive([&](int) -> const Asset& { return asset; }, region, sources, WAVES);
    std::printf("%d waves\n", light.waves);
    all_of("the light of a frame", light.cells.at(0).sets[0], 2, 1);
    a_lamp(cell);
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
