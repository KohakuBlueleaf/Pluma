// Groups that are one another moved take one's lines for all (docs/cells.md, "The group"): what a shift rounds does not part them,
// and any other difference does. What a moved group takes over is what its own lines find.
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include "../../../apps/backend/gaze/truth_cases.hpp"
#include "bolt/frontend/group/group_cell.hpp"
#include "bolt/frontend/handmade/lambert_box.hpp"
#include "bolt/frontend/handmade/lamp.hpp"

namespace {
    using namespace bolt;

    int failures = 0;
    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-78s %.6f  expected %.6f  allowed %.1e%s\n", what.c_str(), double(got), double(expected), double(allowed), good ? "" : "  FAILED");
    }

    // A lamp and four bodies in a box of side 1 about `at`; `aside`: how far the last body stands from its place.
    std::vector<UnifiedCell> things(Vec3 at, Real aside, Real radiance) {
        std::vector<UnifiedCell> out;
        HandmadeCell l = lamp({0.125, 0.125, 0.125}, 2, 2, truth::MINUS_Y, {0, 0}, {1, 1}, {radiance, radiance, radiance});
        l.cell.placement.origin = at;
        out.push_back(std::move(l.cell));
        for (int k = 0; k < 4; ++k) {
            LambertFaces f;
            f.lit.fill(true);
            f.reflect = {0.5, 0.5, 0.5};
            HandmadeCell h = lambert_box({0.125, 0.125, 0.125}, 2, 2, f);
            h.cell.placement.origin = at + Vec3{(k & 1) != 0 ? Real(0.375) : Real(-0.375) + (k == 0 ? aside : 0), (k & 2) != 0 ? Real(0.375) : Real(-0.375), Real(0.25)};
            out.push_back(std::move(h.cell));
        }
        return out;
    }
}  // namespace

int main() {
    using namespace bolt;
    GroupCounts counts{2, 4, 8, 8, 16, 1024, 9};
    const Vec3 half{0.5, 0.5, 0.5};
    struct Made {
        std::vector<UnifiedCell> members;
        UnifiedCell cell;
        std::function<GroupMade()> made;
    };
    const auto put = [&](Vec3 at, Real aside, Real radiance, const GroupCounts& c, AlikeGroups* alike) {
        Made m;
        m.members = things(at, aside, radiance);
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& u : m.members) {
            pointers.push_back(&u);
        }
        m.cell = group_when_asked(pointers, at - half, at + half, c, &m.made, alike);
        return m;
    };
    const Vec3 here{0, 0, 0}, there{100.3, -7.7, 31.1};
    AlikeGroups alike;
    const Made first = put(here, 0, 3, counts, &alike), moved = put(there, 0, 3, counts, &alike), alone = put(there, 0, 3, counts, nullptr);
    const auto same = [&](const Made& m) { return m.cell.declaration.content == first.cell.declaration.content ? Real(1) : Real(0); };
    hold("the same content: moved by lengths that round", same(moved), 1, 0);
    hold("  without the others to look among", same(alone), 0, 0);
    hold("  a body aside by a quarter of its side", same(put(there, 0.0625, 3, counts, &alike)), 0, 0);
    hold("  a lamp brighter by a tenth", same(put(there, 0, 3.3, counts, &alike)), 0, 0);
    counts.stream = 10;
    hold("  another stream", same(put(there, 0, 3, counts, &alike)), 0, 0);
    // (Asked for first by the moved one; the lines are the first one's all the same.)
    const GroupMade a = moved.made(), b = first.made(), own = alone.made();
    hold("one table: what goes straight through, the moved one's less the first one's", a.straight - b.straight, 0, 0);
    hold("one table: seconds, the moved one's less the first one's", a.seconds - b.seconds, 0, 0);
    const Real few = Real(16) / static_cast<Real>(own.lines);  // so many lines may fall otherwise by rounding
    hold("what goes straight through, against its own lines", a.straight, own.straight, few);
    hold("what scatters, against its own lines", a.scattered, own.scattered, few);
    hold("what the lamp sends out unhindered, of all it sends", a.sent_straight / a.sent, own.sent_straight / own.sent, few);
    std::printf(failures == 0 ? "alike groups: all within\n" : "alike groups: %d FAILED\n", failures);
    return failures == 0 ? 0 : 1;
}
