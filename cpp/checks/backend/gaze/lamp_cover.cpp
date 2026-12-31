// The lines of a piece to the lamps met (docs/gaze.md 7, COVER). In the mean over many streams the lines to each lamp stand
// for all of it, at any price, and their numbers are even; none stands for more than the price; a lower price keeps the lines
// there were. The lamps are of very unlike strength, and one lies across the others, so that a side of a fork has the very box
// of its branch. A lamp that is met or lost changes no line to a lamp outside the lowest branch that holds it with another one;
// a node of the world that opens changes none to a lamp outside it. Lamps added behind a wall change neither who is met nor the
// price, and the light not in the mean. And the light such lines bring a floor, against the sum over all lamps of what
// their cells send it, by a quadrature; the same of a lamp among bodies in one region, which glows on every side by what they
// scatter.
#include "../../../src/backend/gaze/sources/lamps/lamp_cover.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/gaze/look.hpp"
#include "bolt/backend/gaze/world.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/empty/empty_space.hpp"
#include "bolt/frontend/group/group_cell.hpp"
#include "bolt/frontend/group/world_tree.hpp"
#include "bolt/frontend/handmade/diffuse_slab.hpp"
#include "bolt/frontend/handmade/lambert_box.hpp"
#include "bolt/frontend/handmade/lamp.hpp"
#include "../../../src/backend/gaze/sources/points/connections.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;

    constexpr int N = 4, K = 2, PLUS_Y = 3, MINUS_Y = 2, FLOOR = 0;
    constexpr Real STANDARD_ERRORS = 5;

    int failures = 0;

    void hold(const std::string& what, bool good, Real got, const char* how, Real expected) {
        failures += good ? 0 : 1;
        std::printf("%-78s %.6g  %s %.6g%s\n", what.c_str(), double(got), how, double(expected), good ? "" : "  FAILED");
    }

    // `at`: the middle of its underside, which shines.
    UnifiedCell lamp_at(Vec3 at, Vec3 half, Real radiance, Real turned = 0) {
        HandmadeCell h = lamp(half, N, K, MINUS_Y, {0, 0}, {1, 1}, {radiance, radiance, radiance});
        h.cell.placement.origin = at + Vec3{0, half.y, 0};
        h.cell.placement.axis[0] = {std::cos(turned), 0, std::sin(turned)};
        h.cell.placement.axis[2] = {-std::sin(turned), 0, std::cos(turned)};
        return std::move(h.cell);
    }

    UnifiedCell floor() {
        HandmadeCell h = diffuse_slab({4, 0.1, 4}, N, K, PLUS_Y, {0.5, 0.5, 0.5}, SlabParts::BOTH, {2, 2, 4, 1});
        h.cell.placement.origin = {0, -0.1, 0};
        return std::move(h.cell);
    }

    // A floor of 8 by 8 and over it a long lamp turned by an eighth, with one lamp in each of two corners of its box, and three
    // beside it. The index cuts by the middles: the long lamp and the second are a side of a fork whose branch, the first with
    // them, has the very box of that side, the long lamp's. Were its number that of the branch, it would be one that is known to
    // have led to the first: the strengths are such that this happens often.
    std::vector<UnifiedCell> room() {
        std::vector<UnifiedCell> cells;
        cells.push_back(floor());
        cells.push_back(lamp_at({0, 3, 0}, {2.4, 0.05, 0.1}, 1, PI / 4));
        cells.push_back(lamp_at({-1.2, 3, 1.2}, {0.2, 0.04, 0.2}, 40));
        cells.push_back(lamp_at({1.2, 3, -1.2}, {0.1, 0.04, 0.1}, 5));
        cells.push_back(lamp_at({3.4, 3, 0.6}, {0.1, 0.04, 0.1}, 400));
        cells.push_back(lamp_at({3.4, 3, 2}, {0.1, 0.04, 0.1}, 0.02));
        cells.push_back(lamp_at({3.4, 3, 3}, {0.1, 0.04, 0.1}, 0.5));
        return cells;
    }

    std::vector<const UnifiedCell*> pointers_to(const std::vector<UnifiedCell>& cells) {
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& c : cells) {
            pointers.push_back(&c);
        }
        return pointers;
    }

    bool same_box(const SourceIndex::Branch& a, const SourceIndex::Branch& b) {
        return length(a.lo - b.lo) + length(a.hi - b.hi) == 0;
    }

    std::set<int> all_of(const SourceIndex& index, std::size_t cells) {
        std::set<int> lamps;
        for (int c = 0; c < static_cast<int>(cells); ++c) {
            if (index.holds(c)) {
                lamps.insert(c);
            }
        }
        return lamps;
    }

    // Of every branch, at places all about: the sizes of its two sides together over its own.
    void two_sides(const std::string& where, const MetTree& lamps) {
        Real most = 0;
        for (std::size_t b = 0; b < lamps.branches(); ++b) {
            const SourceIndex::Branch& here = lamps.branch(static_cast<int>(b));
            for (std::uint64_t k = 0; here.left >= 0 && k < 512; ++k) {
                const auto u = [&](std::uint64_t what) { return keyed_uniform(37, b, k, what); };
                const LitPlace at{{Real(24) * u(1) - Real(6), Real(6) * u(2), Real(10) * u(3) - Real(5)}, u(7) * u(7),
                                  normalize(Vec3{u(4) - Real(0.5), u(5) - Real(0.5), u(6) - Real(0.5)})};
                const Real sides = LampCover::size_of(lamps.branch(here.left), at) +
                                   (here.right >= 0 ? LampCover::size_of(lamps.branch(here.right), at) : Real(0));
                const Real own = LampCover::size_of(here, at);
                most = std::max(most, sides > 0 ? sides / own : Real(0));
            }
        }
        hold(where + ": the two sides of a branch over it", most <= 1 + numerics().check_two_level, most, "at most", 1);
    }

    Real all_sizes(const MetTree& lamps, const LitPlace& at) {
        Real sum = 0;
        for (const int id : lamps.lamps()) {
            sum += LampCover::size_of(lamps.branch(id), at);
        }
        return sum;
    }

    // What the lines of a place are, over the streams.
    void over_streams(const MetTree& met, const LitPlace& at, Real price_share) {
        constexpr int STREAMS = 40000;
        const LampCover cover(met);
        const Real all = all_sizes(met, at), price = price_share * all;
        struct OfLamp {
            Real sum = 0, squares = 0, u = 0, u_squares = 0;
        };
        std::map<int, OfLamp> lamps;
        Real most = 0, lost = 0, count = 0;
        LampLedger ledger;
        for (int s = 0; s < STREAMS; ++s) {
            std::vector<LampLines> lines, more;
            cover.lines(at, {}, 1, price, static_cast<std::uint64_t>(s), 7, &lines, &ledger);
            cover.lines(at, {}, 1, price / 3, static_cast<std::uint64_t>(s), 7, &more, &ledger);
            std::map<int, Real> here;
            for (const LampLines& to : lines) {
                const auto id = std::find_if(met.lamps().begin(), met.lamps().end(), [&](int b) { return met.branch(b).cell == to.lamp; });
                const SourceIndex::Branch& lamp = met.branch(*id);
                count += static_cast<Real>(to.count) / STREAMS;
                most = std::max(most, LampCover::size_of(lamp, at) / (static_cast<Real>(to.count) * to.chance * price));
                here[to.lamp] += 1 / to.chance;
                OfLamp& of = lamps[to.lamp];
                of.u += (to.u - Real(0.5)) / to.chance;
                of.u_squares += (to.u - Real(0.5)) * (to.u - Real(0.5)) / (to.chance * to.chance);
                lost += std::none_of(more.begin(), more.end(), [&](const LampLines& m) {
                    return m.lamp == to.lamp && std::abs(m.u - to.u) <= numerics().check_two_level && m.count >= to.count;
                });
            }
            for (const auto& [lamp, weight] : here) {
                lamps[lamp].sum += weight;
                lamps[lamp].squares += weight * weight;
            }
        }
        Real off = 0, uneven = 0;
        for (const auto& [lamp, of] : lamps) {
            const Real mean = of.sum / STREAMS, error = std::sqrt(std::max<Real>(of.squares / STREAMS - mean * mean, 0) / STREAMS);
            off = std::max(off, std::abs(mean - 1) / (error + numerics().check_two_level));
            uneven = std::max(uneven, std::abs(of.u) / std::sqrt(of.u_squares));
        }
        std::printf("a line for %.3g of what all lamps are worth: %.1f lines\n", double(price_share), double(count));
        hold("  the lamps that got a line", lamps.size() == met.lamps().size(), static_cast<Real>(lamps.size()), "expected",
             static_cast<Real>(met.lamps().size()));
        hold("  what the lines to a lamp stand for, off it in standard errors", off <= STANDARD_ERRORS, off, "at most", STANDARD_ERRORS);
        hold("  the numbers left to the lines, off the middle in standard errors", uneven <= STANDARD_ERRORS, uneven, "at most",
             STANDARD_ERRORS);
        hold("  the most a line stands for, in prices", most <= 1 + numerics().check_two_level, most, "at most", 1);
        hold("  the lines gone at a third of the price", lost == 0, lost, "expected", 0);
    }

    using Line = std::tuple<int, long, Real, Real>;
    // The lines to the lamps that `out` does not name.
    template <class Out> std::vector<Line> lines_but(const std::vector<LampLines>& lines, const Out& out) {
        std::vector<Line> of;
        for (const LampLines& to : lines) {
            if (!out(to.lamp)) {
                of.push_back({to.lamp, to.count, to.chance, to.u});
            }
        }
        std::sort(of.begin(), of.end());
        return of;
    }

    // One lamp after another not met: the lines to the lamps outside the lowest branch that holds it with another one.
    void met_and_lost(const SourceIndex& index, const std::set<int>& all) {
        const MetTree whole(index, all);
        const LampCover with(whole);
        long outside = 0, changed = 0, to_lost = 0;
        for (const int lost : all) {
            std::set<int> others = all;
            others.erase(lost);
            const MetTree left(index, others);
            const LampCover without(left);
            std::set<int> under;
            for (int id = index.branch_of(lost); under.size() < 2; id = index.branch_above(id)) {
                std::vector<int> below{id};
                while (!below.empty()) {
                    const SourceIndex::Branch b = index.branch(below.back());
                    below.pop_back();
                    if (b.left < 0) {
                        under.insert(b.cell);
                    }
                    for (const int side : {b.left, b.right}) {
                        if (side >= 0) {
                            below.push_back(side);
                        }
                    }
                }
            }
            two_sides("lamp " + std::to_string(lost) + " not met", left);
            for (std::uint64_t k = 0; k < 512; ++k) {
                const auto u = [&](std::uint64_t what) { return keyed_uniform(43, static_cast<std::uint64_t>(lost), k, what); };
                const LitPlace at{{Real(8) * u(1) - Real(4), Real(2) * u(2), Real(8) * u(3) - Real(4)}, Real(0.2) * u(4), {0, 1, 0}};
                LampLedger ledger;
                const Real price = std::pow(Real(10), -3 * u(5)) * all_sizes(whole, at);
                std::vector<LampLines> a, b;
                with.lines(at, {}, 1, price, k, k, &a, &ledger);
                without.lines(at, {}, 1, price, k, k, &b, &ledger);
                const auto in = [&](int lamp) { return under.count(lamp) > 0; };
                const std::vector<Line> x = lines_but(a, in), y = lines_but(b, in);
                outside += static_cast<long>(x.size());
                changed += x == y ? 0 : 1;
                to_lost += std::any_of(b.begin(), b.end(), [&](const LampLines& to) { return to.lamp == lost; }) ? 1 : 0;
            }
        }
        std::printf("one lamp or another not met, %ld lines outside the branch it shares\n", outside);
        hold("  lines went elsewhere", outside > 0, static_cast<Real>(outside), "above", 0);
        hold("  the places where a line elsewhere changed", changed == 0, static_cast<Real>(changed), "expected", 0);
        hold("  the places with a line to the lamp not met", to_lost == 0, static_cast<Real>(to_lost), "expected", 0);
    }

    // The nodes of the world opened one after another, with all they lie in: the lines to the lamps outside.
    void nodes() {
        std::vector<UnifiedCell> cells = room();
        for (int k = 0; k < 24; ++k) {
            cells.push_back(lamp_at({Real(6) + k % 6, Real(3), Real(k / 6)}, {0.1, 0.05, 0.1}, k % 5 == 0 ? 20 : 0.3));
        }
        cells.push_back(EmptySpace({0, 0, 0}, 100).unified());
        const ScaleTree tree = add_nodes({2, 4, 8, 8, 1, 1024, 9}, &cells);
        const auto in_node = [&](int c, int node) {
            while (c >= 0 && c != node) {
                c = tree.parent[static_cast<std::size_t>(c)];
            }
            return c == node;
        };
        AssetStore store;
        World shut(pointers_to(cells), tree, FieldBuildCounts{}, 1, store), wide(pointers_to(cells), tree, FieldBuildCounts{}, 1, store);
        long opened = 0, outside = 0, changed = 0;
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
            ++opened;
            const MetTree met_before(shut.source_index(), all_of(shut.source_index(), cells.size())),
                met_after(wide.source_index(), all_of(wide.source_index(), cells.size()));
            two_sides("node " + std::to_string(node) + " open", met_after);
            const LampCover before(met_before), after(met_after);
            for (std::uint64_t k = 0; k < 512; ++k) {
                const auto u = [&](std::uint64_t what) { return keyed_uniform(41, static_cast<std::uint64_t>(node), k, what); };
                const LitPlace at{{Real(16) * u(1) - Real(4), Real(2) * u(2), Real(8) * u(3) - Real(4)}, Real(0.2) * u(4), {0, 1, 0}};
                LampLedger ledger;
                const Real price = std::pow(Real(10), -3 * u(5)) * all_sizes(met_before, at);
                std::vector<LampLines> a, b;
                before.lines(at, {}, 1, price, k, k, &a, &ledger);
                after.lines(at, {}, 1, price, k, k, &b, &ledger);
                const auto others = [&](const std::vector<LampLines>& lines) {
                    return lines_but(lines, [&](int lamp) { return in_node(lamp, node); });
                };
                const std::vector<Line> x = others(a), y = others(b);
                outside += static_cast<long>(x.size());
                changed += x == y ? 0 : 1;
            }
        }
        std::printf("%ld nodes opened in turn, %ld lines to lamps outside them\n", opened, outside);
        hold("  a node was opened, and lines went elsewhere", opened > 0 && outside > 0, static_cast<Real>(opened), "above", 0);
        hold("  the places where a line elsewhere changed", changed == 0, static_cast<Real>(changed), "expected", 0);
    }

    // The floor with its lamps, asked, and beyond a wall as many more lamps as said: the light on the floor.
    struct Walled {
        std::vector<UnifiedCell> cells;
        std::unique_ptr<Carrier> carrier;
        AssetStore store;
        std::unique_ptr<World> world;

        explicit Walled(int hidden) {
            cells = room();
            // (Its broad face looks at the floor.)
            HandmadeCell wall = diffuse_slab({6, 0.1, 8}, N, K, PLUS_Y, {0.5, 0.5, 0.5}, SlabParts::BOTH, {2, 2, 4, 1});
            wall.cell.placement.origin = {4.6, 2, 0};
            wall.cell.placement.axis[0] = {0, 1, 0};
            wall.cell.placement.axis[1] = {-1, 0, 0};
            wall.cell.placement.axis[2] = {0, 0, 1};
            cells.push_back(std::move(wall.cell));
            for (int k = 0; k < hidden; ++k) {
                cells.push_back(lamp_at({Real(6) + k, 3, Real(k % 3)}, {0.1, 0.05, 0.1}, 300));
            }
            cells.push_back(EmptySpace({0, 0, 0}, 100).unified());
            carrier = std::make_unique<Carrier>(pointers_to(cells));
            world = std::make_unique<World>(*carrier, FieldBuildCounts{2, 2, 4, 1}, 1, store);
        }
        Sources lit(std::uint64_t stream) {
            GazeCounts g;
            g.look_side = 4;
            g.look_points = 2;
            g.lamp_share = 0.25;
            g.line_price = 1;
            g.max_tries = g.line_steps = 8;
            g.branch_target = 0.1;
            g.source_price = 1;
            g.stream = stream;
            const Asset& a = world->asset(FLOOR);
            gaze::Region region;
            region.cells = {FLOOR};
            region.joined[FLOOR] = 0;
            CellDemand& w = region.demand[FLOOR];
            w.in.assign(a.entries.in_ref.size(), {});
            w.out.assign(a.entries.out_ref.size(), {});
            w.through = w.out;
            std::vector<Port> in;
            for (const int i : a.face_in[PLUS_Y]) {
                w.in[static_cast<std::size_t>(i)] = {1, 1, 1};
                in.push_back({FLOOR, i});
            }
            region.asked.insert({FLOOR, PLUS_Y});
            for (Relation& found : look_out(*world, {FLOOR, PLUS_Y}, in, std::vector<Real>(in.size(), 1), g, nullptr)) {
                region.relations[found.in] = std::move(found);
            }
            return entry_sources(*world, region, g, nullptr);
        }
    };

    Real light_of(const Sources& s) {
        Real sum = 0;
        for (const Colour& c : s.laid.at(FLOOR).in) {
            sum += c.x;
        }
        return sum;
    }

    // Lamps behind the wall: who is met and the price are the same to the bit, the light in the mean.
    void behind_a_wall() {
        constexpr int STREAMS = 400;
        const int before = static_cast<int>(room().size()) - 1;
        Walled alone(0);
        for (const int behind : {before, before - 1}) {
            Walled more(behind);
            long others = 0, prices = 0;
            Real sum = 0, squares = 0, light = 0;
            for (int k = 0; k < STREAMS; ++k) {
                const auto stream = static_cast<std::uint64_t>(k) + 1;
                const Sources a = alone.lit(stream), b = more.lit(stream);
                others += a.met == b.met ? 0 : 1;
                prices += a.lamps.line_worth == b.lamps.line_worth ? 0 : 1;
                const Real gap = light_of(b) - light_of(a);
                sum += gap / STREAMS;
                squares += gap * gap / STREAMS;
                light += light_of(a) / STREAMS;
            }
            const Real error = std::sqrt(std::max<Real>(squares - sum * sum, 0) / (STREAMS - 1));
            std::printf("%d lamps, and %d behind a wall: the light %.6g\n", before, behind, double(light));
            hold("  the streams that met others", others == 0, static_cast<Real>(others), "expected", 0);
            hold("  the streams with another price", prices == 0, static_cast<Real>(prices), "expected", 0);
            hold("  the light more than without, in standard errors", std::abs(sum) <= STANDARD_ERRORS * error, std::abs(sum) / error,
                 "at most", STANDARD_ERRORS);
        }
    }

    // A world and the demand of its floor's top.
    struct Lit {
        std::vector<UnifiedCell> cells;
        std::unique_ptr<Carrier> carrier;
        AssetStore store;
        std::unique_ptr<World> world;
        gaze::Region region;

        explicit Lit(std::vector<UnifiedCell> all) : cells(std::move(all)) {
            carrier = std::make_unique<Carrier>(pointers_to(cells));
            world = std::make_unique<World>(*carrier, FieldBuildCounts{2, 2, 4, 1}, 1, store);
            const Asset& a = world->asset(FLOOR);
            region.cells = {FLOOR};
            region.joined[FLOOR] = 0;
            CellDemand& w = region.demand[FLOOR];
            w.in.assign(a.entries.in_ref.size(), {});
            // Uneven, so that the pieces have lines at unlike counts.
            for (const int i : a.face_in[PLUS_Y]) {
                const Real of = a.entries.in_ref[static_cast<std::size_t>(i)].piece % 3 == 0 ? 1 : 0.05;
                w.in[static_cast<std::size_t>(i)] = {of, of, of};
            }
            w.out.assign(a.entries.out_ref.size(), {});
            w.through = w.out;
        }
        Real light(long lines, std::uint64_t stream) {
            GazeCounts g;
            g.look_side = 4;
            g.look_points = 2;
            g.lamp_share = 2;  // more than a hemisphere: no lamp is near for what it spans
            g.stream = stream;
            const NearLamps lamps(*world, region, g);
            Real demand = 0;
            for (const LitFace& face : lamps.faces()) {
                demand += face.demand;
            }
            g.source_price = demand / static_cast<Real>(lines);
            Real sum = 0;
            for (const Connections::Laid& l : connect(*world, region, lamps, all_of(world->source_index(), cells.size()), g, 0).laid) {
                sum += l.flux.x;
            }
            return sum;
        }
    };

    // The mean over streams and its standard error.
    std::pair<Real, Real> mean_of(Lit& lit, long lines, int streams) {
        Real sum = 0, squares = 0;
        for (int s = 0; s < streams; ++s) {
            const Real v = lit.light(lines, static_cast<std::uint64_t>(s) + 1);
            sum += v / static_cast<Real>(streams);
            squares += v * v / static_cast<Real>(streams);
        }
        return {sum, std::sqrt(std::max<Real>(squares - sum * sum, 0) / static_cast<Real>(streams - 1))};
    }

    // What a lamp's cell sends the floor with nothing between, by its out-entries and the midpoints of squares of both.
    Real sent_to_floor(Lit& lit, int lamp) {
        constexpr int ON_FLOOR = 96, ON_PIECE = 6;
        const UnifiedCell& cell = lit.world->cell(lamp);
        const Asset& asset = lit.world->asset(lamp);
        Real sum = 0;
        for (std::size_t p = 0; p < asset.entries.pieces.size(); ++p) {
            const EntryPiece& piece = asset.entries.pieces[p];
            const EntryGroup& group = asset.entries.out_group[p];
            const FaceGeometry& face = cell.geometry.faces[static_cast<std::size_t>(piece.face)];
            const Vec3 normal = cell.placement.to_world_direction(face.normal());
            Vec2 lo, hi;
            bounds(piece.polygons.front(), lo, hi);
            for (int k = 0; k < ON_PIECE * ON_PIECE; ++k) {
                const Vec2 st{lo.x + (hi.x - lo.x) * (k % ON_PIECE + Real(0.5)) / ON_PIECE, lo.y + (hi.y - lo.y) * (k / ON_PIECE + Real(0.5)) / ON_PIECE};
                const Vec3 y = cell.placement.to_world(face.point(st));
                Real of_point = 0;
                for (int f = 0; f < ON_FLOOR * ON_FLOOR; ++f) {
                    const Vec3 x{Real(8) * (f % ON_FLOOR + Real(0.5)) / ON_FLOOR - 4, 0, Real(8) * (f / ON_FLOOR + Real(0.5)) / ON_FLOOR - 4};
                    const Vec3 to = x - y, d = (1 / length(to)) * to;
                    const Real out = dot(d, normal);
                    if (out > 0 && d.y < 0) {
                        const int square = face_square_of(face.frame(), cell.placement.to_local_direction(d), cell.geometry.K);
                        const auto j = static_cast<std::size_t>(group.first + square);
                        of_point += asset.emitted_out[j].x / asset.entries.out_measure[j] * out * -d.y / dot(to, to);
                    }
                }
                sum += of_point * piece.area / (ON_PIECE * ON_PIECE) * 64 / (ON_FLOOR * ON_FLOOR);
            }
        }
        return sum;
    }

    void light(const std::string& what, std::vector<UnifiedCell> cells) {
        Lit lit(std::move(cells));
        Real sum = 0;
        for (int l = 1; l < static_cast<int>(lit.cells.size()); ++l) {
            sum += sent_to_floor(lit, l);
        }
        for (const long lines : {5, 50}) {
            const auto [mean, error] = mean_of(lit, lines, 4000);
            // (The quadrature is right to some 1e-4.)
            const Real allowed = STANDARD_ERRORS * error + Real(3e-4) * sum;
            hold(what + " by about " + std::to_string(lines) + " lines, allowed " + std::to_string(double(allowed)),
                 std::abs(mean - sum) <= allowed, mean, "its cells send", sum);
        }
    }

    // A lamp among white bodies, all in one region.
    std::vector<UnifiedCell> glowing(std::vector<UnifiedCell>* members) {
        members->clear();
        members->push_back(lamp_at({0, 3.6, 0}, {0.1, 0.05, 0.1}, 10));
        for (int k = 0; k < 4; ++k) {
            LambertFaces white;
            white.lit.fill(true);
            white.reflect = {0.8, 0.8, 0.8};
            HandmadeCell h = lambert_box({0.15, 0.1, 0.15}, 2, K, white);
            h.cell.placement.origin = {k % 2 == 0 ? Real(-0.3) : Real(0.3), 3.2, k / 2 == 0 ? Real(-0.3) : Real(0.3)};
            members->push_back(std::move(h.cell));
        }
        std::vector<UnifiedCell> cells;
        cells.push_back(floor());
        cells.push_back(group_when_asked(pointers_to(*members), {-0.5, 3, -0.5}, {0.5, 3.8, 0.5}, {2, 4, 8, 8, 64, 1024, 9}, nullptr, nullptr));
        return cells;
    }

}  // namespace

int main() {
    const std::vector<UnifiedCell> cells = room();
    const Carrier carrier(pointers_to(cells));
    const SourceIndex index(carrier);
    long same = 0;
    for (std::size_t b = 0; b < index.branches(); ++b) {
        const SourceIndex::Branch here = index.branch(static_cast<int>(b));
        for (const int side : {here.left, here.right}) {
            same += side >= 0 && index.branch(side).left >= 0 && same_box(index.branch(side), here) ? 1 : 0;
        }
    }
    hold("the forks with a side that is a branch and has their very box", same > 0, static_cast<Real>(same), "above", 0);
    const std::set<int> all = all_of(index, cells.size());
    const MetTree lamps(index, all);
    two_sides("the room", lamps);
    for (const Real price : {Real(2), Real(0.9), Real(0.5), Real(0.2), Real(0.05), Real(0.01)}) {
        over_streams(lamps, {{0.4, 0, -0.3}, 0.25, {0, 1, 0}}, price);
    }
    // One lamp or another not met, whose power the branches above it keep.
    for (const int lost : {2, 4}) {
        std::set<int> others = all;
        others.erase(lost);
        std::printf("lamp %d not met: ", lost);
        over_streams(MetTree(index, others), {{0.4, 0, -0.3}, 0.25, {0, 1, 0}}, 0.5);
    }
    met_and_lost(index, all);
    nodes();
    behind_a_wall();
    light("the light of all lamps", room());
    std::vector<UnifiedCell> members;
    light("the light of a region that glows", glowing(&members));
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
