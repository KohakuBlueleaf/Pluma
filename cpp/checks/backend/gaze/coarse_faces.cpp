// Faces whose pieces are merged (docs/gaze.md 13): a furnace of radiance 1 at one level and at mixed ones, on faces that
// contacts cut; one random light measured from both sides of the equation, with any nodes open and any blocks; the region by
// the rule; two boards against the closed form's mean over every group; a near lamp over a face, which its blocks take by
// their own looks; a block that hardly any light reaches; and all levels of a face in one pass against each alone.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../../apps/backend/gaze/truth_cases.hpp"
#include "../../../src/backend/gaze/demand/entry_groups.hpp"
#include "../../../src/backend/gaze/demand/operator_levels.hpp"
#include "../../../src/backend/gaze/demand/waves/telling_apart.hpp"
#include "bolt/frontend/group/world_tree.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/gaze/drive.hpp"
#include "bolt/backend/gaze/look.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/handmade/box.hpp"
#include "bolt/frontend/handmade/lamp.hpp"
#include "bolt/frontend/handmade/scattering_box.hpp"

namespace {
    using namespace bolt;
    using namespace bolt::gaze;
    using truth::MINUS_Y;
    using truth::PLUS_Y;

    constexpr int N = 8, K = 4, WHOLE = 3, RUNS = 48;
    // Of means over keyed runs; the largest of the 85 groups of a face at the levels 0 to 3 is held.
    constexpr Real STANDARD_ERRORS = 5;

    int failures = 0;

    void hold(const std::string& what, Real got, Real expected, Real allowed) {
        const bool good = std::abs(got - expected) <= allowed;
        failures += good ? 0 : 1;
        std::printf("%-78s %.10g  expected %.10g  off %.1e  allowed %.1e%s\n", what.c_str(), double(got), double(expected),
                    double(got - expected), double(allowed), good ? "" : "  FAILED");
    }

    GazeCounts counts(int stream) {
        GazeCounts g;
        g.held_most = 1;
        g.line_price = 0.01;
        g.source_price = 0.01;
        g.look_side = 4;
        g.look_points = 2;
        g.lamp_share = 0.25;
        g.line_steps = 64;
        g.max_tries = 64;
        g.branch_target = 1e-3;
        g.max_waves = 1000;
        g.stream = static_cast<std::uint64_t>(stream);
        return g;
    }

    const FieldBuildCounts PASSAGE{4, 4, 16, 1};

    UnifiedCell at(HandmadeCell h, Vec3 lo, Vec3 hi) {
        h.cell.placement.origin = Real(0.5) * (lo + hi);
        return std::move(h.cell);
    }
    UnifiedCell bolt_at(HandmadeCell h, Vec3 middle) {
        h.cell.placement.origin = middle;
        return std::move(h.cell);
    }
    UnifiedCell board(Vec3 lo, Vec3 hi, const std::vector<int>& lit, Real albedo) {
        LambertFaces f;
        for (const int face : lit) {
            f.lit[static_cast<std::size_t>(face)] = true;
        }
        f.reflect = {albedo, albedo, albedo};
        return at(lambert_box(Real(0.5) * (hi - lo), N, K, f), lo, hi);
    }

    struct Scene {
        std::vector<UnifiedCell> cells;
        std::unique_ptr<Carrier> carrier;
        AssetStore store;
        std::unique_ptr<World> world;

        Scene(std::vector<UnifiedCell> given, UnifiedCell space) : cells(std::move(given)) {
            cells.push_back(std::move(space));
            std::vector<const UnifiedCell*> pointers;
            for (const UnifiedCell& c : cells) {
                pointers.push_back(&c);
            }
            carrier = std::make_unique<Carrier>(pointers);
            world = std::make_unique<World>(*carrier, PASSAGE, 1, store);
        }
        int count() const { return static_cast<int>(cells.size()) - 1; }
        const CellEntries& entries(int c) { return world->asset(c).entries; }

        // Every cell in the solve with demand 1 on its entries, nothing asked.
        gaze::Region all() {
            gaze::Region r;
            for (int c = 0; c < count(); ++c) {
                r.cells.push_back(c);
                r.joined[c] = 0;
                CellDemand& w = r.demand[c] = no_demand(world->asset(c));
                std::fill(w.in.begin(), w.in.end(), Colour{1, 1, 1});
            }
            return r;
        }
        // The face asked at a level.
        void ask(gaze::Region* r, Face face, int level, const GazeCounts& g) {
            const CellEntries& e = entries(face.cell);
            const std::vector<int> pieces = grouped_pieces(e, face.face, level);
            std::vector<int>& first = r->first_of_group[face.cell];
            first.resize(static_cast<std::size_t>(e.in_count()), -1);
            std::map<int, int> sizes;
            const auto first_of = [&](int i) {
                const EntryRef ref = e.in_ref[static_cast<std::size_t>(i)];
                return e.in_group[static_cast<std::size_t>(pieces[static_cast<std::size_t>(ref.piece)])].first + ref.square;
            };
            const std::vector<int>& in = world->asset(face.cell).face_in[static_cast<std::size_t>(face.face)];
            for (const int i : in) {
                ++sizes[first_of(i)];
            }
            Looking looking{face, {}, {}, level};
            for (const auto& [i, size] : sizes) {
                looking.in.push_back({face.cell, i});
                looking.demand.push_back(1);
            }
            for (const int i : in) {
                first[static_cast<std::size_t>(i)] = sizes[first_of(i)] > 1 ? first_of(i) : -1;
            }
            r->asked.insert(face);
            std::vector<std::vector<Relation>> looks = look_out(*world, {looking}, g, nullptr);
            for (Relation& found : looks.front()) {
                r->relations[found.in] = std::move(found);
            }
        }
    };

    // All levels of a face at once: each block sees what it sees where its level looks alone, to the bit, and the directions
    // are gone through once.
    void one_pass() {
        truth::TruthCase room;
        const truth::CaseCounts k{N, K, 1, PASSAGE};
        truth::case_parts::room(room, "room", k, {0, 0, 0}, {1.1, 0.9, 1.3}, {0.5, 0.5, 0.5}, {});
        room.cells.push_back(board({0.33, 0, 0.27}, {0.62, 0.31, 0.71}, {0, 1, 2, 3, 4, 5}, 0.5));
        Scene s(std::move(room.cells), EmptySpace({0, 0, 0}, 20).add(ConstantEnvironment{{1, 1, 1}}).unified());
        const GazeCounts g = counts(3);
        long terms = 0, other = 0, faces = 0, more = 0;
        for (int c = 0; c < s.count(); ++c) {
            const CellEntries& e = s.entries(c);
            for (int f = 0; f < 6; ++f) {
                const std::vector<int>& in = s.world->asset(c).face_in[static_cast<std::size_t>(f)];
                const int most = in.empty() ? 0 : whole_face_level(e, f);
                if (most == 0) {
                    continue;
                }
                // A task is one direction square: so are the looks here.
                std::vector<Looking> looks;
                for (int level = 0; level <= most; ++level) {
                    const std::vector<int> first = grouped_pieces(e, f, level);
                    Looking l{{c, f}, {}, {}, level};
                    for (const int i : in) {
                        const EntryRef ref = e.in_ref[static_cast<std::size_t>(i)];
                        if (ref.square == 1 && first[static_cast<std::size_t>(ref.piece)] == ref.piece) {
                            l.in.push_back({c, i});
                            l.demand.push_back(1);
                        }
                    }
                    looks.push_back(std::move(l));
                }
                LookCounts together, alone;
                const std::vector<std::vector<Relation>> all = look_out(*s.world, looks, g, &together);
                for (std::size_t n = 0; n < looks.size(); ++n) {
                    LookCounts once;
                    const std::vector<Relation> one = look_out(*s.world, {looks[n]}, g, &once).front();
                    alone = once;
                    for (std::size_t r = 0; r < one.size(); ++r) {
                        const Relation &a = all[n][r], &b = one[r];
                        other += a.seen.size() != b.seen.size() || a.sky.size() != b.sky.size() || a.lost != b.lost;
                        for (std::size_t t = 0; t < std::min(a.seen.size(), b.seen.size()); ++t) {
                            ++terms;
                            other += !(a.seen[t].out == b.seen[t].out) || a.seen[t].measure != b.seen[t].measure;
                        }
                    }
                }
                ++faces;
                more += together.directions != alone.directions;
            }
        }
        std::printf("all levels in one pass: %ld faces, %ld terms\n", faces, terms);
        failures += faces > 0 && terms > 0 ? 0 : 1;
        hold("  what is not as where the level looks alone", other, 0, 0);
        hold("  faces with other directions than one level takes", more, 0, 0);
    }

    // Every surface, and the sky, sends radiance 1; those of the room of the albedo `albedo` by reflecting. A box stands on
    // the floor and a panel hangs from the wall, so that contacts cut the faces.
    void furnace(const std::string& name, Real albedo, const std::function<int(Face)>& level) {
        truth::TruthCase room;
        const truth::CaseCounts k{N, K, 1, PASSAGE};
        const Colour rho{albedo, albedo, albedo};
        truth::case_parts::room(room, "room", k, {0, 0, 0}, {1.1, 0.9, 1.3}, rho, {});
        room.cells.push_back(board({0.33, 0, 0.27}, {0.62, 0.31, 0.71}, {0, 1, 2, 3, 4, 5}, albedo));
        Scene s(std::move(room.cells), EmptySpace({0, 0, 0}, 20).add(ConstantEnvironment{{1, 1, 1}}).unified());
        const GazeCounts g = counts(3);
        gaze::Region r = s.all();
        long entries = 0;
        for (int c = 0; c < s.count(); ++c) {
            for (int f = 0; f < 6; ++f) {
                s.ask(&r, {c, f}, level({c, f}), g);
            }
            entries += s.entries(c).in_count();
        }
        const long rows = static_cast<long>(r.relations.size());
        Sources sources = entry_sources(*s.world, r, g, nullptr);
        for (int c = 0; c < s.count(); ++c) {
            const Asset& a = s.world->asset(c);
            std::vector<Colour>& out = sources.laid[c].out;
            for (std::size_t j = 0; j < a.entries.out_measure.size(); ++j) {
                out.push_back(a.entries.out_measure[j] * (Colour{1, 1, 1} - a.reflected_share[j]));
            }
        }
        const Light light = drive(*s.world, r, sources, g);
        Real off = 0;
        for (int c = 0; c < s.count(); ++c) {
            const std::vector<Real>& nu = s.entries(c).in_measure;
            for (std::size_t i = 0; i < nu.size(); ++i) {
                off = std::max(off, std::abs(light.cells.at(c).in[i].x / nu[i] - 1));
            }
        }
        std::printf("%s: %ld rows for %ld entries, the waves' rest %.1e\n", name.c_str(), rows, entries, double(light.rest));
        hold("  the largest distance of an entry's radiance from 1", off, 0,
             numerics().gaze_row_excess + (albedo > 0 ? numerics().solve_stop : Real(0)));
    }

    // The nodes that the cell lies in: what the instrument reads stands.
    void open_above(const ScaleTree& tree, int cell, std::vector<char>* open) {
        for (int p = tree.parent[static_cast<std::size_t>(cell)]; p >= 0; p = tree.parent[static_cast<std::size_t>(p)]) {
            (*open)[static_cast<std::size_t>(p)] = 1;
        }
    }

    // A world with a tree: a black floor that the instrument reads, boards over it, and a swarm of 64 bodies between. Which
    // nodes are open and how every face is divided is drawn; the waves of demand and those of light go on until they have
    // settled, and one random light is measured from both sides of the equation.
    // Blocks that stand of a cell, drawn: every one is divided with the probability `share`.
    CellCut drawn_cut(const OperatorLevels& levels, Real share, const std::function<Real()>& number) {
        const auto draw = [&](const PlaceTree& tree) {
            std::vector<int> open = tree.roots, done;
            while (!open.empty()) {
                const int n = open.back();
                open.pop_back();
                const PlaceTree::Node& node = tree.nodes[static_cast<std::size_t>(n)];
                if (!node.children.empty() && number() < share) {
                    open.insert(open.end(), node.children.begin(), node.children.end());
                } else {
                    done.push_back(n);
                }
            }
            std::sort(done.begin(), done.end());
            return done;
        };
        CellCut cut{draw(levels.in), draw(levels.out), {}};
        for (const PlaceTree& t : levels.sets) {
            cut.sets.push_back(draw(t));
        }
        return cut;
    }

    // The middle of a body of the swarm: apart from the others, or each against the next and the lowest on the floor.
    Vec3 place_of(int k, bool touch) {
        const Vec3 i{static_cast<Real>(k & 3), static_cast<Real>(k >> 2 & 3), static_cast<Real>(k >> 4)};
        return touch ? Vec3{Real(0.3) + Real(0.16) * i.x, Real(0.06) + Real(0.12) * i.y, Real(0.2) + Real(0.14) * i.z}
                     : Vec3{Real(0.3) + Real(0.3) * i.x, Real(0.6) + Real(0.3) * i.y, Real(0.2) + Real(0.3) * i.z};
    }

    // The light on the in-entries of each cell. A table counted from few lines may let through more than 1 of what arrives; the
    // furnace then lays light below 0, and the waves are for light that is not (what they leave out is a share of what is there).
    // They are linear: what is above 0 and what is below are driven each by themselves.
    std::map<int, std::vector<Real>> driven_even(World& world, const gaze::Region& r, const Sources& laid, const GazeCounts& g) {
        std::map<int, std::vector<Real>> in;
        for (const Real sign : {Real(1), Real(-1)}) {
            Sources part = laid;
            bool any = false;
            const auto keep = [&](std::vector<Colour>* values) {
                for (Colour& c : *values) {
                    const Real x = std::max(sign * c.x, Real(0));
                    c = {x, x, x};
                    any = any || x > 0;
                }
            };
            for (auto& [cell, source] : part.laid) {
                keep(&source.in);
                keep(&source.out);
            }
            if (!any) {
                continue;
            }
            const Light light = drive(world, r, part, g);
            for (const int c : r.cells) {
                const CellLight on = light_on(world.asset(c), light, c);
                std::vector<Real>& sum = in[c];
                sum.resize(on.in.size());
                for (std::size_t i = 0; i < on.in.size(); ++i) {
                    sum[i] += sign * on.in[i].x;
                }
            }
        }
        return in;
    }

    void both_sides(int draw, Real share, bool touch) {
        std::vector<UnifiedCell> cells{board({-1, -0.2, -1}, {3, 0, 3}, {PLUS_Y}, 0), board({0, 3, 0}, {1.3, 3.2, 1.1}, {MINUS_Y}, 0.5),
                                       board({1.6, 2.6, 0}, {2.6, 2.8, 1}, {MINUS_Y}, 0.7)};
        for (int k = 0; k < 64; ++k) {
            const Vec3 at = place_of(k, touch);
            LambertFaces f;
            f.lit.fill(true);
            f.reflect = {0.6, 0.5, 0.4};
            cells.push_back(bolt_at(lambert_box({0.08, 0.06, 0.07}, 2, 2, f), at));
        }
        cells.push_back(EmptySpace({0, 0, 0}, 20).unified());
        const ScaleTree tree = add_nodes({2, 4, 8, 8, 4, 1024, 9}, &cells);
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& c : cells) {
            pointers.push_back(&c);
        }
        AssetStore store;
        World world(pointers, tree, PASSAGE, 1, store);
        std::uint64_t drawn = 0;
        const auto number = [&] { return keyed_uniform(17, static_cast<std::uint64_t>(draw), drawn++, 1); };
        const auto colour = [&] { return Colour{number(), number(), number()}; };
        std::vector<char> open(cells.size());
        for (std::size_t c = 0; c < cells.size(); ++c) {
            open[c] = tree.is_node(static_cast<int>(c)) && number() * 3 < static_cast<Real>(draw) ? 1 : 0;
        }
        open_above(tree, 0, &open);
        world.open(open);
        std::map<int, CellCut> cuts;
        int standing = 0, closed = 0;
        for (std::size_t c = 0; c < cells.size(); ++c) {
            const int cell = static_cast<int>(c);
            if (!world.stands(cell)) {
                continue;
            }
            ++standing;
            closed += tree.is_node(cell) ? 1 : 0;
            cuts[cell] = drawn_cut(levels_of(world.asset(cell)), share, number);
        }
        GazeCounts g = counts(5);
        g.price = 0;
        g.line_price = 0.1;
        const Asset& floor = world.asset(0);
        Measurement m;
        m.beams = 1;
        FirstEvent event;
        event.beam = 0;
        event.cell = 0;
        event.weight = 1;
        for (const int i : floor.face_in[PLUS_Y]) {
            event.row.push_back({{{SetKind::IN, 0}, i}, colour()});
        }
        m.events.push_back(event);
        const gaze::Region r = find_region_apart(world, m, g, &cuts);
        long by_lines = 0, by_field = 0, merged = 0;
        for (const auto& [in, relation] : r.relations) {
            by_lines += relation.by == Through::LINES ? 1 : 0;
            by_field += relation.by == Through::FIELD ? 1 : 0;
            merged += r.merged(in) ? 1 : 0;
        }
        Sources b;
        Colour asked{}, brought{};
        for (const int c : r.cells) {
            const Asset& a = world.asset(c);
            const CellDemand& w = r.demand.at(c);
            CellSource& laid = b.laid[c];
            for (std::size_t i = 0; i < w.in.size(); ++i) {
                laid.in.push_back(a.entries.in_measure[i] * colour());
                asked = asked + w.in[i] * laid.in.back();
            }
            for (std::size_t j = 0; j < w.out.size(); ++j) {
                laid.out.push_back(a.entries.out_measure[j] * colour());
                asked = asked + w.out[j] * laid.out.back();
            }
            laid.sets.resize(w.sets.size());
            for (std::size_t s = 0; s < w.sets.size(); ++s) {
                for (std::size_t k = 0; k < w.sets[s].size(); ++k) {
                    laid.sets[s].push_back(a.private_measure[s][k] * colour());
                    asked = asked + w.sets[s][k] * laid.sets[s].back();
                }
            }
        }
        const Light light = drive(world, r, b, g);
        const CellLight on_floor = light_on(world.asset(0), light, 0);
        for (const auto& [unknown, weight] : event.row) {
            brought = brought + weight * on_floor.in[static_cast<std::size_t>(unknown.index)];
        }
        std::printf("%sa drawn cut: %d cells stand, %d of them closed nodes, %zu in the solve; %zu rows, %ld of blocks, %ld by lines, "
                    "%ld in the field\n",
                    touch ? "bodies that touch, " : "", standing, closed, r.cells.size(), r.relations.size(), merged, by_lines, by_field);
        // (Both waves stop where what is still to come is under solve_stop of what is there.)
        const Real allowed = 10 * numerics().solve_stop;
        hold("  a random light: what the instrument reads, over what the demand says", brought.x / asked.x, 1, allowed);
        hold("  the same, the third channel", brought.z / asked.z, 1, allowed);
        if (share >= 1) {
            gaze::Region plain = r;
            plain.cuts.clear();
            const Light same = drive(world, plain, b, g);
            Real off = 0, most = 0;
            for (const auto& [c, l] : same.cells) {
                const CellLight by_blocks = light_on(world.asset(c), light, c);
                for (std::size_t j = 0; j < l.out.size(); ++j) {
                    off = std::max(off, std::abs(l.out[j].x - by_blocks.out[j].x));
                    most = std::max(most, l.out[j].x);
                }
            }
            hold("  every block divided: the largest difference from the operator by unknown", off / most, 0, allowed);
        }
        // The same rows in a furnace: every surface that stands, and the space beyond, sends radiance 1.
        // (What passes is taken in the field, as in the furnace below: a drawn line finds only on the mean what passes.)
        ApartTransport field;
        field.fixed = &cuts;
        field.asset = [&](int c) -> const Asset& { return world.asset(c); };
        field.look_out = [&](const std::vector<Looking>& asked_now, std::map<Port, Relation>*) {
            std::vector<std::vector<Relation>> found = look_out(world, asked_now, g, nullptr);
            for (std::vector<Relation>& face : found) {
                for (Relation& relation : face) {
                    relation.by = Through::FIELD;
                    relation.ends.clear();
                }
            }
            return found;
        };
        gaze::Region even = waves_apart(field, m, g);
        Sources ones;
        for (const int c : even.cells) {
            const Asset& a = world.asset(c);
            CellSource& laid = ones.laid[c];
            laid.in.resize(a.entries.in_measure.size());
            for (std::size_t j = 0; j < a.entries.out_measure.size(); ++j) {
                laid.out.push_back(a.entries.out_measure[j] * (Colour{1, 1, 1} - a.reflected_share[j] - a.passing_share[j] * Colour{1, 1, 1}));
            }
        }
        for (const auto& [in, relation] : even.relations) {
            // (On the entries of the block, as the sources of a frame lay it.)
            groups_of(even, in.cell, world.asset(in.cell).entries).over(in.entry, [&](int entry, Real share_of) {
                for (const SkySeen& seen : relation.sky) {
                    Colour& to = ones.laid[in.cell].in[static_cast<std::size_t>(entry)];
                    to = to + share_of * seen.measure * Colour{1, 1, 1};
                }
            });
        }
        const std::map<int, std::vector<Real>> full = driven_even(world, even, ones, g);
        Real away = 0;
        long held = 0;
        for (const int c : even.cells) {
            const std::vector<Real>& nu = world.asset(c).entries.in_measure;
            const std::vector<Real>& on = full.at(c);
            for (std::size_t i = 0; i < nu.size(); ++i) {
                // (An entry that nothing asks for takes no light of its block where the cell goes by unknown.)
                if (even.relation_of({c, static_cast<int>(i)}) != nullptr && even.demand.at(c).in[i].x > 0) {
                    away = std::max(away, std::abs(on[i] / nu[i] - 1));
                    ++held;
                }
            }
        }
        std::printf("  the furnace by blocks: %ld entries\n", held);
        hold("  the largest distance of an entry's radiance from 1", away, 0, numerics().gaze_row_excess + numerics().solve_stop);
    }

    // The furnace with nodes: every surface that stands, and the sky, sends radiance 1, a closed node what its table and its
    // passage leave of it; what passes is taken in the field, so that no line is drawn.
    void furnace_with_nodes(int draw, bool touch) {
        std::vector<UnifiedCell> cells{board({-1, -0.2, -1}, {3, 0, 3}, {PLUS_Y}, 0.5)};
        for (int k = 0; k < 64; ++k) {
            const Vec3 at = place_of(k, touch);
            LambertFaces f;
            f.lit.fill(true);
            f.reflect = {0.6, 0.6, 0.6};
            cells.push_back(bolt_at(lambert_box({0.08, 0.06, 0.07}, 2, 2, f), at));
        }
        cells.push_back(EmptySpace({0, 0, 0}, 20).add(ConstantEnvironment{{1, 1, 1}}).unified());
        const ScaleTree tree = add_nodes({2, 4, 8, 8, 4, 1024, 9}, &cells);
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& c : cells) {
            pointers.push_back(&c);
        }
        AssetStore store;
        World world(pointers, tree, PASSAGE, 1, store);
        std::vector<char> open(cells.size());
        for (std::size_t c = 0; c < cells.size(); ++c) {
            open[c] = tree.is_node(static_cast<int>(c)) && keyed_uniform(23, static_cast<std::uint64_t>(draw), c, 1) * 3 < static_cast<Real>(draw);
        }
        open_above(tree, 0, &open);
        world.open(open);
        const GazeCounts g = counts(3);
        gaze::Region r;
        Sources sources;
        int closed = 0;
        for (std::size_t n = 0; n < cells.size(); ++n) {
            const int c = static_cast<int>(n);
            if (!world.stands(c)) {
                continue;
            }
            closed += tree.is_node(c) ? 1 : 0;
            const Asset& a = world.asset(c);
            r.cells.push_back(c);
            r.joined[c] = 0;
            CellDemand& w = r.demand[c] = no_demand(a);
            std::fill(w.in.begin(), w.in.end(), Colour{1, 1, 1});
            for (std::size_t f = 0; f < a.face_in.size(); ++f) {
                std::vector<Port> in;
                for (const int i : a.face_in[f]) {
                    in.push_back({c, i});
                }
                for (Relation& found : look_seen(world, {c, static_cast<int>(f)}, in, g, nullptr)) {
                    found.by = Through::FIELD;
                    r.relations[found.in] = std::move(found);
                }
            }
            CellSource& laid = sources.laid[c];
            laid.in.resize(a.entries.in_measure.size());
            for (std::size_t j = 0; j < a.entries.out_measure.size(); ++j) {
                laid.out.push_back(a.entries.out_measure[j] * (Colour{1, 1, 1} - a.reflected_share[j] - a.passing_share[j] * Colour{1, 1, 1}));
            }
        }
        for (const auto& [in, relation] : r.relations) {
            for (const SkySeen& s : relation.sky) {
                Colour& to = sources.laid[in.cell].in[static_cast<std::size_t>(in.entry)];
                to = to + s.measure * Colour{1, 1, 1};
            }
        }
        const std::map<int, std::vector<Real>> light = driven_even(world, r, sources, g);
        Real off = 0;
        for (const int c : r.cells) {
            const std::vector<Real>& nu = world.asset(c).entries.in_measure;
            for (std::size_t i = 0; i < nu.size(); ++i) {
                off = std::max(off, std::abs(light.at(c)[i] / nu[i] - 1));
            }
        }
        std::printf("a furnace%s: %zu cells stand, %d of them closed nodes\n", touch ? ", bodies that touch" : "", r.cells.size(), closed);
        hold("  the largest distance of an entry's radiance from 1", off, 0, numerics().gaze_row_excess + numerics().solve_stop);
    }

    // The region by the rule itself: a node over the price is opened, the looks that ended on it go on, and what they see
    // has its measure still; what is over the price is told apart.
    void by_the_rule() {
        std::vector<UnifiedCell> cells{board({-1, -0.2, -1}, {3, 0, 3}, {PLUS_Y}, 0.5)};
        for (int k = 0; k < 512; ++k) {
            const Vec3 at{Real(0.3) + Real(0.2) * (k & 7), Real(0.6) + Real(0.2) * (k >> 3 & 7), Real(0.2) + Real(0.2) * (k >> 6)};
            LambertFaces f;
            f.lit.fill(true);
            f.reflect = {0.6, 0.5, 0.4};
            cells.push_back(bolt_at(lambert_box({0.05, 0.04, 0.06}, 2, 2, f), at));
        }
        cells.push_back(EmptySpace({0, 0, 0}, 20).unified());
        const ScaleTree tree = add_nodes({2, 4, 8, 8, 4, 1024, 9}, &cells);
        std::vector<const UnifiedCell*> pointers;
        for (const UnifiedCell& c : cells) {
            pointers.push_back(&c);
        }
        AssetStore store;
        long on = 0;
        for (const Real price : {Real(3), Real(0.3), Real(0.03)}) {
            World world(pointers, tree, PASSAGE, 1, store);
            std::vector<char> open(cells.size());
            open_above(tree, 0, &open);
            world.open(open);
            GazeCounts g = counts(5);
            g.price = price;
            g.pixel = PI;
            g.eye = {1, 9, 1};
            const Asset& floor = world.asset(0);
            Measurement m;
            m.beams = 1;
            FirstEvent event;
            event.beam = 0;
            event.cell = 0;
            event.weight = 1;
            for (const int i : floor.face_in[PLUS_Y]) {
                event.row.push_back({{{SetKind::IN, 0}, i}, Real(1) * Colour{1, 1, 1}});
            }
            m.events.push_back(event);
            const gaze::Region r = find_region(world, m, g);
            Real apart = 0;
            for (const auto& [in, relation] : r.relations) {
                const CellEntries& e = world.asset(in.cell).entries;
                Real nu = 0, sum = relation.lost;
                const auto group = r.first_of_group.find(in.cell);
                for (int i = 0; i < e.in_count(); ++i) {
                    const int first = group == r.first_of_group.end() ? -1 : group->second[static_cast<std::size_t>(i)];
                    nu += first == in.entry || (first < 0 && i == in.entry) ? e.in_measure[static_cast<std::size_t>(i)] : Real(0);
                }
                for (const Seen& seen : relation.seen) {
                    sum += seen.measure;
                    failures += world.stands(seen.out.cell) ? 0 : 1;
                }
                for (const SkySeen& seen : relation.sky) {
                    sum += seen.measure;
                }
                apart = std::max(apart, std::abs(sum / nu - 1));
            }
            on += r.looks.points_on;
            int standing = 0;
            for (std::size_t c = 0; c < cells.size(); ++c) {
                standing += world.stands(static_cast<int>(c)) ? 1 : 0;
            }
            std::printf("by the rule at the price %.3g: %d cells stand, %zu in the solve, %ld times rows were taken back, %ld looks, %ld points went on\n",
                        double(r.price), standing, r.cells.size(), r.taken_back, r.looks.looks, r.looks.points_on);
            hold("  what a row sees over its measure, the largest distance from 1", apart, 0, numerics().gaze_row_excess);
            // The same rows from the start, until the waves have settled: nothing is told apart on the way and nothing taken
            // back. What the region did not ask passes nothing on here either.
            std::map<int, CellCut> cuts;
            for (std::size_t c = 0; c < cells.size(); ++c) {
                const int cell = static_cast<int>(c);
                const auto at = r.cuts.find(cell);
                if (world.stands(cell)) {
                    cuts[cell] = at == r.cuts.end() ? whole(levels_of(world.asset(cell))) : at->second->cut;
                }
            }
            GazeCounts same = g;
            same.price = 0;
            ApartTransport again;
            again.fixed = &cuts;
            again.asset = [&](int c) -> const Asset& { return world.asset(c); };
            again.look_out = [&](const std::vector<Looking>& asked, std::map<Port, Relation>*) {
                std::vector<std::vector<Relation>> found(asked.size());
                for (std::size_t n = 0; n < asked.size(); ++n) {
                    for (const Port in : asked[n].in) {
                        const auto at = r.relations.find(in);
                        found[n].push_back(at == r.relations.end() ? Relation{} : at->second);
                        found[n].back().in = in;
                    }
                }
                return found;
            };
            const gaze::Region clean = waves_apart(again, m, same);
            Real gap = 0, most = 0;
            for (const auto& [c, w] : clean.demand) {
                const auto mine = r.demand.find(c);
                if (r.joined.count(c) == 0) {
                    continue;
                }
                const Asset& a = world.asset(c);
                for (const std::vector<int>& face : a.face_in) {
                    Real one = 0, other = 0;
                    for (const int i : face) {
                        const auto k = static_cast<std::size_t>(i);
                        one += a.entries.in_measure[k] * w.in[k].x;
                        other += a.entries.in_measure[k] * mine->second.in[k].x;
                    }
                    gap = std::max(gap, std::abs(one - other));
                    most = std::max(most, one);
                }
            }
            hold("  the demand of a face against theirs, the largest gap, over the largest", gap / most, 0,
                 r.rest / most + 10 * numerics().solve_stop);
        }
        hold("  points went on into nodes that opened", on > 0 ? 1 : 0, 1, 0);
    }

    // The board [0, 1]^2 under another of radiance 1 at the height h.
    void boards(Real h) {
        const truth::Corners above = truth::rectangle({0, h, 0}, {1, h, 1});
        Scene s({board({0, -0.2, 0}, {1, 0, 1}, {PLUS_Y}, 0), board({0, h, 0}, {1, h + Real(0.2), 1}, {MINUS_Y}, 0)},
                EmptySpace({0, 0, 0}, 20).unified());
        const CellEntries& e = s.entries(0);
        const FaceGeometry& face = s.cells[0].geometry.faces[PLUS_Y];
        std::vector<Real> exact(e.pieces.size());
        for (std::size_t p = 0; p < exact.size(); ++p) {
            if (e.pieces[p].face == PLUS_Y) {
                exact[p] = PI * e.pieces[p].area * truth::mean_over(e.pieces[p].polygons.front(), 4, [&](Vec2 st) {
                    const Real v = truth::view_share(s.cells[0].placement.to_world(face.point(st)), {0, 1, 0}, above);
                    return Colour{v, v, v};
                }).x;
            }
        }
        Sources sources;
        const Asset& lamp = s.world->asset(1);
        sources.laid[1].out.resize(lamp.entries.out_measure.size());
        for (const int j : lamp.face_out[MINUS_Y]) {
            const Real nu = lamp.entries.out_measure[static_cast<std::size_t>(j)];
            sources.laid[1].out[static_cast<std::size_t>(j)] = {nu, nu, nu};
        }
        for (int level = 0; level <= WHOLE; ++level) {
            const std::vector<int> group = grouped_pieces(e, PLUS_Y, level);
            std::map<int, Real> expected;
            for (std::size_t p = 0; p < group.size(); ++p) {
                if (group[p] >= 0) {
                    expected[group[p]] += exact[p];
                }
            }
            std::map<int, Real> sum, squares;
            Real uneven = 0;
            for (int k = 1; k <= RUNS; ++k) {
                gaze::Region r = s.all();
                s.ask(&r, {0, PLUS_Y}, level, counts(k));
                const Light light = drive(*s.world, r, sources, counts(k));
                std::map<int, Real> flux;
                std::map<std::pair<int, int>, Real> radiance;
                for (const int i : s.world->asset(0).face_in[PLUS_Y]) {
                    const EntryRef ref = e.in_ref[static_cast<std::size_t>(i)];
                    const int g = group[static_cast<std::size_t>(ref.piece)];
                    const Real x = light.cells.at(0).in[static_cast<std::size_t>(i)].x;
                    flux[g] += x;
                    const Real here = x / e.in_measure[static_cast<std::size_t>(i)];
                    const auto first = radiance.try_emplace({g, ref.square}, here).first;
                    uneven = std::max(uneven, std::abs(here - first->second));
                }
                for (const auto& [g, x] : flux) {
                    sum[g] += x;
                    squares[g] += x * x;
                }
            }
            Real worst = 0, all = 0, all_exact = 0, away = 0;
            for (const auto& [g, exactly] : expected) {
                const Real m = sum[g] / RUNS;
                const Real error = std::sqrt(std::max<Real>(0, squares[g] / RUNS - m * m) / (RUNS - 1));
                worst = std::max(worst, std::abs(m - exactly) / error);
                away = std::max(away, std::abs(m / exactly - 1));
                all += m;
                all_exact += exactly;
            }
            std::printf("boards at the distance %.2g, level %d: %zu groups, the whole %.6f of %.6f, a group at most %.2e away\n",
                        double(h), level, expected.size(), double(all), double(all_exact), double(away));
            hold("  the largest distance of a group from the closed form's mean, in standard errors", worst, 0, STANDARD_ERRORS);
            hold("  the largest difference of radiance inside a group", uneven, 0, numerics().check_two_level);
        }
    }

    // A lamp close over a board: what a face gets of it, by its entries' looks where it was not asked and by its blocks' own
    // where it was, is the closed form's; and it is even inside a block.
    void near_lamp() {
        const Vec3 lo{0.4, 0.3, 0.4}, hi{0.6, 0.4, 0.6};
        const Real radiance = 2;
        Scene s({board({0, -0.2, 0}, {1, 0, 1}, {PLUS_Y}, 0),
                 at(lamp(Real(0.5) * (hi - lo), N, K, MINUS_Y, {0, 0}, {1, 1}, {radiance, radiance, radiance}), lo, hi)},
                EmptySpace({0, 0, 0}, 20).unified());
        const truth::Corners above = truth::rectangle(lo, {hi.x, lo.y, hi.z});
        const CellEntries& e = s.entries(0);
        const FaceGeometry& face = s.cells[0].geometry.faces[PLUS_Y];
        Real exact = 0;
        for (const EntryPiece& p : e.pieces) {
            if (p.face == PLUS_Y) {
                exact += PI * radiance * p.area * truth::mean_over(p.polygons.front(), 4, [&](Vec2 st) {
                    const Real v = truth::view_share(s.cells[0].placement.to_world(face.point(st)), {0, 1, 0}, above);
                    return Colour{v, v, v};
                }).x;
            }
        }
        for (int level = -1; level <= WHOLE; ++level) {
            Real sum = 0, squares = 0, uneven = 0;
            for (int k = 1; k <= RUNS; ++k) {
                GazeCounts g = counts(k);
                g.lamp_share = 0.001;
                gaze::Region r = s.all();
                if (level >= 0) {
                    s.ask(&r, {0, PLUS_Y}, level, g);
                }
                const std::vector<Colour> in = entry_sources(*s.world, r, g, nullptr).laid.at(0).in;
                Real flux = 0;
                for (const int i : s.world->asset(0).face_in[PLUS_Y]) {
                    const auto n = static_cast<std::size_t>(i);
                    const auto first = static_cast<std::size_t>(r.row_of({0, i}).entry);
                    flux += in[n].x;
                    uneven = std::max(uneven, std::abs(in[n].x / e.in_measure[n] - in[first].x / e.in_measure[first]));
                }
                sum += flux;
                squares += flux * flux;
            }
            const Real mean = sum / RUNS, error = std::sqrt(std::max<Real>(0, squares / RUNS - mean * mean) / (RUNS - 1));
            std::printf("a near lamp, %s %d: %.6f of %.6f, one look's scatter %.2f %%\n", level < 0 ? "not asked" : "level", level,
                        double(mean), double(exact), double(100 * error * std::sqrt(Real(RUNS)) / exact));
            hold("  its light, off the closed form, in standard errors", std::abs(mean - exact) / error, 0, STANDARD_ERRORS);
            hold("  the largest difference of radiance inside a block", uneven, 0, numerics().check_two_level);
        }
    }

    // A block of private places that hardly any light reaches: what radiance 1 brings them has, as a number, no reciprocal,
    // and one of them gets nothing. A cell with a table by hand, whose dim places and whose bright one the instrument reads
    // with the weight 1: the waves end, and the demand on what arrives is what the bright one hands on.
    void dim_block() {
        constexpr int SIDE = 4, DIM = SIDE * SIDE;
        const Real faint = std::numeric_limits<Real>::min() / 1024;
        UnifiedCell cell;
        cell.geometry = box_geometry({1, 1, 1}, 2, 2);
        cell.rays.answer = [](const Line&, Receiver&) { return Answer{}; };
        cell.callbacks.express = [faint](const CellEntries& e) {
            FieldPart part;
            PrivateSet set{"by hand", 1 + DIM, 1};
            set.places.push_back({0, 1, 0, {0, -0.5, 0}, {1, 0, 0}, {0, 0, 1}, {0, 1, 0}, 0.2, 0.04});
            for (int k = 0; k < DIM; ++k) {
                const int u = k % SIDE, v = k / SIDE;
                PrivatePlace place{1 + k, 1, 1, {Real(0.2) * u, 0.5, Real(0.2) * v}, {1, 0, 0}, {0, 0, 1}, {0, 1, 0}, 0.2, 0.04};
                for (const auto& [du, dv] : {std::pair{-1, 0}, {1, 0}, {0, -1}, {0, 1}}) {
                    if (u + du >= 0 && u + du < SIDE && v + dv >= 0 && v + dv < SIDE) {
                        place.neighbours.push_back(1 + k + du + SIDE * dv);
                    }
                }
                set.places.push_back(place);
            }
            part.sets.push_back(set);
            const Colour white{1, 1, 1};
            Real all = 0;
            for (const Real nu : e.out_measure) {
                all += nu;
            }
            SparseBlock in, out;
            for (int i = 0; i < e.in_count(); ++i) {
                in.rows.push_back(0);
                in.cols.push_back(i);
                in.vals.push_back(white);
            }
            for (int k = 1; k < DIM; ++k) {
                in.rows.push_back(1 + k);
                in.cols.push_back(0);
                in.vals.push_back((faint / (e.in_measure[0] * DIM)) * white);
            }
            for (int j = 0; j < e.out_count(); ++j) {
                out.rows.push_back(j);
                out.cols.push_back(0);
                out.vals.push_back((e.out_measure[static_cast<std::size_t>(j)] / (2 * all)) * white);
            }
            const auto block = [](SetKind from, SetKind to, const SparseBlock& t) {
                Block of;
                of.from = {from, 0};
                of.to = {to, 0};
                of.payload = t;
                return of;
            };
            part.blocks = {block(SetKind::IN, SetKind::PRIVATE, in), block(SetKind::PRIVATE, SetKind::OUT, out)};
            return part;
        };
        std::vector<UnifiedCell> cells{cell};
        Scene s(std::move(cells), EmptySpace({0, 0, 0}, 20).unified());
        const Asset& asset = s.world->asset(0);
        GazeCounts g = counts(1);
        g.price = 1e6;
        g.pixel = PI;
        g.eye = {0, 9, 0};
        Measurement m;
        m.beams = 1;
        FirstEvent event;
        event.beam = 0;
        event.cell = 0;
        event.weight = 1;
        for (int k = 0; k <= DIM; ++k) {
            event.row.push_back({{{SetKind::PRIVATE, 0}, k}, Real(1) * Colour{1, 1, 1}});
        }
        m.events.push_back(event);
        Real most = 0;
        for (const Colour& c : asset.private_measure.at(0)) {
            most = std::max(most, &c == &asset.private_measure[0][0] ? Real(0) : c.x);
        }
        std::printf("a block that hardly any light reaches: %.3g at most in a place\n", double(most));
        hold("  it gets some light, whose reciprocal is no number", most > 0 && !std::isfinite(1 / most) ? 1 : 0, 1, 0);
        constexpr Real NONE = std::numeric_limits<Real>::infinity();
        Real off = NONE;
        try {
            const gaze::Region r = find_region_apart(*s.world, m, g, nullptr);
            off = 0;
            for (const Colour& w : r.demand.at(0).in) {
                off = std::isfinite(w.x) ? std::max(off, std::abs(w.x - 1)) : NONE;
            }
        } catch (const std::runtime_error& e) {
            std::printf("  %s\n", e.what());
        }
        hold("  the demand on what arrives, its largest distance from 1", off, 0, numerics().check_two_level);
    }

}  // namespace

int main() {
    one_pass();
    const auto mixed = [](Face f) { return (f.cell + 2 * f.face) % (WHOLE + 1); };
    for (const Real albedo : {Real(0), Real(0.5)}) {
        const std::string of = albedo > 0 ? "a furnace that reflects half" : "a black furnace";
        furnace(of + ", nothing merged", albedo, [](Face) { return 0; });
        furnace(of + ", every face whole", albedo, [](Face) { return WHOLE; });
        furnace(of + ", mixed levels", albedo, mixed);
    }
    for (const int draw : {0, 1, 2, 3}) {
        for (const bool touch : {false, true}) {
            both_sides(draw, 0.6, touch);
            furnace_with_nodes(draw, touch);
        }
    }
    both_sides(2, 1, false);
    both_sides(2, 0, true);
    by_the_rule();
    boards(0.25);
    boards(1);
    near_lamp();
    dim_block();
    std::printf("%d failed\n", failures);
    return failures == 0 ? 0 : 1;
}
