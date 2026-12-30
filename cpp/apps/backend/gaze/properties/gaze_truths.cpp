// Property: the light on cells made by hand against closed forms and hand calculations (docs/gaze.md 9, item 1).
// The situations and the calculation of each stand in ../truth_cases.hpp: two facing cells with a lamp (1.25 and .5),
// closed rooms where every surface sends e / (1 - rho), a room lit through an opening, a lamp in a mirror, a glass
// ball under a lamp, a spot light, a lamp alone, a chain of rooms, a bright closed room next door.
// For each case the truth itself is first held against the path tracer through the cells (carry_render: lines alone,
// no entry), pixel by pixel at the points the camera's lines meet; then a solve is held against the truth, piece by
// piece: the mean radiance that leaves the piece against the mean of the closed form over it.
// Usage: gaze_truths CASE[,CASE...]|all [key=value ...]
//   solve    full | gaze | none: the solve held against the truth
//   n, K     the cells' counts, n a list: the pieces are refined and the difference must fall
//   lp, ld   the full solve's lines a side of a piece and of a direction square; tc its table's tolerance;
//            lamp the lines of its lamp end (0: its own rule)
//   rooms    the panes of the chains; ball: the directions a side of the glass ball's calculation
//   samples, width, height   the path tracer's; samples 0: not run; trace: its stream
//   faces    1: a line for every known face, besides the one for the case
//   legal    1: legal() on every cell first
//   price (a list), held (a list, from the first price), line_price, source_price, beam, beam_side, look,
//   lamp_share, tries, branch, waves, stream
//            the gaze's counts (docs/gaze.md 3 to 7); one store of assets is kept over the prices
// Nothing is judged here: the lines are read as numbers.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

#include "../../../common/arguments.hpp"
#include "../../../common/entry.hpp"
#include "../both_solves.hpp"
#include "../solve_keys.hpp"
#include "../truth_cases.hpp"
#include "bolt/backend/carry/walk.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/handmade/box.hpp"
#include "bolt/unified/legal.hpp"
#include "bolt/unified/locate.hpp"

using namespace bolt;
using namespace bolt::truth;

namespace {

    std::vector<std::string> split(const std::string& list) {
        std::vector<std::string> out(1);
        for (const char c : list) {
            if (c == ',') {
                out.emplace_back();
            } else {
                out.back() += c;
            }
        }
        return out;
    }

    Real worst_channel(Colour c) {
        return std::max({std::fabs(c.x), std::fabs(c.y), std::fabs(c.z)});
    }
    // A difference as a share of b, channel by channel; nothing on both sides is no difference.
    Colour share_of(Colour a, Colour b) {
        const auto one = [](Real x, Real y) { return y != 0.0 ? x / y : x == 0.0 ? Real(0.0) : Real(1.0); };
        return {one(a.x, b.x), one(a.y, b.y), one(a.z, b.z)};
    }

    void check_legal(const TruthCase& c) {
        for (std::size_t i = 0; i < c.cells.size(); ++i) {
            if (!c.cells[i].geometry.has_region()) {
                continue;
            }
            const CellEntries entries = box_entries(c.cells[i].geometry);
            LegalOptions options;
            options.build = {4, 4, 64, 17};
            options.standard_errors = 6.0;
            UnifiedCell cell = c.cells[i];
            if (cell.callbacks.express) {
                cell.field = cell.callbacks.express(entries);
            }
            if (cell.callbacks.express_source) {
                cell.source.field = cell.callbacks.express_source(entries);
                options.source_lines = 200000;
            }
            const LegalReport report = legal(cell, entries, options);
            for (const LegalRow& r : report.rows) {
                if (!r.ok) {
                    std::printf("  legal: %s: %s FAILS worst %.3g bound %.3g (%s)\n", c.names[i].c_str(),
                                r.name.c_str(), static_cast<double>(r.worst), static_cast<double>(r.bound),
                                r.note.c_str());
                }
            }
        }
        std::printf("  legal: %zu cells asked\n", c.cells.size());
    }

    // The truth against the path tracer through the cells, over the pixels whose line first meets a known face.
    void against_path_tracer(const TruthCase& c, const Carrier& carrier, int samples, int stream,
                             const SolveCounts& k) {
        WalkOptions walk;
        walk.max_events = k.events;
        walk.max_steps = k.steps;
        walk.stream = static_cast<std::uint64_t>(stream);
        const CarryPicture p = carry_render(carrier, c.camera, samples, walk);
        struct Tally {
            std::array<bool, 3> channels{};
            long pixels = 0;
            Colour got{}, want{}, variance{};
            Real chi = 0.0, worst = 0.0;
        };
        std::map<std::string, Tally> by_face;
        long other = 0;
        for (int j = 0; j < p.height; ++j) {
            for (int i = 0; i < p.width; ++i) {
                CarrierHit h;
                const KnownFace* face = nullptr;
                if (carrier.first_region(c.camera.position, c.camera.direction(i, j), -1, 0, &h)) {
                    for (const KnownFace& f : c.known) {
                        face = f.cell == h.cell && f.face == h.face && f.holds(h.point) ? &f : face;
                    }
                }
                if (face == nullptr) {
                    ++other;
                    continue;
                }
                const std::size_t q = static_cast<std::size_t>(3 * (j * p.width + i));
                const Colour got{p.mean[q], p.mean[q + 1], p.mean[q + 2]};
                const Colour se{p.error[q], p.error[q + 1], p.error[q + 2]};
                const Colour want = face->leaving(h.point);
                Tally& t = by_face[face->name];
                const Real held = static_cast<Real>(std::count(face->channels.begin(), face->channels.end(), true));
                t.channels = face->channels;
                t.pixels += 1;
                t.got = t.got + got;
                t.want = t.want + want;
                t.variance = t.variance + se * se;
                for (int ch = 0; ch < 3; ++ch) {
                    if (!face->channels[static_cast<std::size_t>(ch)]) {
                        continue;
                    }
                    const Real d = std::fabs(got[ch] - want[ch]);
                    if (se[ch] > 0.0) {
                        t.chi += d * d / (se[ch] * se[ch]) / held;
                    }
                    t.worst = std::max(t.worst, want[ch] > 0.0 ? d / want[ch] : d);
                }
            }
        }
        for (const auto& [name, t] : by_face) {
            const Real n = static_cast<Real>(t.pixels);
            std::printf("  path tracer | %-20s %6ld pixels | mean", name.c_str(), t.pixels);
            for (int ch = 0; ch < 3; ++ch) {
                if (!t.channels[static_cast<std::size_t>(ch)]) {
                    std::printf(" (a channel left out)");
                    continue;
                }
                const Real se = std::sqrt(t.variance[ch]);
                const Real d = t.got[ch] - t.want[ch];
                std::printf(" %.5f (truth %.5f, %+.2f se of %.1e)", static_cast<double>(t.got[ch] / n),
                            static_cast<double>(t.want[ch] / n), static_cast<double>(se > 0.0 ? d / se : 0.0),
                            static_cast<double>(se / n));
            }
            std::printf(" | mean square in se %.3f | worst pixel %.2e\n", static_cast<double>(t.chi / n),
                        static_cast<double>(t.worst));
        }
        std::printf("  path tracer | %ld pixels on nothing known\n", other);
    }

    // One line a face with `faces`, and one for the case.
    void against_solve(const TruthCase& c, Solved& s, const std::string& label, bool faces) {
        Real lowest = 0.0, highest = 0.0, all_square = 0.0, all_area = 0.0, all_worst = 0.0, all_own = 0.0;
        std::string all_place = "-";
        int answered = 0, unwanted = 0;
        for (const KnownFace& f : c.known) {
            if (!s.known(f.cell)) {
                std::printf("  %s | %-20s not in the solve\n", label.c_str(), f.name.c_str());
                continue;
            }
            const CellEntries& e = s.entries(f.cell);
            const UnifiedCell& cell = s.carrier().cell(f.cell);
            const FaceGeometry& g = cell.geometry.faces[static_cast<std::size_t>(f.face)];
            // A channel the calculation does not hold for is 0 on both sides.
            const auto known_part = [&](Colour v) {
                return Colour{f.channels[0] ? v.x : Real(0.0), f.channels[1] ? v.y : Real(0.0),
                              f.channels[2] ? v.z : Real(0.0)};
            };
            const auto at = [&](Vec2 st) { return known_part(f.leaving(cell.placement.to_world(g.point(st)))); };
            const auto middle_of = [&](const EntryPiece& piece) {
                Vec2 middle{};
                for (const Vec2 v : piece.polygons.front()) {
                    middle = middle + (1.0 / static_cast<Real>(piece.polygons.front().size())) * v;
                }
                return cell.placement.to_world(g.point(middle));
            };
            std::vector<std::size_t> pieces;
            for (std::size_t p = 0; p < e.pieces.size(); ++p) {
                if (e.pieces[p].face == f.face && f.holds(middle_of(e.pieces[p]))) {
                    if (s.wanted(f.cell, static_cast<int>(p))) {
                        pieces.push_back(p);
                    } else {
                        ++unwanted;
                    }
                }
            }
            if (pieces.empty()) {
                continue;
            }
            std::vector<Colour> want(pieces.size()), coarse(pieces.size());
#pragma omp parallel for schedule(dynamic, 1)
            for (std::size_t q = 0; q < pieces.size(); ++q) {
                const EntryPiece& piece = e.pieces[pieces[q]];
                Real whole = 0.0;
                for (const Polygon& poly : piece.polygons) {
                    const Real w = area(poly);
                    want[q] = want[q] + w * mean_over(poly, c.mean_levels, at);
                    coarse[q] = coarse[q] + w * mean_over(poly, c.mean_levels - 1, at);
                    whole += w;
                }
                coarse[q] = (1.0 / whole) * coarse[q];
                want[q] = (4.0 / (3.0 * whole)) * want[q] - (1.0 / 3.0) * coarse[q];
            }
            Colour got_mean{}, want_mean{};
            Real total = 0.0, square = 0.0, worst = 0.0, entry_worst = 0.0, own = 0.0;
            Vec3 place{};
            for (std::size_t q = 0; q < pieces.size(); ++q) {
                const EntryPiece& piece = e.pieces[pieces[q]];
                want_mean = want_mean + piece.area * want[q];
                total += piece.area;
            }
            want_mean = (1.0 / total) * want_mean;
            for (std::size_t q = 0; q < pieces.size(); ++q) {
                const EntryPiece& piece = e.pieces[pieces[q]];
                const EntryGroup out = e.out_group[pieces[q]];
                Colour got{};
                for (int k = 0; k < out.count; ++k) {
                    const Colour one = known_part(s.leaving(f.cell, out.first + k));
                    got = got + (1.0 / out.count) * one;
                    entry_worst = std::max(entry_worst, worst_channel(share_of(one - want[q], want_mean)));
                }
                got_mean = got_mean + (piece.area / total) * got;
                const Real d = worst_channel(share_of(got - want[q], want_mean));
                square += piece.area / total * d * d;
                own = std::max(own, worst_channel(share_of(want[q] - coarse[q], want_mean)));
                if (d > worst) {
                    worst = d;
                    place = middle_of(piece);
                }
            }
            const Colour r = share_of(got_mean - want_mean, want_mean);
            lowest = std::min({answered == 0 ? r.x : lowest, r.x, r.y, r.z});
            highest = std::max({answered == 0 ? r.x : highest, r.x, r.y, r.z});
            ++answered;
            all_square += total * square;
            all_area += total;
            all_own = std::max(all_own, own);
            if (worst > all_worst) {
                char text[96];
                std::snprintf(text, sizeof text, "%s (%.2f %.2f %.2f)", f.name.c_str(), static_cast<double>(place.x),
                              static_cast<double>(place.y), static_cast<double>(place.z));
                all_worst = worst;
                all_place = text;
            }
            if (!faces) {
                continue;
            }
            std::printf("  %s | %-20s %4zu pieces | mean %.6f %.6f %.6f truth %.6f %.6f %.6f | ratio - 1 %+.2e %+.2e "
                        "%+.2e | pieces rms %.2e worst %.2e at (%.2f %.2f %.2f) | entries worst %.2e | the truth's own "
                        "mean %.1e\n",
                        label.c_str(), f.name.c_str(), pieces.size(), static_cast<double>(got_mean.x),
                        static_cast<double>(got_mean.y), static_cast<double>(got_mean.z),
                        static_cast<double>(want_mean.x), static_cast<double>(want_mean.y),
                        static_cast<double>(want_mean.z), static_cast<double>(r.x), static_cast<double>(r.y),
                        static_cast<double>(r.z), static_cast<double>(std::sqrt(square)), static_cast<double>(worst),
                        static_cast<double>(place.x), static_cast<double>(place.y), static_cast<double>(place.z),
                        static_cast<double>(entry_worst), static_cast<double>(own));
        }
        if (answered > 0) {
            std::printf(
                "  %s | %d of %zu faces | faces' mean over the truth - 1: %+.2e to %+.2e | pieces rms %.2e, worst "
                "%.2e on %s | the truth's own mean %.1e | pieces without demand, left out: %d\n",
                label.c_str(), answered, c.known.size(), static_cast<double>(lowest), static_cast<double>(highest),
                static_cast<double>(std::sqrt(all_square / all_area)), static_cast<double>(all_worst),
                all_place.c_str(), static_cast<double>(all_own), unwanted);
        }
    }

    // What the camera's pixels read on the known faces, each the mean light of the piece it falls on, beside the mean
    // of the closed form over that piece: summed over the pixels and the channels the calculation holds for.
    struct Seen {
        Real found = 0.0, truth = 0.0;
        long values = 0;  // pixels times channels
    };
    Seen seen_by_pixels(const TruthCase& c, Solved& s) {
        std::map<int, EntryLocator> locators;
        std::map<std::pair<int, int>, std::pair<Colour, Colour>> light;  // found, truth
        Seen sum;
        for (int j = 0; j < c.camera.height; ++j) {
            for (int i = 0; i < c.camera.width; ++i) {
                CarrierHit h;
                const Vec3 d = c.camera.direction(i, j);
                if (!s.carrier().first_region(c.camera.position, d, -1, 0, &h)) {
                    continue;
                }
                const auto face = std::find_if(c.known.begin(), c.known.end(), [&](const KnownFace& f) {
                    return f.cell == h.cell && f.face == h.face && f.holds(h.point);
                });
                if (face == c.known.end()) {
                    continue;
                }
                Colour want = face->leaving(h.point), got{};
                if (s.known(h.cell)) {
                    const CellEntries& e = s.entries(h.cell);
                    const UnifiedCell& cell = s.carrier().cell(h.cell);
                    const EntryLocator& at = locators.try_emplace(h.cell, cell.geometry, e).first->second;
                    const int in = at.find(h.face, h.st, cell.placement.to_local_direction(d));
                    if (in >= 0) {
                        const int piece = e.in_ref[static_cast<std::size_t>(in)].piece;
                        const auto [place, fresh] = light.try_emplace({h.cell, piece});
                        if (fresh) {
                            const EntryGroup out = e.out_group[static_cast<std::size_t>(piece)];
                            for (int k = 0; k < out.count; ++k) {
                                place->second.first =
                                    place->second.first + (1.0 / out.count) * s.leaving(h.cell, out.first + k);
                            }
                            const FaceGeometry& g = cell.geometry.faces[static_cast<std::size_t>(h.face)];
                            const EntryPiece& p = e.pieces[static_cast<std::size_t>(piece)];
                            for (const Polygon& poly : p.polygons) {
                                place->second.second =
                                    place->second.second +
                                    (area(poly) / area(p.polygons)) * mean_over(poly, c.mean_levels, [&](Vec2 st) {
                                        return face->leaving(cell.placement.to_world(g.point(st)));
                                    });
                            }
                        }
                        got = place->second.first;
                        want = place->second.second;
                    }
                }
                for (int ch = 0; ch < 3; ++ch) {
                    if (face->channels[static_cast<std::size_t>(ch)]) {
                        sum.found += got[ch];
                        ++sum.values;
                        sum.truth += want[ch];
                    }
                }
            }
        }
        return sum;
    }

    // The pixels that fall on a known face where the solve holds no light: on a cell not in the solve (the read marks
    // those), and on a piece without demand of a cell that is (the read has nothing to tell it by).
    void against_pixels(const TruthCase& c, Solved& s) {
        long all = 0, no_cell = 0, no_demand = 0;
        std::map<std::pair<int, int>, long> pieces;
        for (int j = 0; j < c.camera.height; ++j) {
            for (int i = 0; i < c.camera.width; ++i) {
                CarrierHit h;
                if (!s.carrier().first_region(c.camera.position, c.camera.direction(i, j), -1, 0, &h)) {
                    continue;
                }
                const bool known = std::any_of(c.known.begin(), c.known.end(), [&](const KnownFace& f) {
                    return f.cell == h.cell && f.face == h.face && f.holds(h.point);
                });
                if (!known) {
                    continue;
                }
                ++all;
                if (!s.known(h.cell)) {
                    ++no_cell;
                    continue;
                }
                const CellEntries& e = s.entries(h.cell);
                const UnifiedCell& cell = s.carrier().cell(h.cell);
                const int in = EntryLocator(cell.geometry, e)
                                   .find(h.face, h.st, cell.placement.to_local_direction(c.camera.direction(i, j)));
                const int piece = in < 0 ? -1 : e.in_ref[static_cast<std::size_t>(in)].piece;
                if (piece < 0 || !s.wanted(h.cell, piece)) {
                    ++no_demand;
                    ++pieces[{h.cell, piece}];
                }
            }
        }
        std::printf(
            "  pixels: %ld of %d x %d on known faces; on a cell not in the solve %ld; on a piece without demand of "
            "a cell that is in it %ld (%zu pieces)\n",
            all, c.camera.width, c.camera.height, no_cell, no_demand, pieces.size());
    }

    // A panel inside a cell: the flux on the cell's private unknowns over pi times its area.
    void against_panel(const TruthCase& c, Solved& s, const std::string& what) {
        if (!s.known(c.panel.cell)) {
            std::printf("  %s | the panel's cell is not in the solve\n", what.c_str());
            return;
        }
        const Colour flux = s.on_private(c.panel.cell);
        const Colour mean = (1.0 / (PI * c.panel.area)) * flux, want = c.panel.leaving;
        const Real off[3] = {mean.x / want.x - Real(1.0), mean.y / want.y - Real(1.0), mean.z / want.z - Real(1.0)};
        std::printf("  %s | the panel inside its cell | faces' mean over the truth - 1: %+.2e to %+.2e\n", what.c_str(),
                    static_cast<double>(*std::min_element(off, off + 3)),
                    static_cast<double>(*std::max_element(off, off + 3)));
    }

    // Which cells and faces the price let in, and for a chain what the document's own sums say.
    void print_region(const TruthCase& c, GazeSolved& s, Real price) {
        const gaze::Region& region = s.frame().region;
        std::printf("  region at price %g, ended at %g: %d beams, held %.4g of %.4g, %zu cells in the solve:",
                    static_cast<double>(price), static_cast<double>(region.price), s.frame().measurement.beams,
                    static_cast<double>(region.held), static_cast<double>(region.reads), region.cells.size());
        for (const int cell : region.cells) {
            std::printf(" [%s]", c.names[static_cast<std::size_t>(cell)].c_str());
        }
        std::printf("\n  asked:");
        for (const gaze::Face& f : region.asked) {
            std::printf(" [%s %d]", c.names[static_cast<std::size_t>(f.cell)].c_str(), f.face);
        }
        std::printf("\n");
        for (const auto& [f, d] : region.stopped) {
            std::printf("  stopped: %s face %d, D %.6g\n", c.names[static_cast<std::size_t>(f.cell)].c_str(), f.face,
                        static_cast<double>(d));
        }
        if (!c.chain.empty()) {
            const ChainAnswer a =
                chain_answer(c.chain, c.straight, static_cast<Real>(s.frame().measurement.beams), region.price);
            int joined = 0;
            for (const int cell : region.cells) {
                joined += static_cast<std::size_t>(cell) < c.chain.size() ? 1 : 0;
            }
            std::printf("  the chain by the document's sums: %d panes in the solve (found %d)\n", a.joined, joined);
            for (int k = 0; k < std::min(a.joined, joined); ++k) {
                const std::size_t p = static_cast<std::size_t>(k);
                int no_front = 0, no_back = 0;
                const Colour front = mean_leaving(s, k, PLUS_Z, &no_front);
                const Colour back = mean_leaving(s, k, MINUS_Z, &no_back);
                std::printf(
                    "  pane %d: asked front %d (%d), back %d (%d); sends %.6f %.6f %.6f by the sums, %.6f %.6f "
                    "%.6f found; to the back %.6f %.6f %.6f, %.6f %.6f %.6f; pieces without demand, left out: %d, %d\n",
                    k, a.front_asked[p], static_cast<int>(region.asked.count({k, PLUS_Z})), a.back_asked[p],
                    static_cast<int>(region.asked.count({k, MINUS_Z})), static_cast<double>(a.front[p].x),
                    static_cast<double>(a.front[p].y), static_cast<double>(a.front[p].z), static_cast<double>(front.x),
                    static_cast<double>(front.y), static_cast<double>(front.z), static_cast<double>(a.back[p].x),
                    static_cast<double>(a.back[p].y), static_cast<double>(a.back[p].z), static_cast<double>(back.x),
                    static_cast<double>(back.y), static_cast<double>(back.z), no_front, no_back);
            }
        }
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    bolt::setup::Arguments taken;
    if (!bolt::setup::take_arguments(
            argc, argv,
            {"CASE[,CASE...]|all [key=value ...]", 1, solve_key_names({"ball", "samples", "trace", "legal", "faces"})},
            &taken)) {
        return 2;
    }
    std::vector<std::string> cases =
        taken.positional.empty() || taken.positional[0] == "all" ? case_names() : split(taken.positional[0]);
    const SolveKeys keys(taken.keys);
    const auto text = [&](const char* key, const char* fallback) { return keys.text(key, fallback); };
    const auto count = [&](const char* key, const char* fallback) { return keys.count(key, fallback); };
    const std::string solve = text("solve", "full");
    const bool faces = count("faces", "0") != 0;
    const SolveCounts k = keys.full();
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    for (const std::string& name : cases) {
        bool first = true;
        for (const std::string& n : split(text("n", "4,8"))) {
            const CaseCounts counts = keys.cells(std::atoi(n.c_str()));
            TruthCase c = make_case(name, counts, count("rooms", "5"));
            c.camera.width = count("width", "48");
            c.camera.height = count("height", "32");
            std::printf("%s, n %d K %d: %s\n", c.name.c_str(), counts.n, counts.K, c.calculation.c_str());
            if (first && count("legal", "0") != 0) {
                check_legal(c);
            }
            if (first && count("samples", "256") > 0) {
                std::vector<UnifiedCell> traced = c.cells;
                std::vector<const UnifiedCell*> pointers;
                for (UnifiedCell& cell : traced) {
                    if (c.by_lines) {
                        cell.rays.kernel = nullptr;
                        cell.rays.kernels = nullptr;
                        cell.rays.by_cosine = nullptr;
                    }
                    pointers.push_back(&cell);
                }
                against_path_tracer(c, Carrier(pointers), count("samples", "256"), count("trace", "7"), k);
            }
            first = false;
            if (solve == "full") {
                FullSolved s(c.cells, k);
                std::printf("  full solve, by its entries alone (event_share 0 and every share in the field: not what "
                            "read_scene "
                            "gives with its lines by need): %s\n",
                            s.summary().c_str());
                if (c.panel.cell >= 0) {
                    against_panel(c, s, "full");
                } else {
                    against_solve(c, s, "full", faces);
                }
            } else if (solve == "gaze") {
                gaze::AssetStore store;
                // The solves asked for: a price alone, or a budget (held, a list) from the first price, after the solve
                // at price 0 that the budgets are held against.
                std::vector<gaze::GazeCounts> asked;
                Real whole = 0.0, brightest = 0.0;
                for (const std::string& price : split(text("price", "0"))) {
                    asked.push_back(keys.gaze(parse_real(price.c_str(), nullptr)));
                }
                if (taken.keys.count("held")) {
                    gaze::GazeCounts from = asked.front();
                    asked.assign(1, from);
                    asked.front().price = 0.0;
                    for (const std::string& held : split(taken.keys["held"])) {
                        from.held_most = parse_real(held.c_str(), nullptr);
                        asked.push_back(from);
                    }
                }
                for (const gaze::GazeCounts& g : asked) {
                    char price[32];
                    std::snprintf(price, sizeof price, "%.3g", static_cast<double>(g.price));
                    GazeSolved s(make_case(name, counts, count("rooms", "5")).cells, c.camera, k.passage, k.cut_side, g,
                                 store);
                    std::printf("%s\n", s.summary().c_str());
                    print_region(c, s, g.price);
                    against_pixels(c, s);
                    if (taken.keys.count("held")) {
                        // The budget (docs/gaze.md 6): what is held at the end against the light that is missing.
                        const Seen seen = seen_by_pixels(c, s);
                        const gaze::Region& region = s.frame().region;
                        if (whole == 0.0 && g.price == 0.0) {
                            whole = seen.found;
                            const LightDump all = dump_of(s);
                            for (const Colour& v : all.leaving) {
                                brightest = std::max({brightest, v.x, v.y, v.z});
                            }
                        }
                        std::printf(
                            "  budget | held_most %.3g, price from %.4g to %.4g | H / B %.4g | light missing %+.4g of "
                            "the closed form",
                            static_cast<double>(g.held_most), static_cast<double>(g.price),
                            static_cast<double>(region.price), static_cast<double>(region.held / region.reads),
                            static_cast<double>(1.0 - seen.found / seen.truth));
                        if (whole > 0.0) {
                            // Section 6: what is missing of the measurement is at most H times the brightest light.
                            const Real mean = whole / static_cast<Real>(seen.values);
                            std::printf(", %+.4g of the solve at price 0, at most %.4g by H and the brightest light",
                                        static_cast<double>(1.0 - seen.found / whole),
                                        static_cast<double>(region.held * brightest /
                                                            (mean * static_cast<Real>(s.frame().measurement.beams))));
                        }
                        std::printf(" | %zu cells, %zu faces asked, %ld looks\n", region.cells.size(),
                                    region.asked.size(), region.looks.looks);
                    }
                    if (c.panel.cell >= 0) {
                        against_panel(c, s, std::string("gaze ") + price);
                    } else {
                        TruthCase as_it_is = c;
                        for (KnownFace& f : as_it_is.known) {
                            f.leaving = s.frame().region.asked.empty() && f.held ? f.held : f.leaving;
                        }
                        against_solve(as_it_is, s, std::string("gaze ") + price, faces);
                    }
                }
            } else if (solve != "none") {
                throw std::invalid_argument("solve is full, gaze or none");
            }
        }
    }
    return 0;
}

int main(int argc, char** argv) {
    return bolt::setup::run_program(program_main, argc, argv);
}
