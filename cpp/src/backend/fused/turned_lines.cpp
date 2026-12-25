#include "bolt/backend/fused/turned_lines.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <limits>
#include <queue>
#include <stdexcept>
#include <utility>

#include "bolt/backend/lamp/turning_sheets.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::fused {

    namespace {

        // The tiles along a cell by which it is asked how a lamp's light is moved and spread by it.
        constexpr int PILOT = 4;
        // Where the light is not even the sheets of a pair are divided until a cell is so many tiles across and down as
        // there are times this many specks that the pair would leave in the picture.
        constexpr Real SPECKS = 9;
        // The light of a lobe is wide: a tile of it stands for as many times what one by a sharp turn does.
        constexpr Real WIDE = 4;
        // A lamp that sends toward a cell less than this share of one of the lines asked for there is not tried: what
        // bounds the pairs in a world of many lamps.
        constexpr Real FAINT = Real(1e-6);
        // Through glass a lamp is seen at one place by so many ways that count (what is allowed for before the pilots).
        constexpr Real WAYS = 4;
        constexpr std::uint64_t KEY_PILOT = 0x70696c6f74ULL, KEY_LOBE = 0x6c6f6265ULL, KEY_BARE = 0x62617265ULL;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        // An emitting piece of a lamp toward a cell that turns light: what of its pilot came on by sharp turns, and the
        // lines that stand for it.
        struct Piece {
            std::size_t number = 0;
            Real sends = 0, landed = 0, lines = 0;
            // The sheets of its pilot.
            std::size_t first = 0, last = 0;
            // It is a source without extent, `number` its pencil.
            bool bare = false;
        };
        // A lamp and a cell that turns its light, the way SHARP or the way ONE_LOBE; of a cell's sources without extent
        // (`bare`) the latter alone.
        struct Pair {
            int lamp = -1, turning = -1;
            front::Way way = front::Way::SHARP;
            // What it sends there with nothing in the way; and both sums of its pieces.
            Real sends = 0, landed = 0, lines = 0;
            // How many specks the lines of the picture's events would leave by it.
            Real found = 0;
            std::vector<Piece> pieces;
            bool bare = false;
        };

        // The sheets of a piece over the pair's cell, for points x points points of it.
        void add_piece(const Carrier& carrier, const Pair& pair, const Piece& piece, int points, int side,
                       std::uint64_t stream, std::vector<UnfoundSheet>* out) {
            if (piece.bare) {
                add_bare_sheets(carrier, pair.lamp, piece.number, pair.turning, points * points, side, stream, out);
            } else {
                add_lamp_sheets(carrier, pair.lamp, piece.number, pair.turning, points, side, stream, out);
            }
        }

        // The cells with sources without extent, and their pencils.
        std::vector<std::pair<int, std::vector<std::size_t>>> bare_sources(const Carrier& carrier) {
            std::vector<std::pair<int, std::vector<std::size_t>>> out;
            for (int c = 0; c < carrier.count(); ++c) {
                std::vector<std::size_t> pencils = pencils_without_extent(carrier.cell(c));
                if (!pencils.empty()) {
                    out.push_back({c, std::move(pencils)});
                }
            }
            return out;
        }

        // The pairs of a cell with them, by what each sends toward it: at least the share `least` of one of the `lines`
        // that the cell asks for.
        std::vector<Pair> bare_pairs(const Carrier& carrier,
                                     const std::vector<std::pair<int, std::vector<std::size_t>>>& sources, int turning,
                                     Real lines, Real least) {
            std::vector<Pair> out;
            Real all = 0;
            for (const auto& [source, pencils] : sources) {
                Pair pair{source, turning, front::Way::ONE_LOBE, 0, 0, 0, 0, {}, true};
                for (const std::size_t pencil : pencils) {
                    std::vector<UnfoundSheet> whole;
                    add_bare_sheets(carrier, source, pencil, turning, 1, PILOT, 0, &whole);
                    Real sends = 0;
                    for (const UnfoundSheet& sheet : whole) {
                        for (const UnfoundSheet::Cell& tile : sheet.cells) {
                            sends += largest(sheet.power(tile));
                        }
                    }
                    if (sends > 0) {
                        pair.pieces.push_back({pencil, sends, 0, 0, 0, 0, true});
                        pair.sends += sends;
                    }
                }
                all += pair.sends;
                if (pair.sends > 0) {
                    out.push_back(std::move(pair));
                }
            }
            std::erase_if(out, [&](const Pair& pair) { return lines * pair.sends < least * all; });
            return out;
        }

        // What a piece of a lamp sends into the rectangle round a cell; negative: it stands behind the piece.
        Real sent_toward(const Carrier& carrier, int lamp, std::size_t piece, int turning) {
            std::vector<UnfoundSheet> whole;
            add_lamp_sheets(carrier, lamp, piece, turning, 1, PILOT, 0, &whole);
            Real sum = whole.empty() ? Real(-1) : Real(0);
            for (const UnfoundSheet& sheet : whole) {
                for (const UnfoundSheet::Cell& tile : sheet.cells) {
                    sum += largest(sheet.power(tile));
                }
            }
            return sum;
        }

        // The radiance of an emitting piece, in its largest channel.
        Real radiance_of(const Carrier& carrier, int lamp, std::size_t piece) {
            const EmitterGroup& group = carrier.cell(lamp).source.emitter_groups[piece];
            const std::vector<SourcePencil> quarters = group.points(2);
            const Real area =
                2 * length(cross(quarters[3].origin - quarters[0].origin, quarters[2].origin - quarters[0].origin));
            return 4 * largest(quarters[0].strength) / area;
        }

        // The pairs of a cell for which at least the share `least` of one of the `lines` it asks for may stand, by what
        // the lamps send toward it. The lamps are asked by their index from the brightest there on, until what is left
        // cannot be one.
        std::vector<Pair> pairs_of(const Carrier& carrier, const SourceIndex& lamps, int turning, Real lines,
                                   Real least, long* asked) {
            const UnifiedCell& cell = carrier.cell(turning);
            Vec3 middle{};
            std::vector<Vec3> corners;
            for (const FaceGeometry& face : cell.geometry.faces) {
                for (const Vec2 st : face.polygon) {
                    corners.push_back(cell.placement.to_world(face.point(st)));
                    middle = middle + corners.back();
                }
            }
            std::vector<Pair> out;
            if (corners.empty() || lamps.root() < 0) {
                return out;
            }
            middle = (Real(1) / static_cast<Real>(corners.size())) * middle;
            Real reach = 0;
            for (const Vec3 p : corners) {
                reach = std::max(reach, length(p - middle));
            }
            // The rectangle round the cell lies in the square round the sphere that holds it.
            const auto bound = [&](int branch) {
                ++*asked;
                return std::pair(4 * reach * reach * lamps.bound_of_branch(branch, middle, reach, {}), branch);
            };
            std::priority_queue<std::pair<Real, int>> open;
            open.push(bound(lamps.root()));
            Real all = 0;
            for (; !open.empty() && open.top().first * lines >= least * all;) {
                const auto [most, at] = open.top();
                open.pop();
                const SourceIndex::Branch branch = lamps.branch(at);
                if (!(most > 0)) {
                    break;
                }
                if (branch.cell < 0) {
                    open.push(bound(branch.left));
                    open.push(bound(branch.right));
                    continue;
                }
                Pair pair{branch.cell, turning, front::Way::SHARP, 0, 0, 0, 0, {}, false};
                for (std::size_t k = 0; k < carrier.cell(branch.cell).source.emitter_groups.size(); ++k) {
                    const Real sends = sent_toward(carrier, branch.cell, k, turning);
                    if (sends >= 0) {
                        pair.pieces.push_back({k, sends, 0, 0, 0, 0, false});
                        pair.sends += sends;
                    }
                }
                all += pair.sends;
                if (pair.sends > 0) {
                    out.push_back(std::move(pair));
                }
            }
            std::erase_if(out, [&](const Pair& pair) { return lines * pair.sends < least * all; });
            std::sort(out.begin(), out.end(), [](const Pair& a, const Pair& b) { return a.lamp < b.lamp; });
            return out;
        }

        // The cell of an in-entry of the scene's numbering, and its number there.
        class InEntries {
        public:
            explicit InEntries(const AssembledScene& scene) {
                for (std::size_t c = 0; c < scene.cell_entries.size(); ++c) {
                    if (scene.cell_entries[c].in_count() > 0) {
                        first_.push_back({scene.numbering.in(c, 0), static_cast<int>(c)});
                    }
                }
                std::sort(first_.begin(), first_.end());
            }
            gaze::Port port_of(int entry) const {
                const auto after =
                    std::upper_bound(first_.begin(), first_.end(), std::pair(entry, std::numeric_limits<int>::max()));
                return {std::prev(after)->second, entry - std::prev(after)->first};
            }

        private:
            std::vector<std::pair<int, int>> first_;
        };

    }  // namespace

    TurnedLamps turned_lamps(const Carrier& carrier, const AssembledScene& scene, const SourceIndex& lamps,
                             const std::map<int, gaze::LinesToTurn>& wanted, const std::map<int, LitCell>& places,
                             const TurnedLampCounts& counts, const TurnedCounts& lines, std::uint64_t stream) {
        if (counts.least < 1 || counts.most < 1 || !(counts.moves > 0) || !(counts.smallest > 0) ||
            !(counts.speck > 0) || !(counts.found >= 0) || counts.pixels < 1 || counts.event_lines < 1 ||
            counts.levels < 0) {
            throw std::invalid_argument(
                "turned light: the points of a lamp are counts of 1 or more, by shares above 0, the levels 0 or more");
        }
        std::vector<Pair> pairs;
        long asked = 0;
        const auto without_extent = counts.lobes && counts.bare
                                        ? bare_sources(carrier)
                                        : std::vector<std::pair<int, std::vector<std::size_t>>>{};
        for (const int turning : turning_cells(carrier)) {
            const auto found = wanted.find(turning);
            if (found != wanted.end() && found->second.by_rays > 0) {
                for (Pair& pair : pairs_of(carrier, lamps, turning, found->second.by_rays, FAINT, &asked)) {
                    pairs.push_back(pair);
                    if (counts.lobes) {
                        pair.way = front::Way::ONE_LOBE;
                        pairs.push_back(std::move(pair));
                    }
                }
                for (Pair& pair : bare_pairs(carrier, without_extent, turning, found->second.by_rays, FAINT)) {
                    pairs.push_back(std::move(pair));
                }
            }
        }
        // However it lands, the light a lamp sends toward a cell is found by no more lines than if all of it came to
        // where the picture has the most pixels for the surface: a pair that cannot be worth it so has no pilot.
        Real densest = 0;
        for (const auto& [cell, place] : places) {
            densest = std::max(densest, place.pixels / place.area);
        }
        const Real event_lines = static_cast<Real>(counts.event_lines),
                   wanted_lines = counts.found * static_cast<Real>(counts.pixels);
        // (Of a source without extent that is not known: its radiance is what the lobe makes of it.)
        std::erase_if(pairs, [&](const Pair& pair) {
            if (pair.bare) {
                return false;
            }
            Real spread = 0;  // the light over the radiance
            for (const Piece& piece : pair.pieces) {
                spread += piece.sends / radiance_of(carrier, pair.lamp, piece.number);
            }
            return !(WAYS * event_lines * densest * spread / PI > wanted_lines);
        });
        std::vector<UnfoundSheet> pilots, sheets;
        const auto key_of = [&](const Pair& pair, std::uint64_t of) {
            of ^= pair.bare ? KEY_BARE : 0;
            return mix64(mix64(stream ^ of ^ static_cast<std::uint64_t>(pair.lamp)) ^
                         static_cast<std::uint64_t>(pair.turning));
        };
        for (Pair& pair : pairs) {
            const std::size_t begin = pilots.size();
            for (Piece& piece : pair.pieces) {
                piece.first = pilots.size();
                add_piece(carrier, pair, piece, 1, PILOT, stream ^ KEY_PILOT, &pilots);
                piece.last = pilots.size();
            }
            if (pair.way == front::Way::ONE_LOBE) {
                take_lobes(&pilots, begin, key_of(pair, KEY_LOBE ^ KEY_PILOT));
            }
        }
        TurnedWork first, work;
        TurnedCounts of_pilots = lines;
        of_pilots.landings = true;
        const TurnedLight pilot = turned_light(carrier, scene, pilots, of_pilots, &first);
        // What the pilots found: a lamp that is hidden from a cell takes no share of its lines from those that are not,
        // and what comes by sharp turns of what reaches the cell, on all the demand, is what a pair is worth.
        std::map<std::pair<int, front::Way>, Real> reached;
        for (Pair& pair : pairs) {
            for (Piece& piece : pair.pieces) {
                for (std::size_t k = piece.first; k < piece.last; ++k) {
                    piece.landed += largest(pilot.landed[k]);
                    reached[{pair.turning, pair.way}] += pilot.reached[k];
                }
                pair.landed += piece.landed;
            }
        }
        for (Pair& pair : pairs) {
            const Real all = reached.at({pair.turning, pair.way});
            const Real lines_of_light = all > 0 ? wanted.at(pair.turning).all / all : Real(0);
            pair.lines = lines_of_light * pair.landed;
            for (Piece& piece : pair.pieces) {
                piece.lines = lines_of_light * piece.landed;
            }
        }
        // And as how many specks the light of a pair would come to the picture by the lines of its events. One of them
        // that finds the lamp brings the lamp's radiance, less what the turns take, over all the lines of the pixel:
        // beside the light of the place a speck, or grain. And by the light that lands so many of them find it.
        std::vector<int> pair_of(pilots.size());
        std::vector<Real> radiance(pilots.size());
        for (std::size_t p = 0; p < pairs.size(); ++p) {
            for (const Piece& piece : pairs[p].pieces) {
                const Real of = piece.bare ? Real(0) : radiance_of(carrier, pairs[p].lamp, piece.number);
                for (std::size_t k = piece.first; k < piece.last; ++k) {
                    pair_of[k] = static_cast<int>(p);
                    radiance[k] = of;
                }
            }
        }
        for (const TurnedLight::Landing& landing : pilot.landings) {
            const auto there = places.find(landing.at.cell);
            const Real flux = largest(landing.flux), passes = largest(landing.at.weight);
            if (there == places.end() || !(there->second.pixels > 0) || !(flux > 0)) {
                continue;
            }
            const auto sheet = static_cast<std::size_t>(landing.sheet);
            Pair& pair = pairs[static_cast<std::size_t>(pair_of[sheet])];
            const LitCell& at = there->second;
            const Real one = (pair.bare ? landing.seen : radiance[sheet]) * passes;
            if (PI * one > counts.speck * event_lines * at.irradiance) {
                pair.found += event_lines * at.pixels * flux / (PI * at.area * one);
            }
        }
        const std::size_t tried = pairs.size();
        std::erase_if(pairs, [&](const Pair& pair) { return !(pair.found > wanted_lines) || !(pair.lines > 0); });
        TurnedLamps out;
        std::map<std::pair<int, int>, int> chosen;
        std::size_t by_lobes = 0;
        std::vector<int> lamp_of;  // by sheet; -1: a source without extent, whose own lines bring it to the solve
        for (const Pair& pair : pairs) {
            if (pair.bare) {
                out.pairs.add_bare(pair.lamp, pair.turning);
            } else {
                out.pairs.add(pair.lamp, pair.turning, pair.way);
                by_lobes += pair.way == front::Way::ONE_LOBE ? 1 : 0;
            }
            const std::size_t begin = sheets.size();
            const Real carries = pair.way == front::Way::ONE_LOBE ? WIDE : Real(1);
            const Real finest =
                std::sqrt(std::max({Real(1), pair.found / SPECKS, pair.lines / carries / counts.smallest}));
            for (const Piece& piece : pair.pieces) {
                Real most = 0;
                for (std::size_t k = piece.first; k < piece.last; ++k) {
                    most = std::max(most, pilot.moved[k]);
                }
                // A lamp of many pieces has as many points by them. (A pair worth little has no fewer: its light may
                // lie on a small place, and each point has an outline of its own there.)
                const Real least = static_cast<Real>(counts.least) * std::sqrt(2 * piece.lines / pair.lines);
                // (Nothing but the lobe's lines makes the light of a source without extent even: it has the most.)
                const int points =
                    piece.bare ? counts.most
                               : static_cast<int>(std::clamp<Real>(std::ceil(std::max(most / counts.moves, least)), 1,
                                                                   static_cast<Real>(counts.most)));
                const Real a_sheet = piece.lines / carries / static_cast<Real>(points * points) /
                                     static_cast<Real>(piece.last - piece.first);
                const int side = std::max(1, static_cast<int>(std::ceil(std::sqrt(a_sheet))));
                const std::size_t made = sheets.size();
                add_piece(carrier, pair, piece, points, side, stream, &sheets);
                for (std::size_t k = made; k < sheets.size(); ++k) {
                    sheets[k].levels = std::clamp(
                        static_cast<int>(std::ceil(std::log2(finest / static_cast<Real>(side)))), 0, counts.levels);
                }
                lamp_of.resize(sheets.size(), pair.bare ? -1 : pair.lamp);
                ++chosen[{points, side}];
            }
            if (pair.way == front::Way::ONE_LOBE) {
                take_lobes(&sheets, begin, key_of(pair, KEY_LOBE));
            }
        }
        TurnedLight light = turned_light(carrier, scene, sheets, lines, &work);
        out.landed.landings.reserve(light.landings.size());
        for (TurnedLight::Landing& landing : light.landings) {
            if (const int lamp = lamp_of[static_cast<std::size_t>(landing.sheet)]; lamp >= 0) {
                out.landed.landings.push_back({lamp, std::move(landing.at), landing.flux});
            }
        }
        const InEntries entries(scene);
        for (const TurnedLight::Crossing& crossing : light.crossings) {
            if (const int lamp = lamp_of[static_cast<std::size_t>(crossing.sheet)]; lamp >= 0) {
                out.landed.crossings.push_back({lamp, entries.port_of(crossing.entry), crossing.flux});
            }
        }
        const Real all = largest(light.in_beams) + largest(light.in_rest);
        char text[512];
        std::snprintf(
            text, sizeof text,
            "lamps' light by turns: %zu of %zu pairs of a lamp and a cell, %zu of them by a lobe, %zu more of a "
            "source without extent by a lobe, %ld "
            "branches of the lamps' "
            "index asked; %zu sheets, %lld tiles, %lld divided, %lld uneven at the last division, %lld "
            "lines, %lld answers, and %lld answers "
            "beforehand; laid %lld times between corners, %lld times on a patch, %.3g of the light; points "
            "and tiles a side:",
            out.pairs.count(), tried, by_lobes, out.pairs.bare_count(), asked, sheets.size(), work.tiles, work.divided,
            work.last, work.lines, work.answers, first.answers, work.beams, work.singles,
            static_cast<double>(all > 0 ? largest(light.in_rest) / all : Real(0)));
        out.report = text;
        for (const auto& [of, count] : chosen) {
            out.report +=
                " " + std::to_string(count) + " with " + std::to_string(of.first) + " and " + std::to_string(of.second);
        }
        out.report += "\n";
        out.beams = TurnedBeams(carrier.count(), std::move(light.beams));
        out.rest = std::move(light.rest);
        return out;
    }

}  // namespace bolt::fused
