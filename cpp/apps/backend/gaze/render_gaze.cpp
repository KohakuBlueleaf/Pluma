// The gaze and the full solve side by side (docs/gaze.md 9): one scene, one read, one set of keys, and the solve that
// is asked for. by=gaze starts from the camera (backend/gaze) and reads the cells it solved; by=full solves every cell
// and is read by the same reader; by=fused (reader=ray or flight) is by=gaze in one frame with the read, whose lines
// are followed from the camera once (backend/fused). Written: the picture, and beside it `unknown`, the weight the
// solved light could not answer; printed: the gaze's counters (gaze::report), the seconds of each step with the read's
// apart, the means. Usage: render_gaze [--numerics=FILE] SCENE WIDTH HEIGHT [by=gaze|full|fused]
// [quality=fast|normal|fine]
//        [then=SCENE|cam:EX,EY,EZ,TX,TY,TZ,FOV[,v]]... [key=value ...]
// `then` may be given more than once: a further view, of another scene (the first with an object moved) or of the scene
// before it by another camera, made in the same process from nothing but the assets of the cells met so far. Its files
// have _v1, _v2, ... in their names.
// The keys of the solve that starts from the measurement are in `gaze_keys` below, with the values taken where they are
// not given. quality=fast|normal|fine sets four of them together, `held`, `price`, `lineprice` and `sourceprice`
// (`QUALITIES`); one of the four that is given by hand is taken as given, and the run says which came from where. Every
// other key is read_scene's (apps/common/read_keys.hpp). Four of those have another value here where they are not
// given, so that the two solves are read alike: reader=ray, lampdraws=16 (the lamps by place, not every lamp of the
// world), and what the gaze does not make: order=0 (no correction of the solved light), shell=1 (no differences, by
// which a line is stopped). The lamps' maps (arrival=map, as in read_scene) are made once a frame, after the sources,
// for the lamps the read takes each for itself, as many as their use in the picture pays (`mapside`, `mapprice`).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "../../common/arguments.hpp"
#include "../../common/entry.hpp"
#include "../../common/read_frame.hpp"
#include "written/write_cells.hpp"
#include "bolt/backend/frame/cost.hpp"
#include "bolt/backend/fused/fused_read.hpp"
#include "bolt/backend/fused/lamp_maps.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/read/front/lamps/lamp_index.hpp"
#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/group/group_cell.hpp"
#include "bolt/frontend/group/world_tree.hpp"
#include "bolt/io/npy.hpp"

using namespace bolt;
using namespace bolt::setup;

namespace {

    // What `quality` stands for (docs/gaze.md 9): `apart`, which holds for by=fused alone, and the counts. The price
    // starts at `rule_price` where apart=rule.
    struct Quality {
        const char* name;
        const char* rule_price;
        std::map<std::string, std::string> counts;
    };
    const std::vector<Quality> QUALITIES = {
        {"fast",
         "10",
         {{"apart", "all"},
          {"held", "0.03"},
          {"price", "10"},
          {"lineprice", "0.1"},
          {"sourceprice", "0.04"},
          {"mapside", "1"},
          {"cutside", "24"},
          {"quillside", "12"},
          {"quillparts", "4"}}},
        {"normal",
         "0.15625",
         {{"apart", "rule"},
          {"held", "0.01"},
          {"price", "10"},
          {"lineprice", "0.1"},
          {"sourceprice", "0.01"},
          {"mapside", "2"},
          {"cutside", "24"},
          {"quillside", "16"},
          {"quillparts", "4"}}},
        {"fine",
         "10",
         {{"apart", "all"},
          {"held", "0.003"},
          {"price", "10"},
          {"lineprice", "0.01"},
          {"sourceprice", "0.0025"},
          {"mapside", "4"},
          {"cutside", "96"},
          {"quillside", "16"},
          {"quillparts", "1"}}},
    };

    // The gaze's own keys: `quality`, and the counts of gaze::GazeCounts.
    std::vector<KeyInfo> gaze_keys() {
        return {
            {"by", 'w', "gaze", "gaze | full: the solve | fused: the gaze and the read in one frame"},
            {"groups", 'w', "none",
             "none | a set of groups the scene names: its cells are closed, each group one cell"},
            {"groupn", 'i', "2", "groups: the places a side of a group's table"},
            {"groupK", 'i', "4", "groups: the direction squares a side of a group's table"},
            {"tauplaces", 'i', "8", "groups: the places a side of what goes straight through a group"},
            {"taudirs", 'i', "8", "groups: the direction squares a side of the same"},
            {"grouplines", 'i', "16", "groups: the lines that each number of it is counted from"},
            {"groupgoeson", 'i', "8",
             "apart=rule: of the lines that met something in a group one in so many goes on and stands for as many (of "
             "the "
             "groups of a set all go on, and their tables give and take exactly)"},
            {"groupevents", 'i', "1024", "groups: the most events of a line inside a group"},
            {"quality", 'w', "normal",
             "fast | normal | fine: sets apart, held, price, lineprice, sourceprice, mapside, cutside, quillside, "
             "quillparts "
             "where they "
             "are not "
             "given"},
            {"apart", 'w', "quality",
             "all: every cell and every square of a face is told apart | rule: only what spans more than a pixel as "
             "the "
             "camera sees it, or has indirect demand over the price; else cells answer as one group and squares look "
             "out "
             "as one (by=fused alone; docs/gaze.md 13)"},
            {"held", 'r', "quality", "the most demand held in the end, as a share of what the measurement reads"},
            {"price", 'r', "quality",
             "the price of asking a face, in beams, where it starts; by quality another one with apart=rule"},
            {"lineprice", 'r', "quality", "the demand one line of a look stands for"},
            {"tries", 'i', "256", "the most lines tried for an entry"},
            {"further", 'i', "256",
             "the most further lines of an entry of a cell's own turned light that found none of it"},
            {"beam", 'r', "1", "the width of a beam of the instrument, in degrees"},
            {"beamside", 'i', "4",
             "the lines a side of a beam (by=fused: the beams of view ask, and beam is their unit)"},
            {"look", 'i', "4", "the directions a side of an entry's square in a look"},
            {"points", 'i', "2", "the points a side of a grid cell that look along a direction"},
            {"quillside", 'i', "quality",
             "reader=quill: a place has quillside x quillside lines: half look along even directions, half go to "
             "patches with light"},
            {"quillparts", 'i', "quality",
             "reader=quill: 1, 2 or 4: a place of the fine levels takes one of so many parts of its directions"},
            {"reach", 'r', "0.4", "reader=quill: the share of its mean distance that a place is read within"},
            {"directionshare", 'r', "2",
             "reader=quill: the most, in percent, that one of a place's even directions may stand for in what an event "
             "takes; one with a narrower lobe asks for the sky itself"},
            {"quillshift", 'i', "1",
             "reader=quill: which shift the lattice of the directions has, for the whole picture"},
            {"lobeless", 'i', "1",
             "reader=quill: 1: a response that a cell gives by few functions of the cosine is read by sums that the "
             "places keep; 0 (and with shortcuts=0, where it is not given): by the answers toward all directions"},
            {"privateblocks", 'i', "1",
             "apart=rule: 1: the private unknowns of a cell that says where they lie are taken in blocks; 0 (and with "
             "shortcuts=0, where it is not given): each by itself"},
            {"passinpart", 'i', "1",
             "1: a group says that light passes it in part: a pixel before it is a bundle of lines, and its lamps are "
             "drawn among the others; 0 (and with shortcuts=0, where it is not given): a line meets it as any cell"},
            {"turnedplaces", 'i', "0",
             "reader=quill: 1: the places bring the turned light and no event sends lines for it (with turnedpoints "
             "above 0, for a small image of a lamp is nothing for a place)"},
            {"skyplaces", 'i', "1",
             "reader=quill: 1: the places bring the light of the sky, but for a sun, where those near them met enough "
             "of it; an event asks for what its places do not bring. 0: every event asks for the sky itself"},
            {"leastreach", 'r', "4",
             "reader=quill: the pixels that a place is read far at the least, however near its surroundings are"},
            {"facing", 'r', "0.9", "reader=quill: the least cosine between the normals of an event and of its place"},
            {"sourceprice", 'r', "quality",
             "the demand on the faces for which there is a line to the lamps and one to the sky"},
            {"lampshare", 'r', "0.25", "the share of the hemisphere a lamp must span to be taken from the look"},
            {"linesteps", 'i', "256", "the most answers of a line"},
            {"target", 'r', "0.03", "the share of its line's weight below which a sharp branch goes on by a draw"},
            {"waves", 'i', "1000", "the most waves of demand, and of light"},
            {"still", 'i', "2", "the waves of demand in a row that ask nothing new after which the sources begin"},
            {"mapside", 'i', "quality",
             "arrival=map: the most maps a side of a lamp's piece (P x P points of it); halved until the use pays"},
            {"cutside", 'i', "quality",
             "the squares a side of the raster by which open walls divide a face (1: every face stays whole)"},
            {"mapprice", 'r', "4",
             "arrival=map: the most lattice points of a lamp's maps a line they take the place of"},
            {"turnedpoints", 'i', "2",
             "by=fused: the lamps' light by sharp turns from their side, at least so many points a side "
             "of a lamp's piece where it has two; 0: the lines of the events find it"},
            {"turnedmost", 'i', "8", "the same: at most so many points"},
            {"turnedmoves", 'r', "0.5",
             "the same: how far a point's part of the lamp may move the light, over what a quarter of the cell that "
             "turns it lands with"},
            {"turnedspeck", 'r', "0.5",
             "the same: a lamp and a cell are taken where one line of an event that finds the lamp so brings more than "
             "this share of the light there"},
            {"turnedfound", 'r', "0.000005",
             "the same: and where the lines of the events would find it in more than this share of the pixels"},
            {"turnedsmallest", 'r', "0.5", "the same: the share of a line that the smallest tile stands for"},
            {"turnedlevels", 'i', "8", "the same: how often a tile is divided at most"},
            {"turnedlobes", 'i', "1",
             "1: with turnedpoints, the lamps' light by one lobe with a width comes from their side too; 0: the lines "
             "of the events find it"},
            {"turnedbare", 'i', "1",
             "1: with turnedlobes, that of points, spots and suns too, by one lobe or several, for the picture (the "
             "solve has it by their own "
             "lines); 0: the events connect their lobes to them"},
            {"turnedsolve", 'i', "1",
             "1: with turnedpoints, that light goes to the solve too, in the place of what the lines of the faces' "
             "entries met of it; 0: to the picture alone"},
            {"frames", 'i', "2", "the frames made one after another, each from nothing but the cells' assets"},
            {"keep", 'i', "8", "the frames an asset or a cut is kept that none of them asked for"},
            {"cells", 'w', "none",
             "by=fused: a folder: the cells, what they hold and questions the frames asked them with the answers are "
             "written there as arrays (docs/implementation/cell_files.md)"},
            {"cellsasked", 'i', "65536", "cells: the most questions kept of a sort"},
            {"cellsevents", 'i', "32", "cells: of the events' responses the whole lists of one event in so many"},
            {"cellstables", 'i', "4", "cells: so many cells, those with the fewest pieces, are written as tables too"},
            {"cellspixel", 'i', "4", "cells: every so-many-th pixel's line is followed through the world"},
            {"assetcost", 'i', "0",
             "1: prints the assets a frame made, by the times it asked for some: their cells, costs and seconds"},
        };
    }

    struct GazeKeys {
        std::map<std::string, std::string> value;
        // What `quality` decided and what was given by hand, in words.
        std::string origin;
        Real real(const char* k) const { return static_cast<Real>(std::atof(value.at(k).c_str())); }
        int whole(const char* k) const { return std::atoi(value.at(k).c_str()); }
    };

    // Takes the gaze's keys out of `keys`; false, with the reason said, where a value is none.
    bool take_gaze_keys(std::map<std::string, std::string>* keys, GazeKeys* out) {
        const Quality* quality = nullptr;
        const auto shortcuts = keys->find("shortcuts");
        const bool no_shortcut = shortcuts != keys->end() && shortcuts->second == "0";
        for (const KeyInfo& k : gaze_keys()) {
            const auto given = keys->find(k.name);
            const bool by_hand = given != keys->end();
            const bool of_quality = quality && quality->counts.count(k.name);
            const auto by_quality = [&]() -> std::string {
                if (k.name == "apart" && out->value.at("by") != "fused") {
                    return "all";
                }
                return k.name == "price" && out->value.at("apart") == "rule" ? quality->rule_price
                                                                             : quality->counts.at(k.name);
            };
            const std::string text =
                by_hand ? given->second
                : no_shortcut && (k.name == "lobeless" || k.name == "privateblocks" || k.name == "passinpart") ? "0"
                : of_quality ? by_quality()
                             : k.value;
            long whole = 0;
            Real real = 0;
            bool good = false;
            if (k.type == 'i') {
                good =
                    parse_integer(text, &whole) &&
                    whole >= (k.name == "still" || k.name == "turnedpoints" || k.name == "turnedlevels" ||
                                      k.name == "turnedlobes" || k.name == "turnedsolve" || k.name == "lobeless" ||
                                      k.name == "assetcost" || k.name == "turnedplaces" || k.name == "privateblocks" ||
                                      k.name == "passinpart" || k.name == "skyplaces" || k.name == "turnedbare"
                                  ? 0
                                  : 1);
            } else if (k.type == 'r') {
                good = parse_real(text, &real) && real >= 0;
            } else if (k.name == "quality") {
                // It stands before the keys it sets.
                const auto found =
                    std::find_if(QUALITIES.begin(), QUALITIES.end(), [&](const Quality& q) { return text == q.name; });
                good = found != QUALITIES.end();
                quality = good ? &*found : nullptr;
            } else if (k.name == "apart") {
                good = text == "all" || text == "rule";
            } else if (k.name == "groups" || k.name == "cells") {
                good = !text.empty();
            } else {
                good = text == "gaze" || text == "full" || text == "fused";
            }
            if (!good) {
                std::fprintf(stderr, "the key %s (%s): '%s' is not one\n", k.name.c_str(), k.doc.c_str(), text.c_str());
                return false;
            }
            if (k.name == "quality") {
                out->origin = "quality: " + text + (by_hand ? "" : " (not given)");
            } else if (of_quality) {
                out->origin += "; " + k.name + " " + text + (by_hand ? " given" : " by " + std::string(quality->name));
            }
            out->value[k.name] = text;
            keys->erase(k.name);
        }
        return true;
    }

    gaze::GazeCounts counts_of(const GazeKeys& g, std::uint64_t stream) {
        gaze::GazeCounts c;
        c.price = g.real("price");
        c.held_most = g.real("held");
        c.line_price = g.real("lineprice");
        c.max_tries = g.whole("tries");
        c.beam_degrees = g.real("beam");
        c.beam_side = g.whole("beamside");
        c.look_side = g.whole("look");
        c.look_points = g.whole("points");
        c.source_price = g.real("sourceprice");
        c.lamp_share = g.real("lampshare");
        c.line_steps = g.whole("linesteps");
        c.branch_target = g.real("target");
        c.max_waves = g.whole("waves");
        c.still_waves = g.whole("still");
        c.stream = stream;
        return c;
    }

    GroupCounts group_counts_of(const GazeKeys& g, const ReadFrame& rf) {
        return {g.whole("groupn"),  g.whole("groupK"),     g.whole("tauplaces"),
                g.whole("taudirs"), g.whole("grouplines"), g.whole("groupevents"),
                rf.stream};
    }

    // With passinpart=0 no group says that light passes it in part.
    void leave_out_passes(const GazeKeys& g, std::vector<UnifiedCell>* cells) {
        for (UnifiedCell& cell : *cells) {
            if (g.whole("passinpart") == 0) {
                cell.abilities.clear(Ability::PASSES_IN_PART);
            }
        }
    }

    // Closes the groups that `groups` names, and prints what they are and what they cost.
    void close_named_groups(const GazeKeys& g, ReadFrame* rf) {
        const std::string set = g.value.at("groups");
        if (set == "none") {
            return;
        }
        if (!rf->scene) {
            throw std::invalid_argument("groups: only a scene names them");
        }
        const GroupCounts counts = group_counts_of(g, *rf);
        const std::size_t before = rf->cells.size();
        const auto start = Clock::now();
        const std::vector<GroupMade> made = close_groups(*rf->scene, set, counts, &rf->cells);
        GroupMade all;
        for (const GroupMade& m : made) {
            const Real part = Real(1) / static_cast<Real>(made.size());
            all.straight += part * m.straight;
            all.scattered += part * m.scattered;
            all.absorbed += part * m.absorbed;
            all.cut += part * m.cut;
            all.largest_column = std::max(all.largest_column, m.largest_column);
            all.lines += m.lines;
            all.answers += m.answers;
        }
        std::printf(
            "groups: %zu of the set %s, %zu cells where %zu were; made by %ld lines, %ld answers, %.3f s; of even "
            "light %.4f goes straight through, %.4f is scattered, %.4f absorbed, %.2g cut; the largest column %.4f\n",
            made.size(), set.c_str(), rf->cells.size(), before, all.lines, all.answers,
            static_cast<double>(seconds_since(start)), static_cast<double>(all.straight),
            static_cast<double>(all.scattered), static_cast<double>(all.absorbed), static_cast<double>(all.cut),
            static_cast<double>(all.largest_column));
    }

    // The cells, the carrier and the gaze's frame, which the read's inputs point into.
    struct GazeRun {
        std::unique_ptr<Carrier> carrier;
        std::unique_ptr<gaze::World> world;
        gaze::Frame frame;
        gaze::Handed handed;
        std::unique_ptr<const Unfound> unfound;  // the light no line of the read finds (null: none)
        // The cells the read is given: those in the solve as they are bound to their entries (Handed::bound), and
        // others that its lines may pass (Handed::passed).
        std::unique_ptr<Carrier> read_carrier;
        // The lamps by place, with those the faces of the solve saw (the key lampdraws).
        front::LampIndex lamps;
        std::unique_ptr<const front::SkySeen> sky;  // where the solve saw the sky (null: nowhere)
        std::unique_ptr<fused::LampMaps> maps;
    };

    void print_assets_made(const gaze::World& world) {
        for (const gaze::World::AssetsMade& call : world.assets_made()) {
            std::printf("assets: %zu made at once, %.3f s, processors %.3f s\n", call.assets.size(),
                        static_cast<double>(call.seconds), static_cast<double>(call.processor_seconds));
            for (const auto& made : call.assets) {
                std::printf("asset of cell %d: cost %.0f, %.3f s\n", made.cell, static_cast<double>(made.cost),
                            static_cast<double>(made.seconds));
            }
        }
    }

    std::vector<const UnifiedCell*> cells_of(const ReadFrame& rf) {
        std::vector<const UnifiedCell*> cells;
        for (const UnifiedCell& c : rf.cells) {
            cells.push_back(&c);
        }
        return cells;
    }

    FieldBuildCounts builder_of(const ReadFrame& rf, const ReadKeys& rk, const GazeKeys& g) {
        FieldBuildCounts builder;
        builder.l_p = static_cast<int>(rk.key("lp"));
        builder.l_d = static_cast<int>(rk.key("ld"));
        builder.max_events = rf.events;
        builder.stream = rf.stream;
        builder.further_lines = g.whole("further");
        builder.private_places = g.whole("privateblocks") != 0;
        builder.keep_parts = g.value.at("cells") != "none";
        return builder;
    }

    fused::MapCounts map_counts_of(const ReadKeys& rk, const GazeKeys& g, std::uint64_t stream) {
        return {rk.word("arrival") == "map" ? g.whole("mapside") : 0, g.real("mapprice"), stream};
    }

    // The gaze and the read in one frame.
    LookupPicture run_fused(ReadFrame& rf, const ReadKeys& rk, const GazeKeys& g, gaze::AssetStore& store) {
        const bool flight = rk.word("reader") == "flight";
        if (!flight && rk.word("reader") != "ray" && rk.word("reader") != "quill") {
            throw std::invalid_argument("by=fused is for reader=ray, reader=flight and reader=quill");
        }
        const FieldBuildCounts builder = builder_of(rf, rk, g);
        const bool rule = g.value.at("apart") == "rule";
        ScaleTree tree;
        if (rule) {
            const auto start = Clock::now();
            GroupCounts of_nodes = group_counts_of(g, rf);
            of_nodes.one_in = g.whole("groupgoeson");
            tree = add_nodes(of_nodes, &rf.cells);
            leave_out_passes(g, &rf.cells);
            std::printf("tree: %td nodes over %zu cells, %.3f s; %td cells lie in none\n",
                        std::count(tree.node.begin(), tree.node.end(), 1),
                        rf.cells.size() - static_cast<std::size_t>(std::count(tree.node.begin(), tree.node.end(), 1)),
                        static_cast<double>(seconds_since(start)),
                        std::count(tree.parent.begin(), tree.parent.end(), -1));
        }
        const std::string folder = g.value.at("cells");
        const std::unique_ptr<written::Asked> asked =
            folder == "none" ? nullptr
                             : std::make_unique<written::Asked>(static_cast<std::size_t>(g.whole("cellsasked")),
                                                                g.whole("cellsevents"));
        for (std::size_t c = 0; asked && c < rf.region_count; ++c) {
            asked->listen(static_cast<int>(c), &rf.cells[c]);
        }
        const std::unique_ptr<const Carrier> carrier = rule ? nullptr : std::make_unique<const Carrier>(cells_of(rf));
        fused::ReadCounts read;
        read.options = make_read_options(rf, rk);
        read.options.turned_by_places = g.whole("turnedplaces") != 0;
        read.options.sky_by_places = g.whole("skyplaces") != 0;
        read.lattice = static_cast<int>(rk.key("lat"));
        read.reps = static_cast<int>(rk.key("reps"));
        read.edge = rk.key("edge") != 0;
        read.patch_split = static_cast<int>(rk.key("patch"));
        read.raster = rk.word("cammap") != "lines";
        read.maps = map_counts_of(rk, g, rf.stream);
        read.turned = {g.whole("turnedpoints"), g.whole("turnedmost"),       g.real("turnedmoves"),
                       g.real("turnedspeck"),   g.real("turnedfound"),       g.real("turnedsmallest"),
                       g.whole("turnedlevels"), g.whole("turnedlobes") != 0, g.whole("turnedbare") != 0};
        read.places = {g.whole("quillside"),      g.whole("quillparts"),   g.real("reach"),
                       g.real("facing"),          g.real("leastreach"),    g.real("directionshare"),
                       g.whole("quillshift") - 1, g.whole("lobeless") != 0};
        gaze::GazeCounts counts = counts_of(g, rf.stream);
        counts.history = rk.word("reader") != "ray";
        counts.turned_later = read.turned.least > 0 && g.whole("turnedsolve") != 0;
        counts.unfound_directions = static_cast<int>(rk.key("unfounddirs"));
        LookupPicture picture;
        for (int k = 0; k < g.whole("frames"); ++k) {
            say_begin("the fused read: a frame");
            const auto t0 = Clock::now();
            const auto made_world =
                rule ? std::make_unique<gaze::World>(cells_of(rf), tree, builder, g.whole("cutside"), store)
                     : std::make_unique<gaze::World>(*carrier, builder, g.whole("cutside"), store);
            gaze::World& world = *made_world;
            const Real index = seconds_since(t0);
            const bool last = k + 1 == g.whole("frames");
            if (asked) {
                asked->open(last);
                counts.keep_waves = last;
                read.keep = last;
            }
            fused::FusedRead made = fused::solve_and_read(world, rf.camera, counts, read);
            store.let_go(g.whole("keep"));
            std::printf("frame %d: %.3f s and the index of space %.3f, %ld assets made, %.1f s of processors\n", k + 1,
                        static_cast<double>(made.seconds.whole()), static_cast<double>(index), world.counts().assets,
                        static_cast<double>(made.processors.whole()));
            if (g.whole("assetcost") != 0) {
                print_assets_made(world);
            }
            if (k + 1 == g.whole("frames")) {
                std::printf("%s%s", gaze::report(world, made.frame).c_str(), made.report().c_str());
            }
            picture = std::move(made.picture);
            if (asked && last) {
                written::write_cells(folder,
                                     {*rf.scene, rf.cells, rf.region_count, rf.camera, g.whole("cellspixel"),
                                      g.whole("cellstables"), builder, rf.tables, made.frame, counts, made.kept.get()},
                                     world, *asked);
            }
            if (k + 1 == g.whole("frames") && !made.place_list.empty()) {
                std::filesystem::create_directories(rk.word("out"));
                write_npy(rk.word("out") + "/places" + (rk.word("tag").empty() ? "" : "_" + rk.word("tag")) + ".npy",
                          made.place_list, {made.place_list.size() / 6, std::size_t(6)});
            }
        }
        return picture;
    }

    void run_gaze(ReadFrame& rf, const ReadKeys& rk, const GazeKeys& g, gaze::AssetStore& store, GazeRun* run) {
        gaze::Frame& frame = run->frame;
        const std::vector<const UnifiedCell*> cells = cells_of(rf);
        const FieldBuildCounts builder = builder_of(rf, rk, g);
        say_begin("the gaze: the index of space");
        auto t0 = Clock::now();
        run->carrier = std::make_unique<Carrier>(cells);
        Real index = 0;
        for (int k = 0; k < g.whole("frames"); ++k) {
            t0 = Clock::now();
            run->world = std::make_unique<gaze::World>(*run->carrier, builder, g.whole("cutside"), store);
            index = seconds_since(t0);
            say_begin("the gaze: a frame");
            // The Flight read takes the scattered light apart from the rest.
            gaze::GazeCounts counts = counts_of(g, rf.stream);
            counts.history = rk.word("reader") == "flight";
            // Ray and Flight measure the arriving light by lines of their own, which do not find all of it.
            counts.unfound_directions = rk.word("reader") == "flight" || rk.word("reader") == "ray"
                                            ? static_cast<int>(rk.key("unfounddirs"))
                                            : 0;
            frame = gaze::solve_from(*run->world, rf.camera, counts);
            store.let_go(g.whole("keep"));
            std::printf("frame %d: %.3f s, %ld assets made\n", k + 1,
                        static_cast<double>(frame.seconds.measure + frame.seconds.region + frame.seconds.sources +
                                            frame.seconds.light),
                        run->world->counts().assets);
            if (g.whole("assetcost") != 0) {
                print_assets_made(*run->world);
            }
            std::fflush(stdout);
        }
        std::printf("%s", gaze::report(*run->world, frame).c_str());
        say_begin("the gaze: what the read is given");
        t0 = Clock::now();
        run->handed = gaze::hand_to_read(*run->world, frame);
        std::vector<const UnifiedCell*> given = cells;
        for (std::size_t k = 0; k < frame.region.cells.size(); ++k) {
            given[static_cast<std::size_t>(frame.region.cells[k])] = &run->handed.bound[k];
        }
        for (const auto& [c, cell] : run->handed.passed) {
            given[static_cast<std::size_t>(c)] = &cell;
        }
        // The camera's lines that a line of the measurement stands for.
        const Real lines = static_cast<Real>(rf.camera.width) * static_cast<Real>(rf.camera.height) *
                           static_cast<Real>(rk.key("lat") * rk.key("lat") * rk.key("reps")) /
                           static_cast<Real>(std::max(frame.measurement.lines, 1L));
        const fused::MapCounts map_counts = map_counts_of(rk, g, rf.stream);
        run->maps = std::make_unique<fused::LampMaps>(
            map_counts.side > 0 ? gaze::lamps_for_themselves(*run->world, frame, static_cast<int>(rk.key("lampdraws")),
                                                             rk.real("lampnear"))
                                : std::vector<gaze::OwnLamp>{},
            lines, gaze::asked_pieces(run->handed, frame.region), map_counts, &given);
        run->read_carrier = std::make_unique<Carrier>(given);
        if (map_counts.side > 0) {
            const auto start = Clock::now();
            run->maps->make(*run->read_carrier);
            std::printf("%sseconds: lamps' maps %.3f\n", run->maps->report(frame.sources.taken.size()).c_str(),
                        static_cast<double>(seconds_since(start)));
        }
        const auto t1 = Clock::now();
        run->unfound = gaze::unfound_light(*run->read_carrier, run->handed, frame);
        if (run->unfound) {
            long beams = 0;
            for (const gaze::UnfoundLanding& landing : frame.sources.unfound) {
                beams += landing.lines == 4 ? 1 : 0;
            }
            std::printf(
                "light no line of the read finds: %zu landings, %ld of them spread as beams, %zu places, %.3f s\n",
                frame.sources.unfound.size(), beams, run->unfound->arrivals.places.size(),
                static_cast<double>(seconds_since(t1)));
        }
        run->sky = gaze::seen_sky(*run->world, *run->read_carrier, run->handed, frame.region, counts_of(g, rf.stream));
        run->lamps.sky = run->sky.get();
        if (rk.key("lampdraws") > 0) {
            run->lamps.index = &run->world->source_index();
            run->lamps.seen = gaze::seen_lamps(*run->world, frame.region);
        }
        const Real handed = seconds_since(t0);
        const gaze::Frame::Seconds& s = frame.seconds;
        std::printf(
            "seconds: index %.3f; frame %.3f: measurement %.3f, region %.3f, sources %.3f, light %.3f; handed to "
            "the read %.3f\n",
            static_cast<double>(index), static_cast<double>(s.measure + s.region + s.sources + s.light),
            static_cast<double>(s.measure), static_cast<double>(s.region), static_cast<double>(s.sources),
            static_cast<double>(s.light), static_cast<double>(handed));
    }

    Colour mean_of(const std::vector<Real>& v) {
        Colour sum{};
        for (std::size_t k = 0; k + 2 < v.size(); k += 3) {
            sum = sum + Colour{v[k], v[k + 1], v[k + 2]};
        }
        return (Real(3) / static_cast<Real>(v.size())) * sum;
    }

    // The solve, and the read after it.
    LookupPicture solved_and_read(const std::string& name, int w, int h, const ReadKeys& rk, const GazeKeys& g,
                                  gaze::AssetStore& store) {
        const std::string by = g.value.at("by");
        if (rk.word("reader") == "quill" && by != "fused") {
            throw std::invalid_argument(
                "reader=quill is for by=fused alone: its places look out in the frame of the gaze");
        }
        ReadFrame rf;
        GazeRun run;
        ReadInputs inputs;
        if (by == "full") {
            if (g.value.at("groups") != "none") {
                throw std::invalid_argument("groups: the full solve closes none");
            }
            build_read_frame(rf, name, w, h, rk);
            inputs = make_read_inputs(rf, rk, false);
            std::printf("seconds: frame %.3f\n", static_cast<double>(rf.frame->seconds));
        } else {
            if (g.value.at("cells") != "none") {
                rf.tables = std::make_shared<FormulaTables>();
            }
            cut_cells(rf, name, w, h, rk);
            close_named_groups(g, &rf);
            leave_out_passes(g, &rf.cells);
            if (by == "fused") {
                return run_fused(rf, rk, g, store);
            }
            if (g.value.at("apart") != "all") {
                throw std::invalid_argument("apart=rule is for by=fused");
            }
            run_gaze(rf, rk, g, store, &run);
            inputs.scene = &run.handed.scene;
            inputs.solution = &run.handed.solution;
            inputs.known = &run.handed.known;
            inputs.unanswered = &run.handed.unanswered;
            if (rk.word("reader") == "flight") {
                inputs.complement = &run.handed.complement;
            }
            inputs.unfound = run.unfound.get();
            inputs.lamps = &run.lamps;
            inputs.light_maps = run.maps->given();
            inputs.edge = rk.key("edge") != 0;
            inputs.patch_split = static_cast<int>(rk.key("patch"));
        }
        const Carrier& carrier = by == "full" ? rf.carrier() : *run.read_carrier;
        say_begin("the read");
        auto t0 = Clock::now();
        Reader reader(carrier, inputs, make_read_options(rf, rk));
        reader.prepare();
        const Real made = seconds_since(t0);
        t0 = Clock::now();
        LookupPicture picture =
            lookup_render(reader, carrier, rf.camera, static_cast<int>(rk.key("lat")), static_cast<int>(rk.key("reps")),
                          rk.word("cammap") == "lines" ? PencilMode::LINES : PencilMode::RASTER);
        std::printf("seconds: the reader made %.3f, the picture read %.3f\n", static_cast<double>(made),
                    static_cast<double>(seconds_since(t0)));
        if (by == "gaze") {
            std::printf("%s", fused::operations(run.frame, picture, true, run.maps.get()).c_str());
        }
        return picture;
    }

    // Light is never negative; a pixel that is shows an estimate that takes more away than it gave. And it is a number.
    void print_faults(const std::vector<Real>& picture) {
        long negative = 0, none = 0;
        Real worst = 0;
        for (std::size_t k = 0; k + 2 < picture.size(); k += 3) {
            if (!std::isfinite(picture[k]) || !std::isfinite(picture[k + 1]) || !std::isfinite(picture[k + 2])) {
                ++none;
                continue;
            }
            const Real least = std::min({picture[k], picture[k + 1], picture[k + 2]});
            negative += least < 0 ? 1 : 0;
            worst = std::min(worst, least);
        }
        std::printf("pixels with a negative channel: %ld, the worst %.4g; pixels that are no number: %ld\n", negative,
                    static_cast<double>(worst), none);
    }

    // One view: the picture and its files (`suffix` in their names).
    void make_view(const std::string& name, int w, int h, const ReadKeys& rk, const GazeKeys& g,
                   const std::string& suffix, gaze::AssetStore& store) {
        const std::string by = g.value.at("by");
        const LookupPicture picture = solved_and_read(name, w, h, rk, g, store);
        if (rk.word("reader") == "flight") {
            const auto& st = picture.stats;
            std::printf(
                "flight: %lld events took the scattered light by patch, %lld behind a turn too, %lld by the Ray "
                "rule for want of it; %lld were in doubt before the light, %lld took one line's estimate\n",
                static_cast<long long>(st.flight_hits), static_cast<long long>(st.flight_chain),
                static_cast<long long>(st.flight_refused), static_cast<long long>(st.flight_doubted),
                static_cast<long long>(st.flight_by_line));
        }
        if (picture.stats.rows_written > 0) {
            std::printf("the read's rows: %lld written by the cells, %ld read\n",
                        static_cast<long long>(picture.stats.rows_written),
                        picture.stats.lookup_events + picture.stats.segment_rows);
        }
        const Colour mean = mean_of(picture.mean), unknown = mean_of(picture.unknown);
        std::printf("read: %ld look-ups, %ld events not answered, %ld connections (%ld blocked)\n",
                    picture.stats.lookup_events, picture.stats.unknown_events, picture.stats.connections,
                    picture.stats.blocked);
        print_spatial_work(stdout, picture.stats);
        std::printf("means: picture %.6g %.6g %.6g; weight unknown %.4g %.4g %.4g\n", static_cast<double>(mean.x),
                    static_cast<double>(mean.y), static_cast<double>(mean.z), static_cast<double>(unknown.x),
                    static_cast<double>(unknown.y), static_cast<double>(unknown.z));
        print_faults(picture.mean);
        const std::string dir = rk.word("out");
        std::filesystem::create_directories(dir);
        const std::string tag = rk.word("tag");
        const std::string base = dir + "/" + std::filesystem::path(name).stem().string() + "_" + by +
                                 (tag.empty() ? "" : "_" + tag) + suffix;
        write_picture(base, w, h, picture.mean);
        write_picture(base + "_unknown", w, h, picture.unknown);
        write_npy(base + "_error.npy", picture.error,
                  {static_cast<std::size_t>(h), static_cast<std::size_t>(w), std::size_t(3)});
        std::printf("written: %s.npy\n", base.c_str());
    }

    int program_main(int argc, char** argv) {
        numerics_from_args(argc, argv);
        std::vector<std::string> names = key_names();
        for (const KeyInfo& k : gaze_keys()) {
            names.push_back(k.name);
        }
        names.push_back("then");
        const char* const usage = "SCENE WIDTH HEIGHT [by=gaze|full|fused] [quality=fast|normal|fine] "
                                  "[then=SCENE|cam:...]... [key=value ...]";
        Arguments taken;
        GazeKeys g;
        if (!take_arguments(argc, argv, {usage, 3, names}, &taken) || !take_gaze_keys(&taken.keys, &g)) {
            return 2;
        }
        taken.keys.erase("then");
        taken.keys["cutside"] = g.value.at("cutside");
        taken.keys.insert({{"reader", "ray"}, {"order", "0"}, {"arrival", "map"}, {"lampdraws", "16"}});
        // Only a read of split events takes `shell`.
        if (make_read_keys(taken.keys).word("gather") == "split") {
            taken.keys.insert({"shell", "1"});
        }
        ReadKeys rk = make_read_keys(taken.keys);
        long width = 0, height = 0;
        if (taken.positional.size() != 3 || !parse_integer(taken.positional[1], &width) ||
            !parse_integer(taken.positional[2], &height) || width < 1 || height < 1) {
            std::vector<KeyInfo> table = gaze_keys();
            table.insert(table.end(), rk.table.begin(), rk.table.end());
            print_usage(stderr, argv[0], usage, table);
            return 2;
        }
        if (!check_read_keys(rk, stderr, argv[0], usage)) {
            return 2;
        }
        if (rk.word("read") != "lookup") {
            throw std::invalid_argument("render_gaze reads a solved field: read=lookup");
        }
        const int w = static_cast<int>(width), h = static_cast<int>(height);
        if (g.value.at("by") != "full") {
            std::printf("%s\n", g.origin.c_str());
        }
        gaze::AssetStore store;
        std::string name = taken.positional[0];
        make_view(name, w, h, rk, g, "", store);
        int view = 0;
        for (const auto& [key, value] : taken.given) {
            if (key != "then") {
                continue;
            }
            const std::string camera = "cam:";
            if (value.rfind(camera, 0) == 0) {
                rk.keys["cam"] = value.substr(camera.size());
            } else {
                name = value;
                rk.keys.erase("cam");
            }
            std::printf("view %d: %s\n", ++view, value.c_str());
            make_view(name, w, h, rk, g, "_v" + std::to_string(view), store);
        }
        return 0;
    }

}  // namespace

int main(int argc, char** argv) {
    return run_program(program_main, argc, argv);
}
