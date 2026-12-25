// The frame of the gaze (docs/gaze.md): sections 3 to 7 in order, and what the read is given (8).
#pragma once

#include <memory>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

#include "bolt/backend/assembly/assembled.hpp"
#include "bolt/backend/carry/unfound_beam.hpp"
#include "bolt/backend/gaze/drive.hpp"
#include "bolt/backend/gaze/lit_region.hpp"
#include "bolt/backend/lamp/piece_scale.hpp"
#include "bolt/backend/read/front/complement.hpp"
#include "bolt/backend/read/front/places/places.hpp"
#include "bolt/backend/read/front/lamps/sky_seen.hpp"
#include "bolt/backend/solve/solution.hpp"

namespace bolt::gaze {

    struct Frame {
        Measurement measurement;
        Region region;
        Sources sources;
        int sources_begun_at = -1;  // LitRegion
        long pieces_anew = 0;
        Light light;
        bool history = false;        // whether it was made with GazeCounts::history
        int unfound_directions = 0;  // GazeCounts::unfound_directions
        // What each took, the assets it met for the first time included; `sources` what was left of them after the
        // region.
        struct Seconds {
            Real measure = 0, region = 0, sources = 0, light = 0;
        } seconds;
    };

    Frame solve_from(World& world, const CarryCamera& camera, const GazeCounts& counts);
    // The same up to the light: the region that the measurement asks for and what the sources lay on it.
    Frame lit_frame(World& world, Measurement&& measurement, const GazeCounts& counts);

    // The light of a cell by what a read finds again of it (docs/gaze.md 11). A vector is empty where there is nothing.
    struct Arrived {
        // By in-entry: x, before the material.
        std::array<std::vector<Colour>, SOLVED> in;
        // Of the lines of sources without extent, which x does not hold: by in-entry what crossed it, and by private
        // set what they brought to it, before the material and after it.
        std::array<std::vector<Colour>, HISTORIES> crossed;
        std::array<std::vector<std::vector<Colour>>, HISTORIES> incident, landed;
        // By private set, after the material: all light that leaves by the unknown but the cell's own first emission,
        // p + (I - M)^-1 M e_p. All of it is scattered.
        std::vector<std::vector<Colour>> leaving;
    };
    // By cell in the solve; of a frame made with GazeCounts::history.
    std::map<int, Arrived> arrived(World& world, const Frame& frame);
    // Of one of them, whose light by unknown (light_on) is `light`.
    Arrived arrived_in(const Asset& asset, const Frame& frame, int cell, const CellLight& light);

    // The frame in the form the read takes: every cell of the carrier in its order, a cell that is
    // not in the solve with no entries; and `known`, by cell (ReadInputs::known). The products the read's
    // rows name are made here by the callbacks of the cells in the solve. No differences are given (d_pos
    // and d_dir are empty), so no line of the read is stopped by them.
    struct Handed {
        AssembledScene scene;
        FieldSolution solution;
        std::vector<char> known;
        // What nothing asked for in the cells that are partly known (ReadInputs::unanswered).
        FieldSolution unanswered;
        // The cells in the solve, in the order of Region::cells, as their assets are bound to their entries and at
        // this frame's place: the read's carrier holds these in the place of the world's.
        std::vector<UnifiedCell> bound;
        // Beside them the cells that are not, of which the frame has asked for an asset: a line of the read that goes
        // through one is answered as the frame's own lines were.
        std::vector<std::pair<int, UnifiedCell>> passed;
        // Of a frame made with GazeCounts::history: the scattered light by patch, for the Flight read
        // (docs/implementation.md 6); else no cells.
        front::Complement complement;
    };
    Handed hand_to_read(World& world, const Frame& frame);
    // Its two parts. The cells need no light: the scene, `known` (a cell that is only partly known is not told apart
    // yet) and the bound cells. The light, once it is driven: the solution of all cells, and what a read makes of it
    // (products, `unanswered`, the scattered light) of those that `wanted` says (by cell; null: all). The solution is
    // by cell (FieldSolution::by_cell) and asks the frame and the world's assets, which must outlive it.
    Handed hand_cells(World& world, const Region& region);
    void hand_light(World& world, const Frame& frame, const std::vector<char>* wanted, Handed* handed,
                    const std::vector<char>* apart = nullptr);
    // Of the record of scattered light in it (Handed::complement), what the region alone says, before any light: by the
    // same formula.
    front::ScatteredBefore scattered_before(World& world, const Region& region);

    // The light no line of a read finds (carry/unfound.hpp), of the cells in the solve where a line of the measurement
    // has a broad event, as the frame's own lines brought it; null where there is none. `carrier`: the read's, with the
    // cells of Handed::bound.
    std::unique_ptr<Unfound> unfound_light(const Carrier& carrier, const Handed& handed, const Frame& frame);
    // The same as it was laid, in the numbering of the cells handed; it needs no solution.
    UnfoundDeposits unfound_deposits(const Carrier& carrier, const Handed& handed, const Frame& frame);

    // By cell in the solve that sends light on as lines: the lines that the demand on its in-entries asks for, one for
    // `line_price` of it (docs/gaze.md 7); and by the share that leaves as lines, sharp ones and those of lobes.
    struct LinesToTurn {
        Real all = 0, by_rays = 0;
    };
    std::map<int, LinesToTurn> lines_to_turn(World& world, const Region& region, Real line_price);

    // By cell in the solve: the cells of the lamps that its asked entries saw, first in a look or by a line that was
    // not turned, ascending. A lamp that is missing may be seen all the same.
    std::unordered_map<int, std::vector<int>> seen_lamps(const World& world, const Region& region);

    // A lamp that a read takes for itself, and at how many of the measurement's broad events.
    struct OwnLamp {
        int cell = -1;
        long events = 0;
    };

    // The lamps with extent whose light the solve took and a read takes each for itself (ReadOptions::lamp_draws,
    // lamp_near): all of them, at every event, where the world has no more than `draws` (0: every lamp is), else those
    // that span `near` of the hemisphere at the place of an event, with the number of those. Ascending.
    std::vector<OwnLamp> lamps_for_themselves(const World& world, const Frame& frame, int draws, Real near);
    // The same at given places of events, of the lamps `taken`.
    std::vector<OwnLamp> lamps_for_themselves(const World& world, const std::set<int>& taken,
                                              const std::vector<Vec3>& places, int draws, Real near);

    // The pieces of the faces asked, and the extent of the cells in the solve: what the lamps' maps are sized by.
    PieceScale asked_pieces(const Handed& handed, const Region& region);

    // By cell in the solve: the sky that the looks of its asked entries met, and what may have come of it through a
    // cell they saw. `rows` of the parts: the directions that the looks of a face tell apart from one horizon to the
    // other. The carrier is the read's.
    std::unique_ptr<const front::SkySeen> seen_sky(const World& world, const Carrier& carrier, const Handed& handed,
                                                   const Region& region, const GazeCounts& counts);

    // The pieces of the cells in the solve that send scattered light, their own reflection and the glow of a shade, for
    // the Quill read. The world and the frame must outlive it.
    // `turned`: the light that a cell only turns counts for a place too, so those that send none of their own are among
    // them.
    front::NamedPieces bright_pieces(World& world, const Frame& frame, bool turned);

    // The counters of section 9, as text, one a line.
    std::string report(World& world, const Frame& frame);

}  // namespace bolt::gaze
