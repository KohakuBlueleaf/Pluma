// The front half's questions to the world (docs/read_halves.md, FRONT A), in two steps: a camera line LANDS, followed
// through mirrors and glass to its first broad events; and its events are SERVED: the lamps' light there is taken, and
// the lattice of continued lines is followed to the places where the solution is to be read. Neither has a solution.
#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <vector>

#include "bolt/backend/carry/turned/sharp_turns.hpp"
#include "bolt/backend/carry/turned/turned_beams.hpp"
#include "bolt/backend/read/front/lamps/group_beams.hpp"
#include "bolt/backend/carry/turned/turned_pairs.hpp"
#include "bolt/backend/read/front/complement.hpp"
#include "bolt/backend/read/front/lamps/lamps.hpp"
#include "bolt/backend/read/front/landing.hpp"
#include "bolt/backend/read/front/lamps/open_sky.hpp"
#include "bolt/backend/read/front/places/places.hpp"
#include "bolt/backend/read/front/record.hpp"
#include "bolt/backend/read/reader.hpp"

namespace bolt::front {

    // What stands beside the cells when the world is asked. Each must outlive the questions.
    struct WorldInputs {
        // The entries of the cells, which name where a line crosses a face, for the control; null: there is none.
        const AssembledScene* scene = nullptr;
        const LightMaps* maps = nullptr;
        // The frame's channels, or none.
        const Channels* channels = nullptr;
        // By cell: 1 where the cell can write a row on its unknowns (ReadInputs::known); null: every cell. Another is
        // asked for its lines alone, and the weight it was to be read with is noted.
        const std::vector<char>* known = nullptr;
        // The lamps by place (ReadInputs::lamps), or none.
        const LampIndex* lamps = nullptr;
        // Some light arrives that no line can find (ReadInputs::unfound): the row of an event whose arrival the lines
        // replace is kept, to be read on that light alone.
        bool unfound = false;
        // Where that light comes from, by patch of the sides held by squares; there the event is asked for its response
        // toward each place, and its row is not kept.
        const ArrivalPlaces* arrivals = nullptr;
        // The light of lamps by the way SHARP to an event (way.hpp) comes from their side, as part of that light, for
        // the `pairs` of a lamp and the cell that turns its light first: a line that meets it so leaves it out
        // (docs/read_halves.md 3c). Null while the lines land, for it is not known yet: Landing::undecided.
        bool lamps_turn = false;
        const TurnedPairs* pairs = nullptr;
        // Where that light comes between four corners; an event under it is asked for its response at once.
        const TurnedBeams* beams = nullptr;
        // The same by groups of events (Landed::group), or null.
        const GroupBeams* group_beams = nullptr;
        // Whether the rows that the cells write for a landing line are kept as questions (Landing::questions).
        bool asks = false;
        // The cell of a number as it is to be asked, where that is not the carrier's own (one that is made ready at the
        // first question); empty: the carrier's. What it throws ends the line.
        std::function<const UnifiedCell&(int cell)> cells{};
        // Flight, when the lines are served: which cells have a record of the scattered light and which of its states
        // may be open; null: no cell has one. And whether it is known that no light turns anywhere in the world: no
        // line is sent for it then.
        const ScatteredBefore* scattered = nullptr;
        bool nothing_turns = false;
    };

    // What the first repetition of a line keeps for the others where they meet the same event by the same answer: that
    // event, and what of its light no number was drawn for.
    struct KeptEvent {
        RepeatedEvent event;
        int cell = -1;  // -1: nothing is kept, and every repetition lands anew
        Lamps::Fixed fixed;
        const LampGroup* group = nullptr;
        bool in_doubt = false, places_drawn = false;
    };

    class World {
    public:
        // Reads of `options` the counts of lines, points and events, and whether a continued line has a control.
        World(const Carrier& carrier, const WorldInputs& inputs, const ReadOptions& options);
        World(const World&) = delete;
        World& operator=(const World&) = delete;

        // The cells as they are asked (WorldInputs::cells); empty: the carrier's.
        const std::function<const UnifiedCell&(int cell)>& cells() const { return in_.cells; }
        // Follows the camera's line of key `line`, repetition `rep`, from its first meeting to its camera events, and
        // appends it to `landing`. Of the inputs it takes the maps, the channels, `known`, whether the lamps are taken
        // by place, and `unfound`; not what a solve saw or laid (LampIndex::seen and sky, `arrivals`). Where `known` is
        // not given yet every cell writes its rows, and those of a cell that turns out not to be known are left out
        // when the line is served.
        void land(const FirstMeeting& meeting, std::uint64_t line, int rep, Landing& landing, ReadStats& stats) const;
        // The light of the events of one landed line, and their continued lines: the whole line appended to `record`.
        // Counts go to `stats`; a line's share there is that of a line no control stopped.
        // With `later` the connections to the broad part of the sky are left out, and noted there with the places kept
        // for them.
        // `keep`: filled with what later repetitions of the line need not do again (Flight).
        void serve(const Landing& landing, std::size_t line, Record& record, ReadStats& stats, OpenSky* later = nullptr,
                   KeptEvent* keep = nullptr) const;
        // The same for Quill: the scattered light of the events is left out and noted in `places`.
        void serve_quill(const Landing& landing, std::size_t line, Record& record, ReadStats& stats, OpenSky* later,
                         OpenPlaces* places) const;
        // Whether the places bring the turned light (ReadOptions::turned_by_places).
        bool turned_by_places() const { return options_.turned_by_places; }
        // And the light of the sky (ReadOptions::sky_by_places).
        bool sky_by_places() const { return options_.sky_by_places; }
        // The lines of a place along `directions` (world), and what is common to them: the regions they enter first.
        // `numbers`: of each, by which what is drawn on its way is keyed; empty: their places in the list.
        class LookLines;
        std::shared_ptr<const LookLines> look_lines(const OpenPlaces::At& from, const std::vector<Vec3>& directions,
                                                    const std::vector<int>& numbers) const;
        // Some of them, from `begin` to `end`, are followed: one line of `record` each, which holds what they read of
        // the solved light behind a broad event and nothing else.
        // `ends`: of each where it came to. `turned`: of each its first turn; may be null.
        void look_out(const LookLines& lines, std::size_t begin, std::size_t end, Record& record,
                      std::vector<LookEnd>* ends, std::vector<LookTurn>* turned, ReadStats& stats) const;
        // The line of an event along `direction` for its way alone, which asks no light: 1 over the way to where it is
        // turned or ends, by the weight that does. `number` as in `look_lines`.
        Real nearness(const OpenPlaces::At& from, Vec3 direction, int number, ReadStats& stats) const;
        // Repetition `rep` of the line of key `line`, whose first kept an event: served without landing again.
        // `sky`: what is proven of the sky for its first event, or null.
        void serve_again(const KeptEvent& kept, std::uint64_t line, int rep, const SkyEvent* sky, Record& record,
                         ReadStats& stats, OpenSky* later = nullptr) const;
        // Makes those connections, by a world that knows where the sky stands open (LampIndex::sky).
        void sky(const OpenSky& open, Record& record, ReadStats& stats) const;

    private:
        struct Packet;
        class Walk;
        class Landings;
        class Service;
        class FlightService;
        class QuillService;
        class PlaceLook;
        class WayLook;
        void serve_flight(const Landing& landing, std::size_t line, Record& record, ReadStats& stats, OpenSky* later,
                          KeptEvent* keep, const KeptEvent* kept) const;
        // Whether the cell has a record of the scattered light.
        bool has_scattered(int cell) const;

        const Carrier& carrier_;
        WorldInputs in_;
        ReadOptions options_;
        Lamps lamps_;
        // By cell: what finds the entry of a crossing (none for a cell with no entries).
        std::vector<std::unique_ptr<EntryLocator>> locators_;
        // What turns a line at an event.
        SharpTurns turns_;
        // The empty space's cell, or -1.
        int empty_ = -1;
        // The most events a path has.
        int event_limit_ = 0;
        // Flight; by cell the set of the product that a row names its arriving states by, -1: none.
        bool flight_ = false;
        // Whether an event keeps the question of its scattered light.
        bool asks_scattered_ = false;
        std::vector<int> arriving_set_;
    };

}  // namespace bolt::front
