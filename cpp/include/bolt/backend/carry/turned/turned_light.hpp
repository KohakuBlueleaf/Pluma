// The light of lamps by one or more turns, all of them sharp, up to the first event with a width, sent from points of
// the lamps in tiles that share their corners (docs/read_halves.md 3c).
#pragma once

#include <memory>
#include <vector>

#include "bolt/backend/assembly/assembled.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/turned/turned_beams.hpp"
#include "bolt/backend/carry/unfound/unfound_beam.hpp"
#include "bolt/backend/carry/unfound/unfound_light.hpp"

namespace bolt {

    struct TurnedCounts {
        // A sharp branch that carries less than this share of its tile's light goes on by a draw (carry/goes_on.hpp).
        Real branch_target = 0.0;
        // The most events and answers of a path.
        int max_events = 0, max_steps = 0;
        // Whether the events have the lamps in one flat mirror by themselves (ReadOptions::lamps_in_mirrors).
        bool mirror_images = false;
        // Whether TurnedLight::landings and `crossings` are wanted.
        bool landings = false;
    };

    struct TurnedWork {
        // The tiles of the sheets, how many tiles were divided, how many more would have been had their light been
        // worth it, and the lines sent for all their middles and corners.
        long long tiles = 0, divided = 0, last = 0, lines = 0, answers = 0;
        // Where light was laid between four corners, and where it was the line's alone.
        long long beams = 0, singles = 0;
    };

    struct TurnedLight {
        std::vector<TurnedBeam> beams;
        // What no four corners brought: laid on the patches where its lines landed.
        UnfoundDeposits rest;
        // The sums of both, the flux that arrives.
        Colour in_beams{}, in_rest{};
        // By sheet: how far the part of the lamp that its point stands for moves the places where its tiles land, over
        // how wide they land there, the mean by their light (0: none landed).
        std::vector<Real> moved;
        // By sheet: the light that landed.
        std::vector<Colour> landed;
        // By sheet: the light, in its largest channel, whose tile's line met first what turns it.
        std::vector<Real> reached;
        // The light by the tiles' own lines, each the line of one tile at its first event with a width; and the
        // in-entries (AssembledScene::numbering) they crossed on their last way there. By the number of the sheet.
        struct Landing {
            int sheet = -1;
            LightAt at;
            Colour flux{};
            // Of a source without extent by a lobe: the radiance, over the weight of the line, that a line back to the
            // lobe finds there (what a lamp with an extent has of its own).
            Real seen = 0;
        };
        struct Crossing {
            int sheet = -1, entry = -1;
            Colour flux{};
        };
        std::vector<Landing> landings;
        std::vector<Crossing> crossings;
    };

    // What the lines ask of every cell of a scene, made once for sheets that are sent in rounds.
    class TurningScene {
    public:
        TurningScene(const Carrier& carrier, const AssembledScene& scene, bool mirror_images);
        ~TurningScene();
        TurningScene(const TurningScene&) = delete;
        TurningScene& operator=(const TurningScene&) = delete;

        struct Parts;
        const Parts& parts() const { return *parts_; }

    private:
        std::unique_ptr<const Parts> parts_;
    };

    // Each sheet is one point of a lamp, or a source without extent, over one cell that turns light
    // (lamp/turning_sheets.hpp); its cells are the tiles. The first
    // goes by the scene's `mirror_images`, not by that of the counts.
    TurnedLight turned_light(const TurningScene& scene, const std::vector<UnfoundSheet>& sheets,
                             const TurnedCounts& counts, TurnedWork* work = nullptr);
    TurnedLight turned_light(const Carrier& carrier, const AssembledScene& scene,
                             const std::vector<UnfoundSheet>& sheets, const TurnedCounts& counts,
                             TurnedWork* work = nullptr);

}  // namespace bolt
