// What groups of neighbouring camera events know of the lamps by proof (docs/implementation.md 7.1, "What neighbours
// know of a lamp"): which they see whole, which not at all, and which in part, the only ones they send lines to.
#pragma once

#include <array>
#include <map>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/read/connect.hpp"
#include "bolt/backend/read/front/lamps/blockers.hpp"
#include "bolt/backend/read/front/lamps/even_lamp.hpp"
#include "bolt/backend/read/front/lamps/known_sky.hpp"
#include "bolt/backend/read/front/landing.hpp"
#include "bolt/backend/read/front/lamps/mirrored_lamps.hpp"

namespace bolt::front {

    class KnownLamps;

    // The camera events of a tile of pixels on one plane of a cell, and the lamps they have light of. A lamp that is
    // governed (KnownLamps::governs) and in neither list gives them none.
    struct LampGroup {
        struct Whole {
            int cell = -1;
            const std::vector<EvenFlat>* flats = nullptr;
        };
        // A lamp seen in part, or a branch of the index (`cell` -1) of which nothing is known. `seen`: the faces of the
        // events' cell saw it. `flats`: where they are all its light, else null.
        struct Rest {
            int node = -1, cell = -1;
            bool seen = false;
            const std::vector<EvenFlat>* flats = nullptr;
            Trial trial = Trial::NONE;
        };
        const KnownLamps* of = nullptr;
        int cell = -1;
        // The rectangle about the events: its plane, and its sides along u and v from the point.
        Vec3 point{}, normal{}, u{}, v{};
        Vec2 lo{}, hi{};
        long events = 0;
        std::vector<Whole> whole;
        std::vector<Rest> rest;
        // The lamps in flat mirrors that may bring light to one of the events.
        std::vector<LampImage> images;
        SkyOfGroup sky;
    };

    // Lines of the groups' own, whose numbers nothing else uses (docs/implementation.md 7.1).
    struct GroupTrials {
        // The draws of a source on the edge of a shadow, by which a group tries whether one passes; below 2: none
        // is tried. `each_lamp`: an event takes every lamp for itself, and so the lamps are tried and not the sun
        // alone.
        int edge_draws = 0;
        bool each_lamp = false;
        // Of so many lines that its events send to the sky one goes to look for the openings; 0: none does.
        int sky_one_in = 0;
    };

    class KnownLamps {
    public:
        // `tile`: the pixels a side of a tile. `spent`: how many lamps an event may take (0: all), and so how long a
        // list is. `sky_rows`: of the grid of the sky's parts, 0: the sky is not asked; `sky_draws`: the lines an
        // event sends to it. `mirror_images`: whether the groups are told of lamps in flat mirrors. `trials`: what they
        // try by lines of their own. The carrier, and the index where there is one, must outlive it.
        KnownLamps(const Carrier& carrier, const SourceIndex* index, int tile, int spent, int sky_rows, int sky_draws,
                   bool mirror_images = true, GroupTrials trials = {});
        KnownLamps(const KnownLamps&) = delete;
        KnownLamps& operator=(const KnownLamps&) = delete;

        // Of the landings of a picture `width` pixels wide with `lines` lines a pixel, each of `block` pixels in their
        // order: names the group of each event (Landed::group). `seen`: LampIndex::seen, or null. On all threads.
        void learn(std::vector<Landing>& landings, int width, int lines, int block,
                   const std::unordered_map<int, std::vector<int>>* seen);
        // Names the groups of the events of a line of the pixel that landed later.
        void recognise(int pixel, Landing& landing) const;

        // Whether the lists speak of the source of that cell.
        bool governs(int cell) const { return governed_[static_cast<std::size_t>(cell)] != 0; }
        const SourceIndex& index() const { return *index_; }
        // The images the groups are told of, or null where the world has none.
        const MirroredLamps* mirrored() const { return mirrored_.get(); }
        // By tile, row by row.
        const std::vector<std::vector<LampGroup>>& groups() const { return groups_; }
        // What the groups are told of the sky by, or null.
        const KnownSky* sky() const { return sky_.get(); }

        // By lamp: how many events see it in part, all of them or where it spans `share` of the hemisphere; and the
        // places of the events that are in no group.
        std::map<int, long> in_part(bool all, Real share) const;
        const std::vector<Vec3>& alone() const { return alone_; }
        std::string report() const;

    private:
        // Groups and their events; pairs of a group and a lamp.
        struct Counts {
            long long groups = 0, events = 0, whole = 0, hidden = 0, dark = 0, part = 0;
            // Of the sky's parts, those seen whole and in part; the groups that see the sun whole, and in part.
            long long sky_whole = 0, sky_part = 0, sun_whole = 0, sun_part = 0;
            // Pairs of a group and an image it may see.
            long long images = 0;
            // Pairs of a group and a source in part that were tried, the edges found, those beside one, and the lines.
            long long tried = 0, edges = 0, beside = 0, trial_lines = 0;
            // The lines that looked for openings to the sky, and those that came through.
            long long sky_lines = 0, sky_found = 0;
            void add(const Counts& o);
        };
        // The events of a wide tile, and the groups they are in, there and in its tiles.
        class Tile;
        // What a group knows of a lamp or of a branch.
        enum class Known { WHOLE, NONE, PART };
        // The lists of a group; `wider`, with what was counted for it: a group that holds it, or null. What is settled
        // for that one is so for this one, and only what it knew in part is asked.
        Counts list_lamps(LampGroup* group, const LampGroup* wider, const Counts& of_wider,
                          const std::vector<int>* seen) const;
        void ask_sky(LampGroup* group, const LampGroup* wider) const;
        void count_sky(const LampGroup& group, Counts* counts) const;
        Known of_lamp(const LampGroup& group, const std::vector<Vec3>& corners, int cell, bool* dark) const;
        bool nothing_of(const LampGroup& group, const std::vector<Vec3>& corners, int node, bool* dark) const;
        // Tells the groups whose trial was even of an edge in a tile beside theirs, `wide` tiles in a row.
        void look_beside(int wide);
        // Tells each group where the lines of its own and of the tiles around found the sky.
        void share_openings(int wide);
        const LampGroup* find(int pixel, const Landed& at) const;
        bool may_join(const Landed& at) const;

        const Carrier& carrier_;
        std::unique_ptr<const SourceIndex> own_index_;
        const SourceIndex* index_;
        Blockers blockers_;
        std::unique_ptr<const MirroredLamps> mirrored_;
        std::unique_ptr<const KnownSky> sky_;
        const int tile_, sky_draws_;
        const GroupTrials trials_;
        const Connector connector_;
        std::vector<int> place_of_;  // by cell: its source in the connector, -1: none
        std::size_t longest_ = 0;
        int width_ = 0;
        // By cell, the last the corners of the box about its polygons; by branch of the index how many lamps it holds.
        std::vector<char> governed_;
        std::vector<std::vector<EvenFlat>> flats_;
        std::vector<std::array<Vec3, 8>> boxes_;
        std::vector<int> held_;
        std::vector<char> passes_;  // whether a closed node is in it
        // By tile.
        std::vector<std::vector<LampGroup>> groups_;
        std::vector<Vec3> alone_;
        Counts counts_;
    };

}  // namespace bolt::front
