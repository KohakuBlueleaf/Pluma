// Places on the surfaces look out on the solved light, and the events of the camera's lines read those near them
// (docs/read_halves.md 4d): the scattered light of the Quill read.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "bolt/backend/read/front/lamps/open_sky.hpp"
#include "bolt/backend/carry/camera.hpp"
#include "bolt/backend/read/front/light.hpp"
#include "bolt/backend/read/front/record.hpp"
#include "bolt/backend/read/front/scattered.hpp"

namespace bolt::front {

    class World;
    class MirroredLamps;

    // The events whose scattered light is still to come, and where in a record it belongs.
    struct OpenPlaces {
        struct At {
            // The places in Record::light and Record::unknown that are kept for it.
            std::uint32_t light = 0, unknown = 0;
            int cell = -1;
            Answer answer;
            // The point and the normal on the side met, in the world; the line's weight there, and the length of its
            // way.
            Vec3 point{}, normal{};
            Colour weight{};
            Real travelled = 0;
            // The pixel, and whether it is of the first repetition.
            int pixel = -1;
            bool first = true;
            // Whether an event, a mirror, glass or a lobe, sent the line on before it came here.
            bool turned = false;
            // The lamps in flat mirrors that it has asked for itself, or null.
            const MirroredLamps* images = nullptr;
            // Behind a turn: the runs of the lines it sent, whose rows are kept for the Ray rule.
            std::size_t first_run = 0, last_run = 0;
            // Behind a turn: what there is to read of the scattered light by patch (Record::scattered), -1: nothing.
            std::int32_t scattered = -1;
            // Where the places may bring the light of the sky: its connections to it, left out if one covers it.
            OpenSky::At* sky() const { return sky_of == nullptr ? nullptr : &sky_of->events[sky_at]; }
            OpenSky* sky_of = nullptr;
            std::size_t sky_at = 0;
        };
        std::vector<At> events;

        std::size_t bytes() const { return events.size() * sizeof(At); }
    };

    // The pieces of the cells' faces that a place may name, brightest first, by what the solve says of them.
    struct NamedPieces {
        struct Piece {
            int cell = -1, piece = -1;
            // The largest channel of the scattered radiance that leaves it, over its directions.
            Real brightest = 0;
        };
        std::vector<Piece> pieces;
        // The largest channel of the radiance of piece k toward a point, by the square that holds the direction from
        // its middle; negative where the point is not before its face.
        std::function<Real(std::size_t k, Vec3 x)> toward;
        // The directions from x to n points of piece k, evenly by solid angle in a pattern turned by `turn` (three
        // numbers of [0, 1)), and that solid angle.
        std::function<Real(std::size_t k, Vec3 x, int n, Vec3 turn, std::vector<Vec3>* directions)> join;
    };

    // Of a line of a look: the way to its first event, or infinity, and the share of its weight that goes on from
    // there.
    struct LookTurn {
        Real way = 0, goes_on = 0;
        // Of what it brings the light of the sky, where nothing had turned it (ReadOptions::sky_by_places).
        Colour sky{};
    };

    // An end of a line of a look that nothing had turned: the line, the steps of the record that say what it brings
    // from there on (the row that is read there, and what the event's lines that go on met), and the piece it entered
    // the cell by.
    struct LookEnd {
        std::uint32_t line = 0, first = 0, last = 0;
        int cell = -1, piece = -1;
    };

    struct PlaceCounts {
        // A place looks along side x side directions.
        int side = 0;
        // Into how many parts the lattice falls of which a place of the fine levels takes one: 1, 2 or 4.
        int cosets = 0;
        // The share of its mean distance that a place is read within, and the least cosine between the normals.
        Real reach = 0, facing = 0;
        // It is read this many pixels far at the least, however near its surroundings are.
        Real least_pixels = 0;
        // The step in percent of a place's mean that a direction may print before its piece is named, and the lines
        // of a place to all its named pieces together.
        Real named = 0;
        int named_lines = 0;
        // Which shift of the lattice, one for the whole picture.
        int shift = 0;
        // Whether a cell that says a response by functions of the cosine (RayPart::by_cosine) is taken at its word.
        bool by_cosine = true;
    };

    struct PlaceReport {
        long events = 0, places = 0, lost = 0, lines = 0, segments = 0, links = 0, responses = 0;
        // The places of the fine levels that looked along all directions, for much is turned close by them.
        long whole = 0;
        // Those that bring the light of the sky.
        long under_sky = 0;
        // The events that read some places by functions of the cosine, and how many functions there are.
        long by_cosine = 0, functions = 0;
        // The pieces joined, those too many, the places with some, and their lines.
        long named = 0, unnamed = 0, naming = 0, named_lines = 0;
        // The places made after the last level, for events that were left open, and the rounds of it; the places that
        // look along a part of the directions; the events behind a turn, and of those that no place covers
        // the ones that take the scattered light by patch, their own lines, or neither, for the record has no answer.
        long again = 0, rounds = 0, fine = 0, turned_events = 0, by_patch = 0, by_lines = 0, unread = 0;
        std::size_t bytes = 0;
        // What each part took: whether the events are covered, the first look of the candidates, the choice among them,
        // the rest of the looks, the bound, the index, the named pieces, and the events that read the places.
        struct Seconds {
            Real open = 0, first = 0, choose = 0, rest = 0, bound = 0, index = 0, name = 0, read = 0;
        } seconds;
        // How often some places looked out together.
        long turns = 0;
        // By level, from the coarsest, and of later repetitions: the places made.
        std::vector<long> by_level;
        std::string text() const;
    };

    // `scattered`: the scattered light by patch, for the events behind a turn that no place covers.
    // Chooses the places among the events of all blocks, lets them look out, and puts the scattered light of every
    // event into the records. `open` and `records` are by block. `made`: filled with the places as (pixel, x, y, z,
    // radius, fine), or null.
    PlaceReport light_by_places(const World& world, const Light& light, const Carrier& cells, const CarryCamera& camera,
                                const PlaceCounts& counts, const NamedPieces& bright, const Scattered& scattered,
                                const std::vector<OpenPlaces>& open, std::vector<Record>* records, ReadStats* stats,
                                std::vector<Real>* made);

}  // namespace bolt::front
