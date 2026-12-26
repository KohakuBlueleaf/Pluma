// Places on the surfaces look out on the solved light, and the events of the camera's lines read those near them
// (docs/read_halves.md 4d): the scattered light of the Quill read.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "bolt/backend/read/front/lamps/open_sky.hpp"
#include "bolt/backend/carry/camera.hpp"
#include "bolt/backend/read/front/light.hpp"
#include "bolt/backend/read/front/places/lit_patches.hpp"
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

    // Of a line of a look: the way to its first event, or infinity, and the share of its weight that goes on from
    // there.
    struct LookTurn {
        Real way = 0, goes_on = 0;
        // Of what it brings the light of the sky, where nothing had turned it (ReadOptions::sky_by_places).
        Colour sky{};
    };

    // Where a line of a look came to a broad event with nothing in its way that turned it: the cell, its place there
    // (Answer::place; -1: it came to none), the point and the surface's normal, in the world.
    struct LookEnd {
        int cell = -1, place = -1;
        Vec3 point{}, normal{};
    };

    struct PlaceCounts {
        // A place has side x side lines: half look along the directions of a lattice, half go to patches with light.
        int side = 0;
        // Into how many parts the lattice falls of which a place of the fine levels takes one: 1, 2 or 4.
        int cosets = 0;
        // The share of its mean distance that a place is read within, and the least cosine between the normals.
        Real reach = 0, facing = 0;
        // It is read this many pixels far at the least, however near its surroundings are.
        Real least_pixels = 0;
        // The most, in percent, that one direction of the lattice may stand for in what an event takes: where its
        // response has a narrower lobe the event asks for the sky itself.
        Real direction_share = 0;
        // Which shift of the lattice, one for the whole picture.
        int shift = 0;
        // Whether a cell that says a response by functions of the cosine (RayPart::by_cosine) is taken at its word.
        bool by_cosine = true;
    };

    struct PlaceReport {
        long events = 0, places = 0, lines = 0, segments = 0, links = 0, responses = 0;
        // The places of the fine levels that looked along all directions, for much is turned close by them.
        long whole = 0;
        // Those that bring the light of the sky.
        long under_sky = 0;
        // The events that read some places by functions of the cosine, and how many functions there are.
        long by_cosine = 0, functions = 0;
        // The patches with light, the lines sent to them, and those that came to the very point.
        long patches = 0, sent = 0, reached = 0;
        // The places that
        // look along a part of the directions; the events behind a turn, and of those that no place covers
        // the ones that take the scattered light by patch, their own lines, or neither, for the record has no answer.
        long fine = 0, turned_events = 0, by_patch = 0, by_lines = 0, unread = 0;
        std::size_t bytes = 0;
        // What each part took: the line of every event, their means, whether the events are covered, the choice of the
        // places, their looks, the patches weighed and the lines to them, what the events ask
        // of the places (the sky, the sums over the cosine), and the events that read them.
        struct Seconds {
            Real ways = 0, mean = 0, open = 0, choose = 0, look = 0, weigh = 0, sent = 0, ready = 0, read = 0;
        } seconds;
        // By level, from the coarsest, and of later repetitions: the places made.
        std::vector<long> by_level;
        std::string text() const;
    };

    // `scattered`: the scattered light by patch, for the events behind a turn that no place covers.
    // Chooses the places among the events of all blocks, lets them look out, and puts the scattered light of every
    // event into the records. `open` and `records` are by block. `made`: filled with the places as (pixel, x, y, z,
    // radius, fine), or null.
    PlaceReport light_by_places(const World& world, const Light& light, const Carrier& cells, const CarryCamera& camera,
                                const PlaceCounts& counts, const LitPatches& patches, const Scattered& scattered,
                                const std::vector<OpenPlaces>& open, std::vector<Record>* records, ReadStats* stats,
                                std::vector<Real>* made);

}  // namespace bolt::front
