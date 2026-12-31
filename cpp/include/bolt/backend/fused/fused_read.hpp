// The gaze and the read in one frame (docs/gaze.md 12): the beams of view are followed from the camera once. Where they
// land stand records; the solve serves them in its own steps, and the picture is made from the records alone.
#pragma once

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "bolt/backend/fused/lamp_maps.hpp"
#include "bolt/backend/fused/turned_lines.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/flight_read.hpp"
#include "bolt/backend/read/front/heard.hpp"
#include "bolt/backend/read/front/lamps/known_lamps.hpp"
#include "bolt/backend/read/front/lamps/sky_seen.hpp"
#include "bolt/backend/read/front/places/places.hpp"
#include "bolt/backend/read/reader.hpp"

namespace bolt::fused {

    // What a read counts: its own counts, `lattice` x `lattice` beams a pixel of one line each, `reps` repetitions, how
    // its lamps' maps are read (ReadInputs) and how many there are.
    struct ReadCounts {
        ReadOptions options;
        int lattice = 1, reps = 1;
        bool edge = true;
        int patch_split = 0;
        // Whether the camera's lines find their first cells by a raster of the triangles that cells lend.
        bool raster = true;
        MapCounts maps;
        TurnedLampCounts turned;
        front::PlaceCounts places;  // for Quill
        // Whether Flight keeps what it did (FusedRead::kept).
        bool keep = false;
    };

    // What the Flight read of a frame did, step by step, for whoever holds another realisation of it against this one
    // (docs/implementation/cell_files.md); the first repetition's.
    struct KeptRead {
        // By block of 64 pixels: where the beams landed, their records, and what was told while they were served.
        std::vector<front::Landing> landings;
        std::vector<front::Record> records;
        std::vector<front::Heard> heard;
        // The groups of the events. (Its lists, polygons and mirrors stay good, not what it asks the cells for.)
        std::unique_ptr<const front::KnownLamps> known;
        std::unordered_map<int, std::vector<int>> lamps_seen;
        // Where the sky stands open, by cell of an event, and the grid of its parts.
        std::vector<front::SkySeen::Told> sky_seen;
        BroadParts sky_seen_parts;
        // By cell, the scattered light by arriving state, and all light: that arrives, and that lines laid on the
        // squares of a side (the products "arrival_field" and "leaving_landed").
        front::Complement scattered;
        std::vector<std::vector<Colour>> arriving, leaving;
        // The light that no line of an event finds, where the frame has some.
        std::unique_ptr<const Unfound> unfound;
        std::vector<KeptChart> charts;
        KeptCalibration calibration;
    };

    struct Seconds {
        // The beams land and ask; the region, and the sources on it; what the events know of the lamps, and the
        // lamps' maps, and their turned light; the records are served; the light is driven; it is handed over, the
        // records get the light of the sky, and they are read.
        Real land = 0, ask = 0, region = 0, sources = 0, known = 0, maps = 0, turned = 0, serve = 0, light = 0,
             hand = 0, sky = 0, places = 0, read = 0;
        Real whole() const {
            return land + ask + region + sources + known + maps + turned + serve + light + hand + sky + places + read;
        }
    };

    struct FusedRead {
        LookupPicture picture;
        gaze::Frame frame;
        // By the clock on the wall, and what all threads used of processors meanwhile (its `region` with the sources,
        // which are laid beside the waves).
        Seconds seconds, processors;
        // The largest that the landings, and after them the records, held at once.
        std::size_t landing_bytes = 0, record_bytes = 0;
        // The records where the beams landed; the pixels with one in a medium of a cell that did not join the solve.
        long records = 0, pixels_in_unsolved_medium = 0;
        // The cells whose light a row named, of those in the solve.
        long cells_named = 0;
        // The events whose connections to the broad part of the sky were made after the light.
        long skies = 0;
        // What the events know of the lamps, what the lamps' maps are, as text, and the operations of the frame.
        std::string known, maps, turned, operations;
        // For Quill: its places, as text, and each as (pixel, x, y, z, radius, fine).
        std::string places;
        std::vector<Real> place_list;
        std::unique_ptr<KeptRead> kept;
        std::string report() const;
    };

    // The optical operations of a frame of the gaze and of its read, by kind, as text. `measured`: whether the gaze
    // sent lines of its own from the camera; else its measurement is the read's beams, and they are counted once.
    std::string operations(const gaze::Frame& frame, const LookupPicture& picture, bool measured, const LampMaps* maps);

    // The Ray, the Flight or the Quill read. The world is that of this frame. Throws std::invalid_argument for another
    // read, for a control of its lines (ReadOptions::shell), and where GazeCounts::history is not as the read needs it:
    // for Flight and Quill.
    FusedRead solve_and_read(gaze::World& world, const CarryCamera& camera, const gaze::GazeCounts& counts,
                             const ReadCounts& read);

}  // namespace bolt::fused
