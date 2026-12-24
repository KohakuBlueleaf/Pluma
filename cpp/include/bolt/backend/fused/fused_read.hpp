// The gaze and the read in one frame (docs/gaze.md 12): the beams of view are followed from the camera once. Where they
// land stand records; the solve serves them in its own steps, and the picture is made from the records alone.
#pragma once

#include <string>

#include "bolt/backend/fused/lamp_maps.hpp"
#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/read/camera_read.hpp"
#include "bolt/backend/read/reader.hpp"

namespace bolt::fused {

    // What a read counts: its own counts, `lattice` x `lattice` beams a pixel of one line each, `reps` repetitions, how
    // its lamps' maps are read (ReadInputs) and how many there are.
    struct ReadCounts {
        ReadOptions options;
        int lattice = 1, reps = 1;
        bool edge = true;
        int patch_split = 0;
        MapCounts maps;
    };

    struct Seconds {
        // The beams land and ask; the region, and the sources on it; what the events know of the lamps, and the
        // lamps' maps; the records are served; the light is driven; it is handed over, the records get the light of the
        // sky, and they are read.
        Real land = 0, ask = 0, region = 0, sources = 0, known = 0, maps = 0, serve = 0, light = 0, hand = 0, sky = 0,
             read = 0;
        Real whole() const { return land + ask + region + sources + known + maps + serve + light + hand + sky + read; }
    };

    struct FusedRead {
        LookupPicture picture;
        gaze::Frame frame;
        Seconds seconds;
        // The largest that the landings, and after them the records, held at once.
        std::size_t landing_bytes = 0, record_bytes = 0;
        // The records where the beams landed; the pixels with one in a medium of a cell that did not join the solve.
        long records = 0, pixels_in_unsolved_medium = 0;
        // The cells whose light a row named, of those in the solve.
        long cells_named = 0;
        // The events whose connections to the broad part of the sky were made after the light.
        long skies = 0;
        // What the events know of the lamps, what the lamps' maps are, as text, and the operations of the frame.
        std::string known, maps, operations;
        std::string report() const;
    };

    // The optical operations of a frame of the gaze and of its read, by kind, as text. `measured`: whether the gaze
    // sent lines of its own from the camera; else its measurement is the read's beams, and they are counted once.
    std::string operations(const gaze::Frame& frame, const LookupPicture& picture, bool measured, const LampMaps* maps);

    // The Ray or the Flight read. The world is that of this frame. Throws std::invalid_argument for another read, for a
    // control of its lines (ReadOptions::shell), and where GazeCounts::history is not as the read needs it: for Flight.
    FusedRead solve_and_read(gaze::World& world, const CarryCamera& camera, const gaze::GazeCounts& counts,
                             const ReadCounts& read);

}  // namespace bolt::fused
