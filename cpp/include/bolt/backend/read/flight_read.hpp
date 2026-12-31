// The Flight read of a camera by its halves and the instrument (docs/read_halves.md 4b): the lines ask the world, their
// record reads the light, and over all lines of a repetition the scattered light is calibrated before the answers are
// weighed into the pixels.
#pragma once

#include <array>
#include <map>
#include <memory>
#include <vector>

#include "bolt/backend/read/camera/camera_lines.hpp"
#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/front/ask.hpp"
#include "bolt/backend/read/front/flight_light.hpp"
#include "bolt/backend/read/ray_read.hpp"

namespace bolt {

    struct BroadLayout;
    struct BroadReceiver;

    // The calibration of a repetition, kept for whoever holds another realisation against it.
    struct KeptCalibration {
        // By line: what it brought to the calibration, and its light before and after. Cell -1: nothing.
        struct Receiver {
            int cell = -1, chart = -1;
            bool open = false;
            Vec3 local{};
            Real mass = 0;
            Colour field{}, continuation{}, before{}, after{};
        };
        // A node: its place in the lattice of a chart, its relative correction.
        struct Node {
            int cell = -1, chart = -1;
            std::array<int, 3> at{};
            Colour response{};
        };
        std::vector<Receiver> receivers;
        std::vector<Node> nodes;
        // By cell the spacing of its nodes, and the charts whose coordinates are stretched.
        std::vector<Real> pitch;
        std::vector<std::map<int, SurfaceMetric>> stretched;
    };

    // The answers of all lines of a picture, one repetition after the other, and what the later ones need not do again.
    // The world and the light are asked for blocks of pixels, in any order and by any thread; then `finish`.
    class FlightLines {
    public:
        FlightLines(const CameraLines& camera, LookupPicture& out);
        ~FlightLines();

        // The first half for the pixels begin .. end - 1, in two steps. The lines of the first repetition land; and the
        // events of a repetition are served, those of the first from `landed`. A line of a later one is served from
        // what the first has kept, or lands anew first. The first is served before the others; all of them may be
        // before any is read. `later`: the sky is left for later. `lamps`: as for serve_pixels.
        void land(const front::World& world, int begin, int end, front::Landing& landed, ReadStats& stats);
        void serve(const front::World& world, int rep, int begin, int end, const front::Landing& landed,
                   front::Record& record, ReadStats& stats, front::OpenSky* later = nullptr,
                   const front::KnownLamps* lamps = nullptr);
        // The cells the calibration takes its nodes from, those that `known` names (null: all): once, before the first
        // `finish`. (Which they are may not be known when the lines land.)
        void take_nodes(const Carrier& cells, const std::vector<char>* known);
        // The light half for the same pixels.
        void read(const front::FlightLight& light, int rep, int begin, int end, const front::Record& record,
                  ReadStats& stats);
        // The calibration of the repetition over all lines, and its pixels. The repetitions are read and finished in
        // their order, each when all its blocks are read; no result depends on the order of the blocks.
        // `kept`: filled with what it did, or null.
        void finish(int rep, ReadStats& stats, KeptCalibration* kept = nullptr);

        // What stands for all lines from the first block to the last repetition.
        std::size_t bytes() const;

    private:
        // Line k of pixel p, by its number among the camera's.
        int line_of(int p, int k) const;

        const CameraLines& camera_;
        LookupPicture& out_;
        std::unique_ptr<const BroadLayout> layout_;
        // By line: its answer, its receiver, and what the first repetition keeps (none for one repetition).
        std::vector<LineAnswer> answers_;
        std::vector<BroadReceiver> receivers_;
        std::vector<front::KeptEvent> events_;
        std::vector<front::KeptLight> lights_;
    };

    // The picture, one repetition after the other, each by blocks of pixels.
    void flight_render(const Reader& reader, const Carrier& carrier, const CameraLines& camera, LookupPicture& out);

}  // namespace bolt
