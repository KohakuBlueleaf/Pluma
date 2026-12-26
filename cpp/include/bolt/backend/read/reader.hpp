// The read on unified cells (docs/implementation/read.md 7.1, formulation 9.3.1): from the solved field
// to a pixel. THE ROUND'S CENTRAL RULE: the solved field holds ALL the light, the sources' first
// flight too, and the light of a source is added exactly once for every class of path. An event whose
// arrival is READ from the field (the camera's event at push = 0, the end of a pushed line) takes the
// emission it gives and its row times the solution and NOTHING beside it (no map, no connection). An event
// the weight is PUSHED through (push >= 1: the camera's event, a reader's event) takes the sources'
// emission term itself, by the lamp end's maps or by connections (a source with no `toward` by the lines
// that meet it), and its field part by a lattice of lines; a line that turns (a mirror, a refraction) takes
// the sources anew at its next event. A camera line carrying radiance is carried from cell to cell; at an
// event it goes on along the event's ray lines. The read knows the cells only as unified cells: no scene,
// no kind, no albedo.
#pragma once

#include <algorithm>
#include <optional>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "bolt/backend/carry/camera.hpp"
#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/connect.hpp"
#include "bolt/backend/read/inputs.hpp"
#include "bolt/backend/read/camera/pixel_cut.hpp"
#include "bolt/backend/read/lights.hpp"
#include "bolt/backend/read/reconstruct.hpp"
#include "bolt/backend/read/stats.hpp"
#include "bolt/unified/locate.hpp"

namespace bolt {

    // How an event the weight is PUSHED through takes the sources' emission term (formulation 9.3.1: the
    // solved field holds all the light, so an event whose arrival is read from it takes nothing more):
    // MAP the lamp end's visibility map looked up at the event's point for a source that has maps, a
    // connection from the event for the others; CONNECT a connection for every source (the reference).
    // A source with no `toward` is taken by the lines (its emission is counted where a line meets it).
    enum class ArrivalMode { MAP, CONNECT };

    // How a camera event's field part is gathered in the expanded read (ReadOptions::push >= 1):
    // LINES by the cell's own lines (the reference realisation: a shifted grid of draws, each carried to its
    // next event).
    // RANK uses the same cell callbacks and packet paths as LINES, with a shifted rank-one
    // lattice in the cell's sample square. No radiance or visibility is shared across events.
    enum class GatherMode { LINES, RANK, ANGULAR, SPLIT };
    struct SpatialSample;
    class SurfaceCharts;
    namespace front {
        class Lamps;
        struct Event;
    }  // namespace front
    // How a solved field is observed, independent of the direction quadrature. QUILL is made in the frame of the gaze
    // alone (backend/fused): Reader refuses it.
    enum class ReadStrategy { RAY, FIELD, FLIGHT, HYBRID, QUILL };

    // The name of the product of a cell that carries the arrival at its patches (the contract of a
    // kind that computes its operator by the formula): the WHOLE arrival, each light once (the
    // solved field holds all the light: the lamp is the solve's initial value).
    constexpr const char* ARRIVAL_FIELD = "arrival_field";

    // The counts and the choices of a read. The defaults are stated HERE, once (the program's key table
    // takes them from a default-constructed ReadOptions); max_events and max_steps are the SCENE's (the cut of
    // its largest albedo, `walk_cut`, which the read cannot know): 0 means not set and the reader refuses it.
    struct ReadOptions {
        ReadStrategy strategy = ReadStrategy::RAY;
        bool chart_read = true;
        bool spatial = true;  // additional field reconstruction, not the row's own reconstruction
        // The boundary between field and rays (section 7): 0 never reads (path tracing
        // through the cells), infinity reads at the first face (the bare field). The
        // default 0.02 is the fraction of the reader's own light at which a bin's outline
        // is not seen on the hand-written rooms (the knob stays).
        Real e = 0.02;
        // The lattice of lines at a camera event is g x g; the lattice of points a
        // source at a camera event is g_direct x g_direct.
        int g = 4, g_direct = 4;
        // The lattice of points a surface source (a lamp of triangles with no light map) at a line that goes on from
        // an event: g_direct_surface x g_direct_surface, one point a source when 1. The key `gs`.
        int g_direct_surface = 1;
        // The draws of the broad part of a source at an event (`Source::toward_broad`, used where the sky has no
        // pencils): a power of two from 4 to 256, independent of g. The key `skyn` of the programs.
        int sky_draws = 16;
        // The connections a camera event sends to a sun with a disc or to a lamp where its group, by lines of its own,
        // finds the edge of a shadow in the light of that source (KnownLamps, `lamp_tile`); 1: no group tries. The key
        // `partdraws`.
        int part_draws = 16;
        // Of so many draws of the sky in doubt that the events of a group will send, the group sends one line of its
        // own to look where the sky is open (KnownLamps, `sky_side`); 0: none, and the draws go by the squares alone.
        // The key `skylook`.
        int sky_look = 8;
        // How an event takes the lamps with extent. 0: every lamp of the world, by its map or a connection. N: the most
        // it spends on them. Where the world has no more than N, every lamp as with 0; else those that span at least
        // `lamp_near` of the hemisphere so, and the rest of N (one at least) as draws from ReadInputs::lamps for all
        // the others.
        // The sky and the sources without extent are taken as ever. The keys `lampdraws` and `lampnear`.
        int lamp_draws = 0;
        Real lamp_near = 0.25;
        // The pixels a side of the tiles whose events share what is proven of the lamps (front::KnownLamps); 0: none is
        // shared. The key `lamptile`.
        int lamp_tile = 8;
        // The rows of the grid of the sky's parts that they are asked for too; 0: the sky is not. The key `skyside`.
        int sky_side = 16;
        // Whether those tiles are told of the lamps in flat mirrors, which an event then asks as it asks lamps; else a
        // continued line has to come to them. And whether a lamp seen through a narrow lobe is asked by a connection
        // too, where all cells allow it; else the lobe's line alone finds it.
        bool mirror_images = true, lobe_lamps = true;
        bool lamps_in_mirrors() const { return mirror_images && lamp_tile > 0; }
        // The most places that a camera event takes of the light no line finds (ReadInputs::unfound): a patch that has
        // more gives this many, drawn by strength; 0: all. The key `unfoundmost`.
        int place_draws = 16;
        // A path is cut after this many events and this many answers.
        int max_events = 0, max_steps = 0;
        // The most events a path of the READ has, counted from the camera's event (the key `me`): the last event is
        // read as any other and what it would have spawned is lost. Only the read's: max_events is the scene's and
        // is shared with the solve, which this does not touch. 0: no cap of its own, the scene's bound. (A path goes
        // through a glass vessel by eight events.)
        int max_read_events = 0;
        // The expansion of the read by look-up (7.1): how many integrating events the pixel's
        // weight is pushed through, by lines, before the solved values are read. 0: the row of the
        // camera's own event; 1: the g x g lines of the camera's event read the
        // rows of the events they meet; 2 and more: each goes on by one draw an event.
        int push = 1;
        // The realisation of the expansion (push >= 1).
        GatherMode gather = GatherMode::SPLIT;
        int lobes = 4;
        int shell = 1;  // maximum inverse continuation probability; 1 keeps every sample
        // The form of an area lamp's direct term at an event the weight is pushed through (the sum
        // over the lamp's own face bins, lights.hpp DirectForm; the keys `dform` and `dm`).
        DirectOptions direct;
        // The run's key of the random numbers.
        std::uint64_t stream = 0;
        // The short cut of the CLASSICAL lines read (read=lines, e > 0, the sources as rays; off by default):
        // there the field holds mixed light only, so a line that has read it goes on as a ray-only line for
        // the never-mixed light; it is not carried on where `ReadInputs::never_mixed_landed` says no
        // never-mixed light lands on the entry it read (it equals the general path within noise). The
        // read by look-up never reads the field in flight and has no use for it.
        bool skip_ray_only = false;
        // The read by look-up (`sample_meeting`): the realisation of the line-carried arrival,
        // and whether an in-entry is read through the reconstruction (reconstruct.hpp) or as one
        // value an entry (the comparison).
        ArrivalMode arrival = ArrivalMode::MAP;
        bool reconstruct = true;
        // The reconstruction at a part's edge: the held value (the comparison) or the limited linear
        // extrapolation (reconstruct.hpp).
        Reconstruction::EdgeMode edge = Reconstruction::EdgeMode::EXTRAPOLATED;
        // Quill: whether the places bring the turned light too, and no event sends lines for it.
        bool turned_by_places = false;
        // Quill: the places bring the broad light of the sky as well, and an event that a place covers asks for none.
        bool sky_by_places = false;
        // Sharp-branch sampling only; zero enumerates all branches.
        Real branch_target = 1e-3;
    };

    // What the camera's pencil gave for one line (docs/implementation/read.md 7.2): its first
    // meeting, so that the read starts there and walks no cell before it.
    struct FirstMeeting {
        Vec3 origin{}, direction{};
        // The cell of the first meeting, or -1: the line leaves every region.
        int cell = -1;
        // The line enters `cell` by `face` at face coordinates `st` and the world point
        // `point` (the read asks the cell from there); false: the line starts inside `cell`,
        // or the pencil had no entry and the line is walked from the camera.
        bool entered = false;
        int face = -1;
        Vec2 st;
        Vec3 point{};
        Real distance = 0.0;
        // The camera's cell (the line starts inside it), or -1.
        int inside = -1;
        std::optional<std::uint64_t> visibility_hint = std::nullopt;
        // What the stage proved for the event the line first meets (7.3); absent where nothing was.
        SkyEvent sky{};
        // The line's pixel, where it is cut among cells that answer for an area (docs/read_halves.md 4c), or null.
        std::shared_ptr<const PixelCut> cut;
    };

    // Whether a camera line that meets the cell ends on its faces: a cell with no ray part, or that gives the field
    // only (its bins are its resolution).
    inline bool ends_on_faces(const UnifiedCell& cell) {
        return !cell.rays.present() || cell.declaration.gives == Gives::FIELD_ONLY;
    }

    class Reader {
    public:
        // The carrier's cells and `inputs.scene`, the assembly of those same cells in the
        // same order, must outlive the reader.
        Reader(const Carrier& carrier, const ReadInputs& inputs, const ReadOptions& options);

        // One sample of pixel (i, j) (the camera line through the pixel's centre); the
        // counts are added to *stats.
        // `tally` (if given) gets the field's term (c) of the reads of the field by the rule.
        Colour sample(const CarryCamera& camera, int i, int j, int s, ReadStats* stats,
                      LookupTally* tally = nullptr) const;

        // THE SKY'S CERTIFICATES AT THE CAMERA'S FIRST EVENTS (7.3). The first events of the camera's lines
        // 0 .. lines - 1 (`meeting(q)` the first meeting of line q, as the picture gives it to the read) are
        // walked to once, with the keys the read uses; for each that takes the sources' light by the maps the
        // sky beams entered for it are proven in bulk. What is proven for line q is `event(q)`, to be put in
        // its FirstMeeting; the counts and the time go to *stats.
        class SkyFirstEvents {
        public:
            SkyEvent event(int line) const;

        private:
            friend class Reader;
            // By line, the place of its event (-1: none), and by event its identity and its bits.
            std::vector<int> of_line;
            std::vector<int> cell;
            std::vector<Vec3> point;
            std::vector<std::uint64_t> key;
            SkyCertificates bits;
        };
        SkyFirstEvents certify_first_events(int lines, const std::function<FirstMeeting(int)>& meeting,
                                            ReadStats* stats) const;

        // One line of the read by look-up (7.1): the camera's line of key `line` (replicate
        // `rep`: the keys of the parts made by lines) from its first meeting; what its row
        // events predict of their own error is added to *tally. Counts go to *stats.
        Colour sample_meeting(const FirstMeeting& meeting, std::uint64_t line, int rep, ReadStats* stats,
                              LookupTally* tally, SpatialSample* sample = nullptr) const;
        const ReadInputs& inputs() const { return in_; }
        const ReadOptions& options() const { return options_; }
        // Whether the read is the Ray read, which goes by its two halves (docs/read_halves.md).
        bool parted() const {
            return options_.strategy == ReadStrategy::RAY && options_.gather == GatherMode::SPLIT &&
                   options_.push == 1 && in_.split == nullptr;
        }
        bool spatial() const {
            return options_.strategy == ReadStrategy::HYBRID ||
                   (options_.strategy == ReadStrategy::FIELD && options_.spatial);
        }
        bool chart_read() const { return options_.chart_read && spatial(); }
        // The events a path of the read has at most: the read's own cap where it is set and lower than the scene's.
        int event_limit() const {
            return options_.max_read_events > 0 ? std::min(options_.max_read_events, options_.max_events)
                                                : options_.max_events;
        }
        // What the solution holds of the cell's light (ReadInputs::known).
        char held(int cell) const {
            return in_.known == nullptr ? ReadInputs::KNOWN : (*in_.known)[static_cast<std::size_t>(cell)];
        }
        bool known(int cell) const { return held(cell) != ReadInputs::NOT_KNOWN; }
        // Field and Hybrid: the charts of the solved light.
        void prepare_surface();
        Real surface_pitch(int cell, int chart, ReadStats& stats) const;
        std::shared_ptr<const SurfaceCharts> surfaces_;
        bool flight() const { return options_.strategy == ReadStrategy::FLIGHT; }
        bool hybrid() const { return options_.strategy == ReadStrategy::HYBRID; }

        // Makes what every line of the read shares, once after the solve and before the render: the charts of the
        // solved light where the strategy reads them. What it counted is in `prepared`.
        void prepare();
        const ReadStats& prepared() const { return prepared_; }
        // What the direct term's forms counted so far (all threads).
        DirectCounts direct_counts() const { return lights_.direct_counts(); }
        const LightMaps& light_maps() const { return lights_; }

    private:
        struct Packet;
        struct Run;
        class Walk;
        Colour trace_meeting(const FirstMeeting&, std::uint64_t line, int rep, ReadStats*, LookupTally*, SpatialSample*,
                             std::uint64_t stream) const;
        Packet meeting_packet(const FirstMeeting&, Run&, ReadStats*) const;
        class LookupRow;
        // What a row read gave: the arrival read from the solved field, and its predicted size.
        struct RowRead {
            Colour field{}, delta{}, span{};
            // The weight of the row on `arrival_field` entries.
            Colour arrival_weight{};
        };
        // Resolve one matching surface row in the selected table, applying its response once.
        bool surface_row(const LookupRow&, int, const Answer&, RowRead&, ReadStats&) const;
        // `stats` takes the counts of what the row could not read (an item whose product the solution
        // does not hold).
        RowRead read_row(const LookupRow& row, int cell, const Answer& a, const FieldSolution& solution,
                         ReadStats* stats) const;
        // A camera line that ends on the faces of a cell: its out-field, through the
        // reconstruction.
        Colour face_read(int cell, int face, Vec2 st, Vec3 w_out, Colour scale, LookupTally* tally) const;
        // The same read of the out-field of a cell's face on `solution`.
        Colour face_value(const FieldSolution& solution, int cell, int face, Vec2 st, Vec3 w_out, Colour scale,
                          LookupTally* delta_span) const;

        Colour run(Packet p, Run& r, bool bare) const;
        // Radiance of the field at an entry: flux over the cell's measure.
        Colour radiance(const FieldSolution& field, int cell, bool in, int local) const;
        bool counted(const Packet& p, int cell) const;

        const Carrier& carrier_;
        ReadInputs in_;
        ReadOptions options_;
        Connector connector_;
        std::vector<std::unique_ptr<EntryLocator>> locators_;
        std::vector<std::unique_ptr<Reconstruction>> recon_;
        LightMaps lights_;
        std::vector<std::vector<std::string>> product_names_;
        // The empty space's cell, or -1.
        int empty_ = -1;
        // Every source of the scene can be connected to: only then may a line read (the
        // emission it does not count beyond a read is taken by a connection).
        bool connectable_ = true;
        // Surface emitters whose direct hits and connections have matching support.
        std::vector<int> surface_sources_;
        // The lamps taken by place, where the options ask for draws; else none and every lamp is taken.
        std::shared_ptr<const front::Lamps> lamps_by_place_;
        // What the preparation counted.
        ReadStats prepared_;
    };

    struct ReadPicture {
        int width = 0, height = 0, samples = 0;
        // Per pixel (rows from the top) three channels: the mean of the samples and the
        // standard error of that mean.
        std::vector<Real> mean, error;
        // Per pixel and channel: the sum over the samples of the squares of a sample (so that
        // batches of samples combine into one standard error), and the parts of the value at camera
        // events (the emission, the line-carried arrival; the field-carried part is the rest).
        std::vector<Real> sumsq, value, carried;
        ReadStats stats;
    };

    // `samples` samples a pixel through the centre of each, parallel over pixels. A
    // sample has its own keyed shift of every lattice; the samples are independent.
    ReadPicture read_render(const Reader& reader, const CarryCamera& camera, int samples);

}  // namespace bolt
