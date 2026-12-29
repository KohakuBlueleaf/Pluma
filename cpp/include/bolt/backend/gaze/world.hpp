// What a frame starts from (docs/gaze.md 1): the cells with their assets, the index of space and
// the index of the sources. Nothing here is light, and no function walks the world.
#pragma once

#include <array>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/gaze/types.hpp"
#include "bolt/unified/build_field.hpp"
#include "bolt/unified/scale_tree.hpp"
#include "bolt/unified/unified_cell.hpp"

namespace bolt::gaze {

    // The rows of a table on the in-entries: row k holds cols and vals [start[k], start[k + 1]).
    struct RowTable {
        std::vector<int> start, cols;
        std::vector<Colour> vals;
    };

    // A cell's operator on its entries, and the shares and sums of section 2 that belong to it.
    // It depends on the cell and on the cells that touch it, on nothing else.
    // Private unknowns of one set that hand light round among them, in one channel: each gives more than half of what
    // it holds to the next. `sums`, row by row, as many squared: what the i-th holds in the end of light that is laid
    // on the j-th.
    struct Ring {
        int set = 0, channel = 0;
        std::vector<int> unknowns;
        std::vector<Real> sums;
    };

    struct LazyLevels;

    struct Asset {
        CellEntries entries;
        // The blocks without the KEPT ones, with the light the cell's sharp surfaces turn onto its broad
        // ones; and the KEPT ones, free passage.
        FieldPart broad;
        SparseBlock through;
        // The rounds of these rings are summed in the blocks of `broad` that lead to them. What is laid on a private
        // unknown by anything else has to be summed too (world_rings.hpp).
        std::vector<Ring> rings;
        // Where there are rings, the blocks of the light the cell's sharp surfaces turn onto its private unknowns as
        // they were before the sum: what lands there at once.
        std::vector<Block> turned;
        // By private set: of the light that the cell's sharp surfaces turn onto its broad ones, what ARRIVES at
        // each unknown before the response (Receiver::add_incident), from the in-entries. No unknown holds it, and
        // an event there reads it (LineEnd::laid).
        std::vector<RowTable> turned_incident;
        // The cell bound to these entries, for whoever reads it: its field part and its source's form as it gave
        // them, its callbacks, its ray part (the table's where it gives the field only). Its placement is the one it
        // was made at: a frame gives it its own.
        UnifiedCell bound;
        // The ray part of `bound`.
        RayPart rays;
        // By out-entry: phi and, a channel each, r (B2); whether light is turned there, not only passed.
        std::vector<Real> through_share;
        std::vector<Colour> reflected_share;
        std::vector<char> turns;
        // By out-entry: (K nu)_j / nu_j, what the field's way (section 5) carries of phi. It is phi less what is
        // turned where the cell's table is reciprocal, and only near it where the table was made by few lines.
        std::vector<Real> passing_share;
        // By private set and unknown: m, what it holds when radiance 1 arrives by every in-entry.
        std::vector<std::vector<Colour>> private_measure;
        // The cell's own emission after any scattering inside it: e by out-entry, and by private unknown.
        std::vector<Colour> emitted_out;
        // The same by out-entry, parted by its history inside the cell (docs/gaze.md 11); empty in a cell whose
        // form on entries holds no light, and for TURNED.
        std::array<std::vector<Colour>, SOLVED> emitted_apart;
        // By private set, of `emitted_private` what had an event since it was emitted: (I - M)^-1 M e_p.
        std::vector<std::vector<Colour>> emitted_again;
        std::vector<std::vector<Colour>> emitted_private;
        // Of a lamp by its own lines (emits_by_lines), whose emission above is what its cell scatters of them: by
        // private set what they brought to it before they left the cell, before the response and after it, by history.
        std::array<std::vector<std::vector<Colour>>, SOLVED> own_incident, own_landed;
        // The cell has a source, and its form on entries holds nothing (an emitter whose light is not uniform
        // on its patches): what it sends straight or turned is in the source's lines alone.
        bool emits_by_lines = false;
        // By face of the cell: its in-entries and its out-entries.
        std::vector<std::vector<int>> face_in, face_out;
        // (B2) as the builder left it: the largest r + phi, and how many are above 1. Reported.
        Real largest_row = 0;
        int rows_above_one = 0;
        // Of the light turned at a first event, the share whose lines found no sharp surface. Reported.
        Real turned_missed = 0;
        // Of uniform light that arrives, the share that falls into private unknowns from which it could neither leave
        // nor be absorbed, and is left out (world_shut.hpp). Reported.
        Real shut_in = 0;
        // What making the asset cost.
        MadeCost made;
        // Its operator for blocks of its unknowns (operator_levels.hpp), made when it is first asked for.
        std::shared_ptr<const LazyLevels> levels;
    };

    // A region in the world: its faces' planes (outward normals), and the faces' polygons one after another,
    // face f's corners before ends[f].
    struct RegionShape {
        std::vector<Vec3> normals, points, corners;
        std::vector<std::size_t> ends;
        std::vector<Vec3> vertices;  // the corners, each once
    };

    // The piece of a face that holds a point (world_pieces.hpp).
    class PieceGrid;

    // The assets of cells, kept from one frame's world to the next. Keyed by the cell (its operator's own
    // description, not its number or place) and by its contacts, so that a cell that moved finds its own.
    class AssetStore {
    public:
        AssetStore();
        ~AssetStore();
        // Lets go of the assets and cuts that none of the last `frames` worlds asked for (at least 1); what is let go
        // is made again when it is asked for, by the same cell to the same bits. A store that is never told to keeps
        // all.
        void let_go(int frames);
        struct State;
        State& state() { return *state_; }

    private:
        std::unique_ptr<State> state_;
    };

    class World {
    public:
        // The cells of the carrier; both outlive the world. `counts`: how the framework's builder makes the
        // part of a cell that does not express its own; `cut_side`: the raster of the faces' cuts (build_interface).
        // `store` outlives the world too.
        World(const Carrier& carrier, const FieldBuildCounts& counts, int cut_side, AssetStore& store);
        // A world with a tree (docs/gaze.md 13): of all `cells`, nodes among them, those stand that `open` leaves; the
        // others have no region. It begins with every node closed. The cells and the tree outlive the world.
        World(std::vector<const UnifiedCell*> cells, const ScaleTree& tree, const FieldBuildCounts& counts,
              int cut_side, AssetStore& store);
        ~World();

        const Carrier& carrier() const;
        // The tree, or null; by cell whether it is an open node; whether the cell stands.
        const ScaleTree* tree() const;
        const std::vector<char>& open_nodes() const;
        // All cells of the tree, standing or not, by number.
        const std::vector<const UnifiedCell*>& all_cells() const;
        bool stands(int c) const;
        // From one thread, outside a loop: these nodes are open from now on and no others. Every cell keeps its number;
        // what was asked before stays valid as it was then.
        void open(const std::vector<char>& nodes);
        const UnifiedCell& cell(int c) const;
        // The asset of a cell, made at the first call and kept. Throws std::invalid_argument for a cell with no
        // region or whose part section 2 does not hold. From several threads only inside `in_parallel`, or where the
        // cell's asset was asked for before: else which of alike cells makes theirs depends on the threads.
        const Asset& asset(int c);
        // The cells whose asset this world has been asked for, ascending. A line that goes through one of them asks the
        // ray part of that asset, in the solve or not: the cell itself may have made nothing, where its asset was kept
        // from before or is that of an alike cell, and then answers otherwise.
        std::vector<int> held() const;
        // The assets of these cells made, from one thread, those of alike cells by the lowest number of them: all at
        // the same time, the dearest first; a thread that finds no cell left takes up loops of the cells still being
        // made (core/for_all.hpp). The cost is a count, known before: the in-entries by the depth of a tree over the
        // cell's pieces, and the pieces.
        void make_assets(const std::vector<int>& cells);
        // What make_assets made here, by call: for whoever looks at where the time goes.
        struct AssetsMade {
            struct One {
                int cell = -1;
                Real cost = 0, seconds = 0;
            };
            std::vector<One> assets;
            Real seconds = 0, processor_seconds = 0;
        };
        const std::vector<AssetsMade>& assets_made() const;
        // Runs `each(k)` for k below n on all threads; it may ask for assets that are not there. A run that does is
        // broken off; the assets asked for are made (make_assets) and the run starts again, so it has to begin what
        // it writes from nothing. The first fault by number is thrown again.
        // Of one world one loop runs at a time.
        void in_parallel(std::size_t n, const std::function<void(std::size_t k)>& each);
        // A view of this world for a second team, whose loops run while this world's do: it has the assets that are
        // there and kept now, never one made here later, and keeps those it makes to itself. So neither depends on how
        // far the other is. Asked for by one thread, outside a loop.
        std::unique_ptr<World> beside();
        // When both have come to rest: the assets such a view made are kept where none alike is, and a cell that has
        // none here has the view's from now on.
        void take(const World& beside);
        // The cells whose region touches the cell's on a face of positive area.
        const std::vector<int>& touching(int c);
        // The piece of another cell that is the piece `piece` of `cell` (a shared part has common pieces), by
        // that cell's own number; cell -1: an exposed piece.
        struct PieceAcross {
            int cell = -1, piece = -1;
        };
        PieceAcross piece_across(int cell, int piece);
        // The piece `piece` of `cell` carried along the direction d of the world, out of the cell, and divided
        // among the pieces it meets first (the geometry of the empty space's table): `share` of its area each,
        // the share that meets nothing (`sky`) and the share that lands where no piece is (`lost`: rounding).
        // Only the cells met have their entries made. May be called from several threads.
        struct Met {
            int cell = -1, piece = -1;
            Real share = 0;
            Polygon where;  // in that piece's face (s, t)
        };
        struct Division {
            std::vector<Met> met;
            Real sky = 0, lost = 0;
            long faces_tested = 0, clips = 0;
        };
        Division divide(int cell, int piece, Vec3 d);
        // The radiance of the sky that a line finds that leaves the scene along the unit direction d.
        Colour sky(Vec3 d) const;
        // The cells whose region the bundle meets first that leaves the face polygon `aperture` (world
        // points) along `d`: in the order of distance, ended as soon as nothing of the bundle is left.
        void regions_met(const std::vector<Vec3>& aperture, Vec3 d, int skip, std::vector<int>* cells) const;
        // Gives `take` the cells whose region lies along d from the box [lo, hi], nearest box first, until the
        // next begins beyond the distance `take` last returned.
        void regions_along(Vec3 lo, Vec3 hi, Vec3 d, int skip, const std::function<Real(int cell)>& take) const;
        const RegionShape& shape(int c) const;
        // The cell's pieces by place; its entries are made.
        const PieceGrid& pieces_by_place(int c);
        // A source of the index (carry/source_index.hpp).
        using SourceItem = bolt::SourceItem;
        using SourceDrawn = bolt::SourceDrawn;
        // A source with extent, or the sky, that can send light to a face, given as a point x, its reach and
        // its normal n, drawn from the index by the number u in proportion to its bound; `probability` the
        // whole of it. The bound is of the irradiance on the face, from the cell's region with nothing in the
        // way; where the face is as near as the region is large and the source states no radiance it is a size
        // and no bound. False where the draw found none (a branch's bound is wider than its parts': such a
        // draw counts as one that brought nothing). The face's own cell can be drawn.
        bool draw_source(Vec3 x, Real reach, Vec3 n, Real u, SourceDrawn* drawn) const;
        // The bound of the source of that cell there and the whole probability with which `draw_source` gives it.
        SourceDrawn chance_of(Vec3 x, Real reach, Vec3 n, int cell) const;
        // The sources with extent that are near a piece of a face (section 7), given by its box and its
        // normal: the region touches it, is closer than the piece is wide, or spans at least the solid
        // angle `span` from it; and a part of it lies in front of the piece. (Whether its form on entries
        // holds light only its asset says, Asset::emits_by_lines.)
        void sources_near(Vec3 lo, Vec3 hi, Vec3 n, Real span, std::vector<SourceItem>* sources) const;
        // The cells whose source is the sky.
        const std::vector<int>& skies() const;
        // The sources without extent whose light can reach the box, by their cone and place (`pencil` -1: the
        // cell gives such a source by its lines alone).
        void narrow_toward(Vec3 lo, Vec3 hi, std::vector<SourceItem>* sources) const;
        // Whether the world has any source without extent.
        bool has_narrow_sources() const;

        // The cells whose entries were made, the assets made here (not found in the store), and the tests.
        struct Counts {
            long cells_cut = 0, assets = 0, regions_tested = 0, sources_tested = 0;
        };
        Counts counts() const;

        // The index itself, for the read's own draws.
        const SourceIndex& source_index() const;

    private:
        struct Common;
        struct State;
        explicit World(std::unique_ptr<State> state);
        std::unique_ptr<State> state_;
        // Of a world with a tree: its cells, what is open, the carrier of those that stand, and what there was before.
        struct Scaled;
        std::unique_ptr<Scaled> scaled_;
    };

}  // namespace bolt::gaze
