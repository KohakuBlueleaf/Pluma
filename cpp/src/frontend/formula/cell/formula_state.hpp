// What a formula cell holds behind its answers.
#pragma once

#include <array>
#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "../formula_certificate.hpp"
#include "../operator/formula_closed.hpp"
#include "../operator/formula_correction.hpp"
#include "../operator/formula_operator.hpp"
#include "../formula_patches.hpp"
#include "../law/formula_phase.hpp"
#include "bolt/core/sum.hpp"
#include "bolt/frontend/formula/formula_cell.hpp"
#include "bolt/unified/locate.hpp"

namespace bolt::detail {

    // What a formula cell holds besides the line-built cell it was made over: the content
    // in the cell's frame, and what its last `express` bound it to (the entries, the
    // patches, the operator): the ray part's answers read the patches from here.
    struct FormulaState {
        // Prints the account of the real events (breport).
        ~FormulaState();
        // The account of the real events (breport): how many events, how many at a point no patch holds.
        mutable std::atomic<long> events{0}, events_no_patch{0}, events_no_entry{0}, events_back_in_face{0},
            events_border{0}, events_other{0};
        // Where the response of the real LIGHT events goes (breport; a channel mean of the weights, one unit of
        // arriving weight an event): its whole (branches + budgets), its lines (the branches and the narrow lobes'
        // lattices), the wide density's rows on leaving states and dropped; and the radiance events' wide rows
        // dropped for the far side having no patch.
        mutable LockedSum ev_total, ev_lines, ev_rows_states, ev_rows_dropped, ev_radiance_dropped;
        mutable std::mutex no_patch_lock;
        mutable std::string no_patch_text;
        mutable int no_patch_shown = 0;
        std::shared_ptr<const Scene> scene;
        std::string name;
        // The budgets of the law's lobes (empty: the law gives none and the estimates stand).
        LobeBudgetFn lobe;
        // Where an event of the content is, by its handle (empty: the cell cannot say, and gives no certificate).
        EventPlaceFn place;
        // The handle of a line that starts on a piece's surface, for the certificate's lines (empty: the cell
        // cannot say).
        EventStartFn start;
        // The event of a line that is known to meet a piece at a point (empty: the line is sent).
        EventAtFn at;
        std::vector<Piece> pieces;
        Vec3 world_origin{};
        UnifiedCell lines;
        FormulaCounts counts;
        std::shared_ptr<const CellEntries> entries;
        std::shared_ptr<const PatchSet> patches;
        // The same set, for fix_support (before the solve, serially).
        std::shared_ptr<PatchSet> fixable;
        std::shared_ptr<const EntryLocator> locator;
        std::shared_ptr<Operator> made;
        // The first-moment correction's tables (null: order 0).
        std::shared_ptr<const Correction> correction;
        // The product `neighbours` (the patches' own, made once).
        std::vector<Colour> neighbours;
        // By piece: 1 where the piece is of a closed mesh that transmits (glass). A closed solid
        // displaces the region's medium: inside it the medium does not exist (a line that leaves
        // such a piece toward its back side flies inside it to its next event).
        std::vector<char> solid_piece;
        // The pieces of those solids that lie in no face, in a tree (positions are piece indices), to find along
        // any segment where it is inside a closed solid (the tables' test: the entering and leaving crossings of
        // the same closed mesh, a mesh whose FIRST crossing along the segment is from behind began inside).
        struct SolidIndex {
            SolidIndex(std::vector<std::array<Vec3, 3>> t, std::vector<int> p, std::vector<int> members)
                : triangles(std::move(t)), plane(std::move(p)), tree(triangles, plane, std::move(members)) {}
            std::vector<std::array<Vec3, 3>> triangles;
            std::vector<int> plane;
            TriangleTree tree;
        };
        std::shared_ptr<const SolidIndex> solid_index;

        // "INSIDE A CLOSED SOLID" is decided in three places, each for its own caller: (1) HERE, by the
        // crossings of the segment with the pieces of the transmitting closed meshes (a mesh whose
        // first crossing along the segment is from behind began inside, the counter of its entering
        // and leaving crossings), used by the rows (the medium's collision row and its passage), the
        // connection's transmittance (`transmit`) and the walk by lines alone's free flight, from ANY
        // start (an event, a face, a point); (2) formula_tau.cpp's crossing counter over the same
        // meshes, for the tables' lines (the same rule, the same set of pieces); (3) PatchSet's
        // `in_matter`, the first surface met from a box's sample point in six fixed directions (ANY
        // mesh, an opaque one included), for which boxes exist at all. (1) and (2) agree by
        // construction; (3) agrees on a closed mesh and may differ on an open one or one clipped by a
        // face of the region.
        //
        // The intervals [t1, t2] of the segment from `origin` along `direction` for `length` (the cell's frame)
        // that lie inside a closed solid that transmits, in increasing t, disjoint, clipped to [0, length]. The
        // medium does not exist there: the connection's transmittance, the gather's medium row and the tables use
        // the same optical length (the segment's length less these intervals).
        void solid_intervals(Vec3 origin, Vec3 direction, Real length, std::vector<std::pair<Real, Real>>* out) const;
        // The medium filling the region (null: none) and, when its phase function is not
        // isotropic, the squares of the sphere it is averaged on.
        const Medium* medium = nullptr;
        std::shared_ptr<const SphereSquares> sphere;
        // The indices of the products in the cell's product names.
        int product_field = 0, product_landed = 2, product_slopes = 5;

        // The FOOTPRINT of a line that carries light, split among the patches (FormulaCounts::deposit
        // = FOOTPRINT): the line's beam (Line::beam_u, beam_v and their growth) at its hit, a
        // parallelogram of the cross-section perpendicular to its direction, is clipped against the
        // fragments of every patch of the hit patch's support of its own kind (uniform, or held by
        // squares) that face the line (the
        // patches of the same connected surface, side and material within one part of a face: the
        // support of the light rows) projected along the direction onto the same plane, and a
        // patch gets its overlap area over the beam's; the part of the beam that falls on none
        // of them stays with the hit patch `p`. The overlaps add up to at most the beam (where
        // folds of a curved surface overlap in projection they are scaled to it). Gives nothing
        // for a line with no beam (the caller then hits). Never a patch the beam does not overlap.
        void footprint_shares(const Line& line, const Answer& a, int p, std::vector<std::pair<int, Real>>* out) const;

        // The medium's in-scatter along the straight segment from `start` along `direction` for `length` (9.5): the
        // collided part of the line, written as a row on the boxes it crosses (`light`: the leaving states of the
        // boxes, for a line that carries light; else the arriving states through the reconstruction, the phase
        // function toward the line for a box of squares), `line_weight` the weight of the line. The rows of an
        // answer are this function.
        void write_medium_row(Vec3 start, Vec3 direction, Real length, Colour line_weight, bool light,
                              Receiver& row) const;

        // What the certificate's decision reads of this cell as it was last made.
        CertificateContext certificate_context() const;

        // Makes the operator on `entries` (the cell is bound to them from now on).
        void make(const CellEntries& given);

    private:
        void report_lines(const ClosedTau& closed) const;
        void report_tables(const Tau& tau, const PatchSet& set) const;
        void report_lobes(const Tau& tau) const;
        // What making it cost, and what of it goes into the ledger of all cells.
        void book_cost(const ClosedTau& closed, const PatchSet& set);
        void book_ledger(const ClosedTau& closed, const PatchSet& set, Real seconds) const;
    };

}  // namespace bolt::detail
