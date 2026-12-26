#include "unfound_walk.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>

#include "bolt/backend/carry/goes_on.hpp"
#include "bolt/backend/carry/transmittance.hpp"
#include "bolt/backend/carry/walk.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "light_threads.hpp"

namespace bolt::carry_detail {

    namespace {

        constexpr std::uint64_t PURPOSE_LOBE = 3100, PURPOSE_LINE = 3400;

        // The cells of a sheet one thread takes at a time.
        constexpr std::size_t RUN = 64;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        class Walk : public LightThreads {
        public:
            Walk(const Carrier& carrier, const AssembledScene& scene, const UnfoundCounts& counts,
                 const std::vector<std::unique_ptr<EntryLocator>>& locators)
                : LightThreads(carrier, scene, counts.max_events, counts.max_steps, locators), counts_(counts) {}

            // The light of one cell of a sheet: the cell's own line, drawn in it, decides what becomes of all of it,
            // which is right in the mean whatever lies in the cell; where the four corners of the cell go the same way,
            // the light is spread between them.
            void lay(const UnfoundSheet& sheet, const UnfoundSheet::Cell& cell, std::uint64_t key);

            // Whether a line met a branch first, in the cell the present sheet is for.
            bool met_first = false;

        private:
            // The line of a cell and, while they go the same way, its corners.
            struct Beam {
                Thread line;
                std::array<Thread, 4> corners;
                bool spread = false;
                // Its first event was a branch; before that a beam is only followed.
                bool unfound = false;
                // The power it stands for.
                Colour power{};
            };

            // Follows the beam to its next event, and goes on from there by every branch.
            void follow(Beam beam);
            void go_on(const Beam& beam);
            // Whether a branch goes on: one that carries a small share of its cell's light by a draw, its light kept in
            // the mean.
            bool stays(Beam* b) const;
            // Whether the corners met what the line met, on one surface.
            bool together(const Beam& b) const;
            bool may_branch(const Thread& t) const {
                return t.met == Thread::Met::TURNED || (t.met == Thread::Met::EVENT && t.answer.lines > 0);
            }
            // The straight way from the event back to the source is closed to a connection.
            bool closed(const Thread& t) const;
            // Its light laid where it is, if it is wanted there.
            void land(const Beam& b);
            const UnfoundCounts& counts_;
            const UnfoundSheet* sheet_ = nullptr;
            // The power of the present cell.
            Real whole_ = 0.0;
        };

        bool Walk::closed(const Thread& t) const {
            if (!t.passed) {
                return false;
            }
            // It has not turned yet, so that way is the one it came by.
            const Colour open =
                general_transmittance(carrier_, t.cell, t.at_point, t.start, carrier_.inside(t.start), t.key);
            return !(largest(open) > 0.0);
        }

        bool Walk::together(const Beam& b) const {
            const Thread& t = b.line;
            for (const Thread& o : b.corners) {
                if (o.met != t.met || (t.met == Thread::Met::TURNED && o.line.face != t.line.face)) {
                    return false;
                }
                // (Of a lobe that is narrow at one corner and broad at the next the lines differ in number; they go on
                // from the line alone.)
                if (t.met == Thread::Met::EVENT && (o.cell != t.cell || branches(o.answer) != branches(t.answer) ||
                                                    (o.answer.patch >= 0) != (t.answer.patch >= 0))) {
                    return false;
                }
            }
            if (t.met != Thread::Met::EVENT) {
                return true;
            }
            // The line lies between its corners: with one of them in its place they are one surface too.
            const std::array<LightAt, 4> corners = met(b.corners);
            return one_surface(carrier_, corners) &&
                   one_surface(carrier_, {corners[0], corners[1], met(t), corners[3]});
        }

        void Walk::land(const Beam& b) {
            if (b.spread) {
                lay_beam(carrier_, scene_.numbering, met(b.corners), b.power, &out);
            } else {
                lay_line(carrier_, scene_.numbering, met(b.line), b.power, &out);
            }
        }

        bool Walk::stays(Beam* b) const {
            const Real weight = largest(b->line.weight);
            // A beam stands for a place, so its faint light is worth the way; a line alone is a draw as it is.
            const Real target =
                b->spread ? WalkOptions{}.branch_target : std::max(WalkOptions{}.branch_target, counts_.branch_target);
            const Real chance = branch_survival(weight, largest(b->power) / whole_, target, numerics().walk_cut_weight);
            if (!(weight > 0.0) || (chance < 1.0 && keyed_uniform(b->line.key, 0, 0, BRANCH_DRAW) >= chance)) {
                return false;
            }
            b->power = (Real(1.0) / chance) * b->power;
            return true;
        }

        void Walk::follow(Beam b) {
            ++work.beams;
            next_event(b.line, b.unfound ? &b.power : nullptr);
            if (b.line.met == Thread::Met::NOTHING || (!b.unfound && !b.line.passed && !may_branch(b.line))) {
                return;  // a broad surface, met first: its light is found
            }
            if (!b.unfound && b.line.first != sheet_->turned_by) {
                return;  // the sheet of another cell has it
            }
            met_first = true;
            if (b.spread) {
                const std::array<Thread, 4> before = b.corners;
                for (Thread& t : b.corners) {
                    next_event(t, nullptr);
                }
                b.spread = together(b);
                if (!b.spread && b.line.met == Thread::Met::EVENT) {
                    widen(&b.line, before);
                }
            }
            if (!b.spread) {
                ++work.singles;
            }
            go_on(b);
        }

        void Walk::go_on(const Beam& b) {
            const Thread& at = b.line;
            if (at.met == Thread::Met::TURNED) {
                Beam next = b;
                next.unfound = true;
                follow(next);
                return;
            }
            const bool here = b.unfound || closed(at);
            if (here) {
                land(b);
            }
            const UnifiedCell& c = cell(at.cell);
            const int lines = c.rays.line ? at.answer.lines : 0;
            const int lattice = std::clamp(at.answer.handle.lattice, 0, lines);
            for (int slot = 0; slot < lines - lattice; ++slot) {
                const LineDraw way = c.rays.line(at.answer.handle, slot, {0.5, 0.5});
                const bool lobe = is_lobe(at, slot, way.direction);
                if (lobe && !here) {
                    continue;  // found from this event
                }
                Beam next = b;
                next.unfound = after(at, slot, at.key, lobe, 1.0, &next.line) || here;
                if (!stays(&next)) {
                    continue;
                }
                for (std::size_t k = 0; b.spread && k < 4; ++k) {
                    after(b.corners[k], slot, b.corners[k].key, lobe, 1.0, &next.corners[k]);
                }
                follow(next);
            }
            if (lattice > 0 && here) {
                // Of the lines of the narrow lobes one goes on, with the weight of all.
                const std::uint64_t key = mix64(at.key ^ KEY_NEXT);
                const int pick =
                    std::min(lattice - 1, static_cast<int>(keyed_uniform(key, 0, 0, PURPOSE_LOBE) * lattice));
                Beam next = b;
                next.spread = false;
                next.unfound = true;
                after(at, lines - lattice + pick, key, true, static_cast<Real>(lattice), &next.line);
                if (stays(&next)) {
                    follow(next);
                }
            }
        }

        void Walk::lay(const UnfoundSheet& sheet, const UnfoundSheet::Cell& r, std::uint64_t key) {
            sheet_ = &sheet;
            Beam b;
            b.power = sheet.power(r);
            whole_ = largest(b.power);
            if (!(whole_ > 0.0)) {
                return;
            }
            const Real u = keyed_uniform(key, 0, 0, PURPOSE_LINE), v = keyed_uniform(key, 0, 1, PURPOSE_LINE);
            b.line = leaving(sheet, {r.a0 + u * (r.a1 - r.a0), r.b0 + v * (r.b1 - r.b0)}, key);
            b.corners = {leaving(sheet, {r.a0, r.b0}, key), leaving(sheet, {r.a1, r.b0}, key),
                         leaving(sheet, {r.a1, r.b1}, key), leaving(sheet, {r.a0, r.b1}, key)};
            b.spread = true;
            follow(b);
        }

    }  // namespace

    UnfoundDeposits follow_unfound(const Carrier& carrier, const AssembledScene& scene,
                                   const std::vector<UnfoundSheet>& sheets, const UnfoundCounts& counts,
                                   UnfoundWork* work) {
        if (counts.max_events < 1 || counts.max_steps < 1 || !(counts.branch_target >= 0.0)) {
            throw std::invalid_argument(
                "unfound: the events and the steps are counts of 1 or more, the target is 0 or more");
        }
        UnfoundDeposits out;
        if (sheets.empty()) {
            return out;
        }
        const std::vector<std::unique_ptr<EntryLocator>> locators = entry_locators(carrier, scene);
        // The cells go by runs of a fixed number, whose deposits are joined in their order whatever the threads.
        struct Run {
            std::size_t sheet = 0, first = 0;
        };
        std::vector<Run> runs;
        for (std::size_t s = 0; s < sheets.size(); ++s) {
            for (std::size_t k = 0; k < sheets[s].cells.size(); k += RUN) {
                runs.push_back({s, k});
            }
        }
        std::vector<UnfoundDeposits> parts(runs.size());
        // By sheet: whether a line of it met first the cell it is for.
        std::vector<char> met(sheets.size(), 0);
#pragma omp parallel
        {
            Walk walk(carrier, scene, counts, locators);
#pragma omp for schedule(dynamic, 1)
            for (std::size_t p = 0; p < runs.size(); ++p) {
                const UnfoundSheet& sheet = sheets[runs[p].sheet];
                walk.met_first = false;
                for (std::size_t k = runs[p].first; k < std::min(sheet.cells.size(), runs[p].first + RUN); ++k) {
                    walk.lay(sheet, sheet.cells[k], mix64(sheet.key ^ static_cast<std::uint64_t>(k)));
                }
                if (walk.met_first) {
#pragma omp atomic write
                    met[runs[p].sheet] = 1;
                }
                walk.work.answers += walk.out.answers;
                walk.work.arrivals += static_cast<long>(walk.out.arrivals.size());
                parts[p] = std::move(walk.out);
                walk.out = UnfoundDeposits{};
            }
#pragma omp critical(unfound_work)
            {
                if (work != nullptr) {
                    work->answers += walk.work.answers;
                    work->beams += walk.work.beams;
                    work->singles += walk.work.singles;
                    work->arrivals += walk.work.arrivals;
                }
            }
        }
        for (UnfoundDeposits& part : parts) {
            out.append(std::move(part));
        }
        if (work != nullptr) {
            std::map<int, bool> by_cell;
            for (std::size_t s = 0; s < sheets.size(); ++s) {
                bool& any = by_cell[sheets[s].turned_by];
                any = any || met[s] != 0;
            }
            for (const auto& [cell, any] : by_cell) {
                ++work->turning;
                work->unmet += any ? 0 : 1;
            }
        }
        return out;
    }

}  // namespace bolt::carry_detail
