// The two solves behind one face, for the programs that hold them against a truth: the full solve
// (backend/frame) and the gaze (backend/gaze). Both are asked the same thing: the mean
// radiance that leaves an out-entry, in the cell's own numbering. Header only.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/frame/frame.hpp"
#include "bolt/backend/gaze/gaze.hpp"

namespace bolt::truth {

    class Solved {
    public:
        virtual ~Solved() = default;
        // Whether the cell has an answer (a cell that is not in the gaze's solve has none).
        virtual bool known(int c) const = 0;
        virtual const CellEntries& entries(int c) = 0;
        // The radiance that leaves by the out-entry, its mean over it.
        virtual Colour leaving(int c, int out) = 0;
        // Whether the measurement asks for the light of the cell's piece at all (the full solve makes all light; the
        // gaze leaves an entry without demand without light).
        virtual bool wanted(int c, int piece) = 0;
        // The flux on all private unknowns of the cell, after the material.
        virtual Colour on_private(int c) = 0;
        virtual const Carrier& carrier() const = 0;
        virtual std::string summary() const = 0;
    };

    struct SolveCounts {
        int events = 0, steps = 0, rounds = 0;
        int handover_m = 0, table_s = 0, cut_side = 0;
        long lamp_lines = 0;
        Real table_c = 0.0;
        FieldBuildCounts passage;
        std::uint64_t stream = 0;
    };

    class FullSolved final : public Solved {
    public:
        FullSolved(std::vector<UnifiedCell> cells, const SolveCounts& k) {
            FrameCounts f;
            f.handover_m = k.handover_m;
            f.table_s = k.table_s;
            f.cut_side = k.cut_side;
            f.table_c = k.table_c;
            f.builder = k.passage;
            f.builder.share = ShareSetting::ALL_FIELD;
            f.solve.max_rounds = k.rounds;
            LampCounts lamp;
            lamp.lines = k.lamp_lines;
            lamp.direction_side = 16;
            lamp.sequence_length = 4;
            lamp.max_events = k.events;
            lamp.max_steps = k.steps;
            lamp.stream = k.stream;
            // All light that a broad event sends is kept in the field: at an event with a row, in the lamp end and
            // in the relation, and at the exits of private unknowns (f.builder.share too). The share that goes on as
            // a line "by need" is light as well, but it is not in what an out-entry sends on, which is read here.
            lamp.event_share = 0.0;
            lamp.share = ShareSetting::ALL_FIELD;
            KeptCounts lines;
            lines.l_p = k.passage.l_p;
            lines.l_d = k.passage.l_d;
            lines.max_events = k.events;
            lines.max_steps = k.steps;
            lines.stream = k.stream + 2000;
            lines.event_share = 0.0;
            lines.share = ShareSetting::ALL_FIELD;
            std::vector<Stage> stages = standard_stages(lamp);
            stages.push_back(kept_relation_stage(lines));
            frame_ = std::make_unique<FrameResult>(run_frame(std::move(cells), f, stages));
        }
        bool known(int) const override { return true; }
        const CellEntries& entries(int c) override { return frame_->scene().cell_entries[static_cast<std::size_t>(c)]; }
        Colour leaving(int c, int out) override {
            const int g =
                frame_->scene().numbering.out_global[static_cast<std::size_t>(c)][static_cast<std::size_t>(out)];
            return (1.0 / frame_->scene().measure(g)) * frame_->solution().u[static_cast<std::size_t>(g)];
        }
        bool wanted(int, int) override { return true; }
        Colour on_private(int c) override {
            // The sets of a cell follow each other, and the cells' in turn: up to the next cell's first.
            Colour sum{};
            const EntryNumbering& numbering = frame_->scene().numbering;
            const std::vector<int>& sets = numbering.private_first.at(static_cast<std::size_t>(c));
            int end = sets.empty() ? 0 : numbering.unknown_count;
            for (const std::vector<int>& other : numbering.private_first) {
                end = !sets.empty() && !other.empty() && other.front() > sets.front() ? std::min(end, other.front())
                                                                                      : end;
            }
            for (int p = sets.empty() ? end : sets.front(); p < end; ++p) {
                sum = sum + frame_->solution().u[static_cast<std::size_t>(p)];
            }
            return sum;
        }
        const Carrier& carrier() const override { return frame_->carrier(); }
        // With where the light put into the solve went, as shares of it (the channels' mean).
        std::string summary() const override {
            const FieldLedger& l = frame_->solution().ledger;
            const LampLedger& m = frame_->products.get<LampLedger>(product::LAMP_LEDGER);
            const auto mean = [](Colour c) { return (c.x + c.y + c.z) / 3.0; };
            const Real in = mean(l.S + l.laid_in);
            char text[320];
            std::snprintf(text, sizeof text,
                          "%zu cells, %d entries, %d rounds; put in %.5g; of it to the sink %.4f, taken in the cells "
                          "%.4f, cut %.1e, lost %.1e, lost by lines %.1e, left %.1e; before the field cut %.1e, lost "
                          "%.1e",
                          frame_->cells().size(), frame_->scene().numbering.entry_count, frame_->solution().rounds,
                          static_cast<double>(in), static_cast<double>(mean(l.sink) / in),
                          static_cast<double>(mean(l.absorbed + l.taken) / in), static_cast<double>(mean(l.cut) / in),
                          static_cast<double>(mean(l.lost_in_cell + l.lost_in_transport) / in),
                          static_cast<double>(mean(l.lost_by_lines) / in), static_cast<double>(mean(l.residual) / in),
                          static_cast<double>(mean(m.cut) / in), static_cast<double>(mean(m.lost) / in));
            return text;
        }
        const FrameResult& frame() const { return *frame_; }

    private:
        std::unique_ptr<FrameResult> frame_;
    };

    class GazeSolved final : public Solved {
    public:
        // `store` keeps the assets from one world to the next, and outlives this.
        GazeSolved(std::vector<UnifiedCell> cells, const CarryCamera& camera, const FieldBuildCounts& passage,
                   int cut_side, const gaze::GazeCounts& k, gaze::AssetStore& store)
            : cells_(std::move(cells)) {
            std::vector<const UnifiedCell*> pointers;
            for (const UnifiedCell& c : cells_) {
                pointers.push_back(&c);
            }
            carrier_ = std::make_unique<Carrier>(pointers);
            world_ = std::make_unique<gaze::World>(*carrier_, passage, cut_side, store);
            frame_ = gaze::solve_from(*world_, camera, k);
        }
        bool known(int c) const override { return frame_.light.cells.count(c) != 0; }
        const CellEntries& entries(int c) override { return world_->asset(c).entries; }
        Colour leaving(int c, int out) override {
            // The light holds what is reflected; the emission is the cell's own (docs/gaze.md 2, 7).
            const std::size_t o = static_cast<std::size_t>(out);
            const gaze::Asset& asset = world_->asset(c);
            return (1.0 / asset.entries.out_measure[o]) * (frame_.light.cells.at(c).out[o] + asset.emitted_out[o]);
        }
        bool wanted(int c, int piece) override {
            const auto found = frame_.region.demand.find(c);
            if (found == frame_.region.demand.end()) {
                return false;
            }
            const EntryGroup in = entries(c).in_group[static_cast<std::size_t>(piece)];
            for (int k = 0; k < in.count; ++k) {
                const Colour w = found->second.in[static_cast<std::size_t>(in.first + k)];
                if (w.x > 0.0 || w.y > 0.0 || w.z > 0.0) {
                    return true;
                }
            }
            return false;
        }
        Colour on_private(int c) override {
            Colour sum{};
            const auto found = frame_.light.cells.find(c);
            if (found != frame_.light.cells.end()) {
                for (const std::vector<Colour>& set : found->second.sets) {
                    for (const Colour& p : set) {
                        sum = sum + p;
                    }
                }
            }
            return sum;
        }
        const Carrier& carrier() const override { return *carrier_; }
        std::string summary() const override { return gaze::report(*world_, frame_); }
        gaze::World& world() { return *world_; }
        const gaze::Frame& frame() const { return frame_; }

    private:
        std::vector<UnifiedCell> cells_;
        std::unique_ptr<Carrier> carrier_;
        std::unique_ptr<gaze::World> world_;
        gaze::Frame frame_;
    };

    // The mean radiance that leaves a face, over its pieces that hold demand: the others have no answer to be held
    // against. `unasked` counts them.
    inline Colour mean_leaving(GazeSolved& s, int cell, int face, int* unasked) {
        const CellEntries& e = s.entries(cell);
        std::map<int, bool> held;
        for (std::size_t piece = 0; piece < e.pieces.size(); ++piece) {
            if (e.pieces[piece].face == face) {
                const bool asked = s.wanted(cell, static_cast<int>(piece));
                held[static_cast<int>(piece)] = asked;
                *unasked += asked ? 0 : 1;
            }
        }
        Colour sum{};
        Real measure = 0.0;
        for (int o = 0; o < e.out_count(); ++o) {
            const std::size_t at = static_cast<std::size_t>(o);
            const auto found = held.find(e.out_ref[at].piece);
            if (found != held.end() && found->second) {
                sum = sum + e.out_measure[at] * s.leaving(cell, o);
                measure += e.out_measure[at];
            }
        }
        return measure > 0.0 ? (1.0 / measure) * sum : Colour{};
    }

}  // namespace bolt::truth
