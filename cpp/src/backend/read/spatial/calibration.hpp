// The calibration of the scattered light C by the lines (docs/implementation/readers.md 7.1, "Calibration of the
// complement"): over the receivers of one repetition, each with C at its place and a second estimate of it by one line.
#pragma once

#include <array>
#include <map>
#include <span>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/stats.hpp"
#include "bolt/core/sum.hpp"

namespace bolt {

    // Where a beam of view landed and C is calibrated; cell -1: nowhere. `mass`: the surface it stands for, in any unit
    // that all receivers share. `open`: its line met light that C holds and nothing gives it.
    struct BroadReceiver {
        int cell = -1, chart = -1;
        Vec3 local{};
        Real mass = 0;
        bool open = false;
        Colour field{}, continuation{};
        // The beam's light, C in it: the correction is added to it.
        Colour light{};
    };

    // The sums of one node of the broad correction, each with its error. The difference V - F is formed for each sample
    // before it is summed, never as the difference of two sums; one sample alone gives no correction.
    class BroadNode {
    public:
        // A sample of weight a with the continuation V and the field F it was met with.
        void add(Real a, const Colour& continuation, const Colour& field);
        // A sample whose continuation lacks light that the field holds: the others alone would stand for the
        // directions that were answered, so the node corrects nothing.
        void leave_open() { open_ = true; }
        // The relative correction of channel i: the trusted share of the summed difference, over the summed field.
        Real response(int i) const;

    private:
        CompensatedSum field_[3], difference_[3], square_[3], mass_, mass2_;
        bool open_ = false;
    };

    // What the broad correction needs of the cells and no repetition changes: the pitch of each cell's nodes and,
    // where the cell declares barriers, the metric of each chart that has them (the chart's own coordinates for its
    // nodes, so that two sides of a dark strip share no node). Made once for a read.
    struct BroadLayout {
        // Only a cell of the solution is asked (`known` by cell, null: all are): another may never have made what its
        // barriers are taken from.
        BroadLayout(const Carrier& cells, const std::vector<char>* known);
        std::vector<Real> pitch;
        std::vector<std::map<int, SurfaceMetric>> barriers;
    };
    // The nodes of one calibration, in two steps: they are filled, and what they say is applied to the receivers. What
    // fills them need not be what they are applied to.
    class BroadNodes {
    public:
        // The layout must outlive it.
        explicit BroadNodes(const BroadLayout& layout) : layout_(layout) {}
        // Adds to the nodes about each receiver its two estimates of C, by its mass and the nodes' weights there.
        void fill(std::span<const BroadReceiver> receivers, ReadStats& stats);
        // Adds to the light of every receiver what the nodes about it say that C lacks there.
        void apply(std::span<BroadReceiver> receivers, ReadStats& stats) const;
        // Calls `f` with every node and its key: the cell, the chart and the place in its lattice.
        template <class F> void each(F&& f) const {
            for (const auto& part : parts_) {
                for (const auto& [key, node] : part) {
                    f(key, node);
                }
            }
        }

    private:
        // The cell, the chart and the place in its lattice.
        using Key = std::array<int, 5>;
        // Whether a receiver is one at all.
        bool takes(const BroadReceiver& at) const;
        // Calls `f` with the key of each node about the receiver and its weight there.
        template <class F> void about(const BroadReceiver& at, F&& f) const;

        const BroadLayout& layout_;
        // The nodes, in parts that threads fill beside each other: a node's key alone says which part has it.
        std::array<std::map<Key, BroadNode>, 256> parts_;
        static std::size_t part_of(const Key& key);
    };

}  // namespace bolt
