// What closing a node with lamps in it costs those who see it (docs/gaze.md 13; private to backend/gaze).
#pragma once

#include <vector>

#include "bolt/backend/gaze/instrument.hpp"

namespace bolt::gaze {

    // Whoever sees such a node whole, or not at all, gets the light that the lamps inside would send. Who sees it in
    // part, the share f, may be wrong by f (1 - f) of it at most, for the light stands elsewhere in the box than the
    // part that is seen; and who stands nearer than the box is wide may tell its places apart.
    class LampNodes {
    public:
        LampNodes(const World& world, const Measurement& measurement);

        // The nodes with fewer than two lamps inside, however deep: closed they save the reads nothing.
        const std::vector<int>& saving_nothing() const { return saving_nothing_; }
        // The closed nodes with lamps that stand now; those that would come to stand if this node opened.
        std::vector<int> standing() const;
        const std::vector<int>& inside(int node) const { return inside_[static_cast<std::size_t>(node)]; }
        // The sum over the receivers of their weight, the share that the node's light may have in what lamps bring
        // there, and f (1 - f): in beams, as a demand. The node need not stand.
        // And the share of the work of the reads that the node saves while it is closed: they ask for one lamp where
        // they would for all those inside. Pairs of a receiver and a lamp that lies before it are counted.
        struct Closed {
            Real seen_in_part = 0, saves = 0;
        };
        Closed closed(int node) const;

    private:
        const World& world_;
        const Measurement& measurement_;
        std::vector<Real> bounds_;  // by receiver, of all lamps together
        std::vector<std::vector<int>> inside_;
        std::vector<int> saving_nothing_;
        std::vector<long> lamps_in_;  // by cell: 1 of a lamp, all inside of a node
        long pairs_ = 0;              // of a receiver and a lamp before it
    };

}  // namespace bolt::gaze
