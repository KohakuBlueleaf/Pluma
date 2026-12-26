// The rows a cell writes for a line of the follower.
#pragma once

#include <utility>
#include <vector>

#include "../follow.hpp"

namespace bolt {
    namespace lamp_detail {

        // Where a cell writes the row of an event: the out-entries and private
        // unknowns it names, in the assembly's numbering, added to the follower's S.
        class Follower::Rows : public Receiver {
        public:
            explicit Rows(Follower& f) : f_(f) {}
            // A cell's first visit in KEPT mode: its rows are the MIXED block's: discarded.
            bool discard = false;
            void begin(int cell) {
                cell_ = cell;
                sum = Colour{};
                calls = 0;
                written.clear();
                incident_written.clear();
            }
            // Takes the share r of the rows written since begin() back out of S (that share goes
            // on as the event's field-law line) and returns exactly the weight taken, a channel each:
            // the line carries that weight on, no more and no less.
            Colour give_back(Real r) {
                Colour taken{};
                for (const auto& [g, w] : written) {
                    f_.buffer_[g] = f_.buffer_[g] - r * w;
                    taken = taken + r * w;
                }
                // The incident light is shared exactly as the row is: the share r of it goes on with
                // the event's field-law line.
                for (const auto& [g, w] : incident_written) {
                    f_.buffer_[3 * f_.unknowns_ + g] = f_.buffer_[3 * f_.unknowns_ + g] - r * w;
                }
                sum = sum - taken;
                return taken;
            }
            // Puts `taken` (a give_back no line carried on) back into S where it was taken from.
            void restore(Real r) {
                Colour taken{};
                for (const auto& [g, w] : written) {
                    f_.buffer_[g] = f_.buffer_[g] + r * w;
                    taken = taken + r * w;
                }
                for (const auto& [g, w] : incident_written) {
                    f_.buffer_[3 * f_.unknowns_ + g] = f_.buffer_[3 * f_.unknowns_ + g] + r * w;
                }
                sum = sum + taken;
            }
            void add(const Unknown& u, Colour weight) override {
                if (f_.tally_ || discard) {
                    return;
                }
                const std::size_t g = static_cast<std::size_t>(f_.global_unknown(cell_, u));
                f_.touch(g);
                f_.buffer_[g] = f_.buffer_[g] + weight;
                sum = sum + weight;
                calls += 1;
                written.push_back({g, weight});
            }
            // The light ARRIVING at the unknown before the response, beside the row's weight (which is
            // after it), for a line carrying LIGHT: a vector parallel to S, shared by the event exactly as
            // the row is (give_back, restore). It holds no correction: the correction's source is not
            // light a line brought.
            void add_incident(const Unknown& u, Colour incident) override {
                if (f_.tally_ || discard) {
                    return;
                }
                const std::size_t g = static_cast<std::size_t>(f_.global_unknown(cell_, u));
                f_.touch(3 * f_.unknowns_ + g);
                f_.buffer_[3 * f_.unknowns_ + g] = f_.buffer_[3 * f_.unknowns_ + g] + incident;
                incident_written.push_back({g, incident});
            }
            std::vector<std::pair<std::size_t, Colour>> written, incident_written;
            // The total of the rows written since begin(), and how many were.
            Colour sum{};
            long calls = 0;

        private:
            Follower& f_;
            int cell_ = -1;
        };

    }  // namespace lamp_detail
}  // namespace bolt
