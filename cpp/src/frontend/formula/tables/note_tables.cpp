#include "note_tables.hpp"

#include <utility>

#include "../lines/kept_lines.hpp"

namespace bolt::detail::tables {

    namespace {

        // Gives `take` the columns of all elements in their order.
        template <class Take> void each_column(const Tau& tau, const Take& take) {
            for (const std::vector<Column>* columns : {&tau.in_columns, &tau.leave_columns}) {
                for (const Column& column : *columns) {
                    take(column);
                }
            }
        }

        std::vector<Real> values_of_slots(const Tau& tau) {
            std::vector<Real> out;
            each_column(tau, [&](const Column& c) {
                out.insert(out.end(), c.arrive_tau.begin(), c.arrive_tau.end());
                out.insert(out.end(), c.out_tau.begin(), c.out_tau.end());
            });
            return out;
        }

        void note_slots(const TabledCell& cell, const Tau& tau, FormulaTables* out) {
            each_column(tau, [&](const Column& c) {
                out->measure.push_back(c.nu);
                out->sink.push_back(c.sink);
                out->loss.push_back(c.loss);
                out->slot_to.insert(out->slot_to.end(), c.arrive.begin(), c.arrive.end());
                for (const int o : c.out) {
                    out->slot_to.push_back(cell.nA + o);
                }
                out->slot_first.push_back(static_cast<int>(out->slot_to.size()));
            });
            out->slot_share = values_of_slots(tau);
        }

        // What the lines of one element found.
        void note_lines(const Collector& c, int element, FormulaTables* out) {
            const auto line_of = [&](int gap) {
                return gap >= 0 ? static_cast<int>(c.line_of_gap[static_cast<std::size_t>(gap)]) : -1;
            };
            // (Every pair stands with its reverse behind it: Gaps::add.)
            for (std::size_t k = 0; k < c.triples.size(); k += 2) {
                const Triple& t = c.triples[k];
                out->pairs.push_back({element, line_of(t.gap), t.source, t.destination});
                out->pair_weight.push_back(t.weight);
            }
            for (const SinkEntry& s : c.sinks) {
                out->pairs.push_back({element, line_of(s.gap), s.source, -1});
                out->pair_weight.push_back(s.weight);
            }
            for (std::size_t k = 0; k < c.booked.size(); ++k) {
                const Booked& b = c.booked[k];
                const Noted& at = c.noted[k];
                out->arrivals.push_back({element, b.state, at.piece, at.side, at.patch, at.left, b.from_entry, at.point,
                                         at.travel, at.length, b.w});
            }
        }

        void note_matrix(const std::vector<std::vector<std::pair<int, Colour>>>& matrix, FormulaTables::Matrix* out) {
            for (const auto& column : matrix) {
                for (const auto& [l, share] : column) {
                    out->to.push_back(l);
                    out->share.push_back(share);
                }
                out->first.push_back(static_cast<int>(out->to.size()));
            }
        }

    }  // namespace

    std::vector<Real> weights_of_slots(const Tau& tau) {
        return values_of_slots(tau);
    }

    void note_tables(const TabledCell& cell, const KeptLines::Lines& lines, const Sums& sums, const Balance& balance,
                     const Tau& tau, std::vector<Real> weights, FormulaTables* out) {
        *out = FormulaTables{};
        out->wanted = true;
        out->entries = cell.nin;
        out->states = cell.nL;
        out->places = lines.places;
        out->directions = lines.directions;
        note_slots(cell, tau, out);
        out->slot_weight = std::move(weights);
        out->part_of.assign(static_cast<std::size_t>(cell.elements()), -1);
        for (std::size_t p = 0; p < balance.parts().size(); ++p) {
            for (const int element : balance.parts()[p]) {
                out->part_of[static_cast<std::size_t>(element)] = static_cast<int>(p);
            }
        }
        out->part_rounds = balance.rounds();
        for (int i = 0; i < cell.nin; ++i) {
            note_lines(lines.of_entry[static_cast<std::size_t>(i)], i, out);
        }
        for (int a = 0; a < cell.nA; ++a) {
            note_lines(lines.of_state[static_cast<std::size_t>(a)], cell.nin + cell.patches.leaving_of(a), out);
            out->patch_of.push_back(cell.patches.patch_of_arriving(a));
            out->reverse_of.push_back(cell.patches.leaving_of(a));
        }
        out->arrived_entries = sums.arrived_x;
        out->arrived_inside = sums.arrived_z;
        out->goes_on = tau.first_rays;
        note_matrix(tau.matrix_x, &out->of_entries);
        note_matrix(tau.matrix_z, &out->of_inside);
    }

}  // namespace bolt::detail::tables
