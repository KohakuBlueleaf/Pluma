#include "bolt/backend/read/front/complement_of.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <stdexcept>

namespace bolt::front {

    namespace {

        bool lit(Colour v) {
            return v.x != 0 || v.y != 0 || v.z != 0;
        }

        // The deposits of T, before the response, by unknown: what the relation makes of the light in its first
        // flight, without its lines that only passed, and what the lamps' lines brought after an event. At zero
        // event sharing these are the direct lines and the turned chains; light that has entered a field response
        // is not among them.
        std::vector<Colour> turned_deposits(const AssembledScene& scene, const FieldSolution& solution,
                                            const EntryRelation& relation, OpCount* multiply_adds) {
            // Before the response the relation sees the whole first flight on the in-entries.
            std::vector<Colour> incidence = solution.first_z;
            for (const auto& group : scene.numbering.in_global) {
                for (const int j : group) {
                    const auto g = static_cast<std::size_t>(j);
                    incidence[g] = solution.first_in[g];
                }
            }
            std::vector<Colour> turned(incidence.size());
            *multiply_adds += apply_relation_incident(relation, incidence, turned);
            for (std::size_t j = 0; j < turned.size(); ++j) {
                turned[j] = (turned[j] - solution.first_rel[j]) + solution.after_first[j];
            }
            return turned;
        }

        // What the relation laid on the private unknowns, after the response, from C alone. A side of squares holds
        // its deposits as leaving light, so nothing can be taken out of them: the rows that the first flight touched
        // are summed again on the rest, in their order, never as a difference of two large sums. The others stay.
        std::vector<Colour> landed_from_complement(const FieldSolution& solution, const EntryRelation& relation,
                                                   OpCount* multiply_adds) {
            const std::vector<Colour>& first = solution.first_relation_input;
            const std::size_t unknowns = first.size();
            const bool reusable = solution.relation_landed.size() == unknowns;
            std::vector<Colour> landed = solution.relation_landed;
            landed.resize(unknowns);
            for (int o = relation.entries; o < relation.unknowns; ++o) {
                const int start = relation.col_start[static_cast<std::size_t>(o)],
                          end = relation.col_start[static_cast<std::size_t>(o) + 1];
                if (reusable && std::none_of(relation.col_in.begin() + start, relation.col_in.begin() + end,
                                             [&](int j) { return lit(first[static_cast<std::size_t>(j)]); })) {
                    continue;
                }
                Colour sum{};
                for (int k = start; k < end; ++k) {
                    const auto j = static_cast<std::size_t>(relation.col_in[static_cast<std::size_t>(k)]);
                    const Colour v = solution.u[j] + solution.xu[j] - first[j];
                    if (lit(v)) {
                        sum = sum + relation.col_weight[static_cast<std::size_t>(k)] * v;
                        ++*multiply_adds;
                    }
                }
                landed[static_cast<std::size_t>(o)] = sum;
            }
            return landed;
        }

        // A zero sum of samples alone does not exclude an unresolved caustic: every cell must say so too.
        bool nothing_turns(const Carrier& carrier, const std::vector<Colour>& turned) {
            if (std::any_of(turned.begin(), turned.end(), lit)) {
                return false;
            }
            for (int c = 0; c < carrier.count(); ++c) {
                const Abilities& a = carrier.cell(c).abilities;
                if (!a.has(Ability::EMPTY) && !(a.has(Ability::PASSES_UNCHANGED) && a.has(Ability::DIFFUSE_SUPPORT))) {
                    return false;
                }
            }
            return true;
        }

    }  // namespace

    ScatteredBefore said_of(const Complement& complement) {
        ScatteredBefore out;
        for (const Complement::Cell& cell : complement.cells) {
            out.given.push_back(cell.given ? 1 : 0);
            out.open.push_back(cell.open);
        }
        return out;
    }

    Complement complement_of(const Carrier& carrier, const AssembledScene& scene, const FieldSolution& solution,
                             const EntryRelation& relation) {
        Complement out;
        const auto unknowns = static_cast<std::size_t>(relation.unknowns);
        if (!relation.tagged || unknowns == 0 || solution.first_in.size() != unknowns ||
            solution.first_z.size() != unknowns || solution.first_rel.size() != unknowns ||
            solution.after_first.size() != unknowns) {
            return out;
        }
        if (solution.first_relation_input.size() != unknowns) {
            throw std::logic_error("Flight: incomplete incidence provenance");
        }
        const std::vector<Colour> turned = turned_deposits(scene, solution, relation, &out.multiply_adds);
        const std::vector<Colour> landed = landed_from_complement(solution, relation, &out.multiply_adds);
        out.nothing_turns = nothing_turns(carrier, turned);
        out.cells.resize(static_cast<std::size_t>(carrier.count()));
        for (std::size_t c = 0; c < out.cells.size(); ++c) {
            const Abilities& a = carrier.cell(static_cast<int>(c)).abilities;
            if (!a.has(Ability::FLIGHT_PARTITION) || !a.separate_tail || c >= solution.flight_local.size() ||
                !solution.flight_local[c] || c >= solution.products.size()) {
                continue;
            }
            const auto& products = solution.products[c];
            const auto after_first = products.find("scattered_arrival");
            const auto slopes = products.find("scattered_slopes");
            if (after_first == products.end() || slopes == products.end() || after_first->second.empty() ||
                slopes->second.size() != 2 * after_first->second.size()) {
                continue;
            }
            const std::vector<int>& sets = scene.numbering.private_first.at(c);
            const std::size_t states = after_first->second.size();
            if (sets.size() != 1 || static_cast<std::size_t>(sets.front()) > unknowns ||
                states > unknowns - static_cast<std::size_t>(sets.front())) {
                continue;
            }
            const auto own = [&](const std::vector<Colour>& of) {
                return std::span<const Colour>(of).subspan(static_cast<std::size_t>(sets.front()), states);
            };
            Complement::Cell& cell = out.cells[c];
            cell.given = true;
            cell.arriving = after_first->second;
            a.separate_tail(own(turned), cell.arriving, cell.slopes);
            if (a.directional_landed) {
                cell.leaving = a.directional_landed(own(landed));
            }
        }
        return out;
    }

}  // namespace bolt::front
