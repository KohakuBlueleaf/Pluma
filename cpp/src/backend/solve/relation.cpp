#include "bolt/backend/solve/relation.hpp"

#include <stdexcept>
#include <string>

namespace bolt {

    EntryRelation make_relation(int entries, int unknowns, const std::vector<RelationValue>& values,
                                std::vector<Colour> kept, std::vector<Colour> lost, std::vector<char> by_lines,
                                const RelationMaking& made, const std::vector<RelationValue>& incident) {
        const std::size_t m = static_cast<std::size_t>(unknowns);
        if (entries < 0 || unknowns < entries || kept.size() != m || lost.size() != m) {
            throw std::invalid_argument("make_relation: kept and lost are by global unknown, the "
                                        "unknowns are the entries and more");
        }
        EntryRelation r;
        r.entries = entries;
        r.unknowns = unknowns;
        r.kept = std::move(kept);
        r.lost = std::move(lost);
        r.by_lines = std::move(by_lines);
        r.made = made;
        r.row_start.assign(m + 1, 0);
        r.col_start.assign(m + 1, 0);
        for (const RelationValue& v : values) {
            if (v.in < 0 || v.in >= unknowns || v.out < 0 || v.out >= unknowns) {
                throw std::invalid_argument("make_relation: an unknown is out of range");
            }
            r.row_start[static_cast<std::size_t>(v.in) + 1] += 1;
            r.col_start[static_cast<std::size_t>(v.out) + 1] += 1;
        }
        for (std::size_t i = 0; i < m; ++i) {
            r.row_start[i + 1] += r.row_start[i];
            r.col_start[i + 1] += r.col_start[i];
        }
        r.row_out.resize(values.size());
        r.row_weight.resize(values.size());
        r.col_in.resize(values.size());
        r.col_weight.resize(values.size());
        std::vector<int> row_fill(r.row_start.begin(), r.row_start.end() - 1);
        std::vector<int> col_fill(r.col_start.begin(), r.col_start.end() - 1);
        for (const RelationValue& v : values) {
            const std::size_t a = static_cast<std::size_t>(row_fill[static_cast<std::size_t>(v.in)]++);
            r.row_out[a] = v.out;
            r.row_weight[a] = v.weight;
            const std::size_t b = static_cast<std::size_t>(col_fill[static_cast<std::size_t>(v.out)]++);
            r.col_in[b] = v.in;
            r.col_weight[b] = v.weight;
        }
        if (!incident.empty()) {
            r.inc_start.assign(m + 1, 0);
            for (const RelationValue& v : incident) {
                if (v.in < 0 || v.in >= unknowns || v.out < entries || v.out >= unknowns) {
                    throw std::invalid_argument("make_relation: an incident value is on a private "
                                                "unknown below `unknowns`");
                }
                r.inc_start[static_cast<std::size_t>(v.out) + 1] += 1;
            }
            for (std::size_t i = 0; i < m; ++i) {
                r.inc_start[i + 1] += r.inc_start[i];
            }
            r.inc_in.resize(incident.size());
            r.inc_weight.resize(incident.size());
            std::vector<int> fill(r.inc_start.begin(), r.inc_start.end() - 1);
            for (const RelationValue& v : incident) {
                const std::size_t a = static_cast<std::size_t>(fill[static_cast<std::size_t>(v.out)]++);
                r.inc_in[a] = v.in;
                r.inc_weight[a] = v.weight;
            }
        }
        return r;
    }

    void apply_relation(const EntryRelation& r, const std::vector<Colour>& x, std::vector<Colour>& y) {
        if (x.size() < static_cast<std::size_t>(r.unknowns) || y.size() < static_cast<std::size_t>(r.unknowns)) {
            throw std::invalid_argument("apply_relation: x or y has fewer places than unknowns");
        }
        // In parallel only where the product is large enough to pay for the threads.
#pragma omp parallel for schedule(static) if (r.col_in.size() > 200000)
        for (int o = 0; o < r.unknowns; ++o) {
            Colour sum{};
            for (int k = r.col_start[static_cast<std::size_t>(o)]; k < r.col_start[static_cast<std::size_t>(o) + 1];
                 ++k) {
                sum = sum + r.col_weight[static_cast<std::size_t>(k)] *
                                x[static_cast<std::size_t>(r.col_in[static_cast<std::size_t>(k)])];
            }
            y[static_cast<std::size_t>(o)] = y[static_cast<std::size_t>(o)] + sum;
        }
    }

    long apply_relation_private(const EntryRelation& r, const std::vector<Colour>& x, std::vector<Colour>& y) {
        if (x.size() < static_cast<std::size_t>(r.unknowns) || y.size() < static_cast<std::size_t>(r.unknowns)) {
            throw std::invalid_argument("apply_relation_private: x or y has fewer places than "
                                        "unknowns");
        }
        long values = 0;
        for (int o = r.entries; o < r.unknowns; ++o) {
            Colour sum{};
            for (int k = r.col_start[static_cast<std::size_t>(o)]; k < r.col_start[static_cast<std::size_t>(o) + 1];
                 ++k) {
                sum = sum + r.col_weight[static_cast<std::size_t>(k)] *
                                x[static_cast<std::size_t>(r.col_in[static_cast<std::size_t>(k)])];
                ++values;
            }
            y[static_cast<std::size_t>(o)] = y[static_cast<std::size_t>(o)] + sum;
        }
        return values;
    }

    long apply_relation_incident(const EntryRelation& r, const std::vector<Colour>& x, std::vector<Colour>& y) {
        if (r.inc_start.empty()) {
            return 0;
        }
        if (x.size() < static_cast<std::size_t>(r.unknowns) || y.size() < static_cast<std::size_t>(r.unknowns)) {
            throw std::invalid_argument("apply_relation_incident: x or y has fewer places than "
                                        "unknowns");
        }
        long values = 0;
        for (int o = r.entries; o < r.unknowns; ++o) {
            Colour sum{};
            for (int k = r.inc_start[static_cast<std::size_t>(o)]; k < r.inc_start[static_cast<std::size_t>(o) + 1];
                 ++k) {
                sum = sum + r.inc_weight[static_cast<std::size_t>(k)] *
                                x[static_cast<std::size_t>(r.inc_in[static_cast<std::size_t>(k)])];
                ++values;
            }
            y[static_cast<std::size_t>(o)] = y[static_cast<std::size_t>(o)] + sum;
        }
        return values;
    }

    void apply_crossings(const EntryRelation& r, const std::vector<Colour>& x, std::vector<Colour>& y) {
        if (r.cross_start.empty()) {
            return;
        }
        for (int i = 0; i < r.unknowns; ++i) {
            const Colour xi = x[static_cast<std::size_t>(i)];
            for (int k = r.cross_start[static_cast<std::size_t>(i)]; k < r.cross_start[static_cast<std::size_t>(i) + 1];
                 ++k) {
                const std::size_t e = static_cast<std::size_t>(r.cross_entry[static_cast<std::size_t>(k)]);
                y[e] = y[e] + r.cross_weight[static_cast<std::size_t>(k)] * xi;
            }
        }
    }

}  // namespace bolt
