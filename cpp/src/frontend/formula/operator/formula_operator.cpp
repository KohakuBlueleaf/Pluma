#include "formula_operator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <numeric>

#include "bolt/core/for_all.hpp"
#include "bolt/core/squares.hpp"

namespace bolt {

    namespace detail {

        std::vector<Colour> ArrivalTables::field_flux(const std::vector<Colour>& in_flux,
                                                      const std::vector<Colour>& leaving_flux) const {
            std::vector<Colour> out(static_cast<std::size_t>(arriving));
            for (std::size_t k = 0; k < sx_val.size(); ++k) {
                out[static_cast<std::size_t>(sx_row[k])] =
                    out[static_cast<std::size_t>(sx_row[k])] + sx_val[k] * in_flux[static_cast<std::size_t>(sx_col[k])];
            }
            for (std::size_t k = 0; k < sz_val.size(); ++k) {
                out[static_cast<std::size_t>(sz_row[k])] =
                    out[static_cast<std::size_t>(sz_row[k])] +
                    sz_val[k] * leaving_flux[static_cast<std::size_t>(sz_col[k])];
            }
            return out;
        }

        void ArrivalTables::field_row(int a, const std::function<void(int, Real)>& in,
                                      const std::function<void(int, Real)>& leaving) const {
            std::call_once(by_row_, [this] {
                const auto order = [this](const std::vector<int>& row) {
                    ByRow by;
                    by.first.assign(static_cast<std::size_t>(arriving) + 1, 0);
                    for (const int r : row) {
                        ++by.first[static_cast<std::size_t>(r) + 1];
                    }
                    std::partial_sum(by.first.begin(), by.first.end(), by.first.begin());
                    std::vector<int> next(by.first.begin(), by.first.end() - 1);
                    by.place.resize(row.size());
                    for (std::size_t k = 0; k < row.size(); ++k) {
                        by.place[static_cast<std::size_t>(next[static_cast<std::size_t>(row[k])]++)] =
                            static_cast<int>(k);
                    }
                    return by;
                };
                sx_by_row_ = order(sx_row);
                sz_by_row_ = order(sz_row);
            });
            const auto give = [a](const ByRow& by, const std::vector<int>& cols, const std::vector<Real>& vals,
                                  const std::function<void(int, Real)>& to) {
                const auto r = static_cast<std::size_t>(a);
                for (int k = by.first.at(r); k < by.first.at(r + 1); ++k) {
                    const auto at = static_cast<std::size_t>(by.place[static_cast<std::size_t>(k)]);
                    to(cols[at], vals[at]);
                }
            };
            give(sx_by_row_, sx_col, sx_val, in);
            give(sz_by_row_, sz_col, sz_val, leaving);
        }

        // The columns of the tables that one thread takes at a time.
        constexpr std::size_t COLUMNS_TOGETHER = 256;

        Operator form_operator(const Tau& tau, const PatchSet& patches, const CellEntries& entries) {
            Operator op;
            const int nA = patches.arriving_count(), nL = patches.leaving_count(), nin = entries.in_count();
            auto arrival = std::make_shared<ArrivalTables>();
            arrival->arriving = nA;
            arrival->leaving = nL;
            arrival->in_count = nin;
            arrival->albedo.assign(static_cast<std::size_t>(nA), Colour{});
            for (int a = 0; a < nA; ++a) {
                const int p = patches.patch_of_arriving(a);
                arrival->area.push_back(patches.patch(p).measure);
                arrival->uniform.push_back(patches.patch(p).uniform ? 1 : 0);
                arrival->leaving_of.push_back(patches.leaving_of(a));
                // The albedo of a uniform side is B's: the first entry of its column (the mean of the
                // law's response at the tables' lines), which the declared measure rho nu_hat uses.
                if (patches.patch(p).uniform && !tau.matrix_z[static_cast<std::size_t>(a)].empty()) {
                    arrival->albedo[static_cast<std::size_t>(a)] =
                        tau.matrix_z[static_cast<std::size_t>(a)].front().second;
                }
            }

            // B applied to the columns of the tables: by column, the sum over the arriving states of B[. <- a] tau[a],
            // by leaving state, each added up in the order of the arriving states.
            using Values = std::vector<std::pair<int, Colour>>;
            const auto applied = [](const std::vector<Values>& matrix, const std::vector<Column>& columns) {
                std::vector<Values> out(columns.size());
                for_all(columns.size(), COLUMNS_TOGETHER, [&](std::size_t c) {
                    const Column& col = columns[c];
                    Values terms;
                    for (std::size_t k = 0; k < col.arrive.size(); ++k) {
                        for (const auto& [l, b] : matrix[static_cast<std::size_t>(col.arrive[k])]) {
                            terms.push_back({l, col.arrive_tau[k] * b});
                        }
                    }
                    std::stable_sort(terms.begin(), terms.end(),
                                     [](const auto& a, const auto& b) { return a.first < b.first; });
                    for (auto at = terms.begin(); at != terms.end();) {
                        const int l = at->first;
                        Colour sum{};
                        for (; at != terms.end() && at->first == l; ++at) {
                            sum = sum + at->second;
                        }
                        out[c].push_back({l, sum});
                    }
                });
                return out;
            };
            const std::vector<Values> in_mixed = applied(tau.matrix_x, tau.in_columns),
                                      private_mixed = applied(tau.matrix_z, tau.leave_columns);

            auto& first_rays = op.part.first_rays.emplace(static_cast<std::size_t>(nin));
            for_all(static_cast<std::size_t>(nin), COLUMNS_TOGETHER, [&](std::size_t i) {
                const Column& col = tau.in_columns[i];
                for (std::size_t k = 0; k < col.arrive.size(); ++k) {
                    first_rays[i] =
                        first_rays[i] + col.arrive_tau[k] * tau.first_rays.at(static_cast<std::size_t>(col.arrive[k]));
                }
            });
            std::vector<int> group_in(static_cast<std::size_t>(nin)), group_private(static_cast<std::size_t>(nL));
            for (int i = 0; i < nin; ++i) {
                group_in[static_cast<std::size_t>(i)] = entries.in_ref[static_cast<std::size_t>(i)].piece;
            }
            std::iota(group_private.begin(), group_private.end(), 0);

            // The four blocks and the two arrival tables, each by one thread.
            const int pieces = static_cast<int>(entries.pieces.size());
            const SetId in{SetKind::IN, 0}, out{SetKind::OUT, 0}, priv{SetKind::PRIVATE, 0};
            op.part.blocks.resize(4);
            const auto block = [&](std::size_t number, SetId from, SetId to, Arrival arrives,
                                   const std::vector<int>& group, int groups, const auto& each_value) {
                std::vector<int> rows, cols;
                std::vector<Colour> vals;
                for (std::size_t c = 0; c < group.size(); ++c) {
                    each_value(c, [&](int row, Colour v) {
                        rows.push_back(row);
                        cols.push_back(static_cast<int>(c));
                        vals.push_back(v);
                    });
                }
                Block& b = op.part.blocks[number];
                b.from = from;
                b.to = to;
                b.arrival = arrives;
                b.payload = make_sparse_block(rows, cols, vals, group, groups);
            };
            const auto passing = [](const std::vector<Column>& columns) {
                return [&columns](std::size_t c, const auto& put) {
                    const Column& col = columns[c];
                    for (std::size_t k = 0; k < col.out.size(); ++k) {
                        put(col.out[k], Colour{col.out_tau[k], col.out_tau[k], col.out_tau[k]});
                    }
                };
            };
            const auto mixed = [](const std::vector<Values>& values) {
                return [&values](std::size_t c, const auto& put) {
                    for (const auto& [l, v] : values[c]) {
                        put(l, v);
                    }
                };
            };
            const auto arrivals = [](const std::vector<Column>& columns, std::vector<int>* row,
                                     std::vector<int>* column, std::vector<Real>* value) {
                for (std::size_t c = 0; c < columns.size(); ++c) {
                    row->insert(row->end(), columns[c].arrive.begin(), columns[c].arrive.end());
                    column->insert(column->end(), columns[c].arrive.size(), static_cast<int>(c));
                    value->insert(value->end(), columns[c].arrive_tau.begin(), columns[c].arrive_tau.end());
                }
            };
            const std::array<std::function<void()>, 6> parts{
                [&] { block(0, in, out, Arrival::KEPT, group_in, pieces, passing(tau.in_columns)); },
                [&] { block(1, in, priv, Arrival::MIXED, group_in, pieces, mixed(in_mixed)); },
                [&] { block(2, priv, priv, Arrival::MIXED, group_private, nL, mixed(private_mixed)); },
                [&] { block(3, priv, out, Arrival::MIXED, group_private, nL, passing(tau.leave_columns)); },
                [&] { arrivals(tau.in_columns, &arrival->sx_row, &arrival->sx_col, &arrival->sx_val); },
                [&] { arrivals(tau.leave_columns, &arrival->sz_row, &arrival->sz_col, &arrival->sz_val); },
            };
            for_all(parts.size(), 1, [&](std::size_t number) { parts[number](); });
            const auto stored = [&](std::size_t number) {
                return static_cast<long>(std::get<SparseBlock>(op.part.blocks[number].payload).vals.size());
            };
            op.stored = stored(0) + stored(1) + stored(2) + stored(3);
            op.part.sets.push_back({"patches", nL, 1});
            for (int p = 0; p < patches.count(); ++p) {
                const Patch& at = patches.patch(p);
                PrivatePlace place;
                place.first = patches.leaving_first(p);
                place.count = (p + 1 < patches.count() ? patches.leaving_first(p + 1) : nL) - place.first;
                // (A box of a medium lies on no surface.)
                place.surface = at.box ? -1 : at.surface;
                place.at = at.centroid;
                place.u = at.frame.t1;
                place.v = at.frame.t2;
                place.normal = at.frame.m;
                place.side = 2 * std::max(at.half.x, at.half.y);
                place.area = at.area;
                place.neighbours = at.row_neighbours;
                for (const int f : at.fragments) {
                    const Poly3& poly = patches.fragments()[static_cast<std::size_t>(f)].poly;
                    for (std::size_t k = 1; k + 1 < poly.size(); ++k) {
                        place.triangles.push_back({poly[0], poly[k], poly[k + 1]});
                    }
                }
                op.part.sets.back().places.push_back(place);
            }
            op.sx = static_cast<long>(arrival->sx_val.size());
            op.sz = static_cast<long>(arrival->sz_val.size());
            op.ex = stored(0);
            op.ez = stored(3);
            for (const auto& col : tau.matrix_x) {
                op.matrix += static_cast<long>(col.size());
            }
            for (const auto& col : tau.matrix_z) {
                op.matrix += static_cast<long>(col.size());
            }

            // The declared quadrature: nu_hat of every in-entry; of a private unknown the
            // measure the diagonal blocks are reciprocal in (B nu_hat for a uniform side).
            QuadratureMeasure measure;
            for (int i = 0; i < nin; ++i) {
                const Real nu = tau.in_columns[static_cast<std::size_t>(i)].nu;
                measure.in.push_back(nu);
                const Real own = entries.in_measure[static_cast<std::size_t>(i)];
                const Real gap = std::abs(nu - own) / own;
                op.measure_gap = std::max(op.measure_gap, gap);
                op.measure_gap_mean += gap / std::max(1, nin);
            }
            std::vector<Colour> priv_measure(static_cast<std::size_t>(nL));
            for (int l = 0; l < nL; ++l) {
                const Real nu = tau.leave_columns[static_cast<std::size_t>(l)].nu;
                const int p = patches.patch_of_leaving(l);
                const Colour b = patches.patch(p).uniform
                                     ? arrival->albedo[static_cast<std::size_t>(patches.arriving_of(l))]
                                     : Colour{1.0, 1.0, 1.0};
                priv_measure[static_cast<std::size_t>(l)] = {b.x * nu, b.y * nu, b.z * nu};
                measure.private_blocks_by_law = measure.private_blocks_by_law || !patches.patch(p).uniform;
            }
            measure.sets.push_back(std::move(priv_measure));
            op.part.quadrature = std::move(measure);

            // The emitters' light: the flux a uniform emitting side sends, L_e pi m (m the measure of
            // its unknown: a uniform emission gives a uniform field), on its unknown.
            SourceVector e;
            e.set = priv;
            e.arrival_class = 0;
            e.values.assign(static_cast<std::size_t>(nL), Colour{});
            // The form is the whole of the cell's light or it is not given: where a side emits that is not uniform
            // (partly covered) the cell's lines carry all of it; and where the cell holds a surface with a branch
            // (a mirror, glass, a coat, a straight pass) the lamp's light meets it, and the matrix B, a bin
            // average of the response over the squares of directions, is not what carries a branch: its lines do.
            // The table itself says it: where any line of an in-entry's first event went on as a line (a first ray,
            // a branch or a narrow lobe, at whatever point and direction the table's lines fell), the form is not
            // given.
            bool emits = false, whole = true, rays_out = false;
            for (const Colour& r : *op.part.first_rays) {
                rays_out = rays_out || r.x > 0.0 || r.y > 0.0 || r.z > 0.0;
            }
            for (int p = 0; p < patches.count(); ++p) {
                const Patch& P = patches.patch(p);
                const bool lit = P.emitted.x > 0.0 || P.emitted.y > 0.0 || P.emitted.z > 0.0;
                whole = whole && (P.uniform || !lit) && !P.branch;
                if (P.uniform && lit) {
                    const Real flux = PI * P.measure;
                    e.values[static_cast<std::size_t>(patches.leaving_first(p))] = {
                        P.emitted.x * flux, P.emitted.y * flux, P.emitted.z * flux};
                    emits = true;
                }
            }
            if (emits && whole && !rays_out) {
                op.source.push_back(std::move(e));
            }
            op.arrival = arrival;
            return op;
        }

        namespace {

            bool finite(Real v) {
                return std::isfinite(v);
            }

            bool finite(const Colour& c) {
                return finite(c.x) && finite(c.y) && finite(c.z);
            }

            // The first non-finite number of a column of the tables, named; empty when none.
            std::string non_finite_column(const Column& col, const char* kind, std::size_t index) {
                const std::string at = std::string(kind) + " " + std::to_string(index);
                if (!finite(col.nu) || !finite(col.sink) || !finite(col.loss)) {
                    return "the measure or the sink of " + at;
                }
                for (std::size_t k = 0; k < col.arrive_tau.size(); ++k) {
                    if (!finite(col.arrive_tau[k])) {
                        return "S (arrival table) of " + at + ", arriving state " + std::to_string(col.arrive[k]);
                    }
                    for (const Real q : col.arrive_mom[k]) {
                        if (!finite(q)) {
                            return "the moments of S of " + at + ", arriving state " + std::to_string(col.arrive[k]);
                        }
                    }
                }
                for (std::size_t k = 0; k < col.out_tau.size(); ++k) {
                    if (!finite(col.out_tau[k])) {
                        return "E (exit table) of " + at + ", out-entry " + std::to_string(col.out[k]);
                    }
                    for (const Real q : col.out_mom[k]) {
                        if (!finite(q)) {
                            return "the moments of E of " + at + ", out-entry " + std::to_string(col.out[k]);
                        }
                    }
                }
                for (const Real q : col.sink_mom) {
                    if (!finite(q)) {
                        return "the moments of the sink of " + at;
                    }
                }
                return "";
            }

        }  // namespace

        std::string first_non_finite(const Tau& tau, const Operator& op) {
            for (std::size_t i = 0; i < tau.in_columns.size(); ++i) {
                const std::string s = non_finite_column(tau.in_columns[i], "in-entry", i);
                if (!s.empty()) {
                    return s;
                }
            }
            for (std::size_t l = 0; l < tau.leave_columns.size(); ++l) {
                const std::string s = non_finite_column(tau.leave_columns[l], "leaving state", l);
                if (!s.empty()) {
                    return s;
                }
            }
            for (const char* which : {"matrix_x", "matrix_z"}) {
                const auto& matrix = which[7] == 'x' ? tau.matrix_x : tau.matrix_z;
                for (std::size_t a = 0; a < matrix.size(); ++a) {
                    for (const auto& [l, b] : matrix[a]) {
                        if (!finite(b)) {
                            return std::string("B (") + which + ") of arriving state " + std::to_string(a) +
                                   " toward leaving state " + std::to_string(l);
                        }
                    }
                }
            }
            static const char* const names[4] = {"in -> out (E_x)", "in -> private (B S_x)",
                                                 "private -> private (B S_z)", "private -> out (E_z)"};
            for (std::size_t b = 0; b < op.part.blocks.size() && b < 4; ++b) {
                const SparseBlock& sp = std::get<SparseBlock>(op.part.blocks[b].payload);
                for (std::size_t k = 0; k < sp.vals.size(); ++k) {
                    if (!finite(sp.vals[k])) {
                        return std::string("block ") + names[b] + ": column (entry) " + std::to_string(sp.cols[k]) +
                               ", row " + std::to_string(sp.rows[k]);
                    }
                }
            }
            if (op.part.quadrature) {
                for (const std::vector<Colour>& set : op.part.quadrature->sets) {
                    for (const Colour& m : set) {
                        if (!finite(m)) {
                            return "the declared measure of the private unknowns";
                        }
                    }
                }
                for (const Real m : op.part.quadrature->in) {
                    if (!finite(m)) {
                        return "the declared measure of the in-entries";
                    }
                }
            }
            return "";
        }

    }  // namespace detail

}  // namespace bolt
