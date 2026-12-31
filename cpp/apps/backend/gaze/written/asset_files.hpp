// The assets a frame used as flat arrays, asset after asset, and cells taken as tables with their answers
// (docs/implementation/cell_files.md).
#pragma once

#include <algorithm>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "asked_files.hpp"
#include "bolt/backend/carry/rays_from_field.hpp"
#include "bolt/backend/gaze/world.hpp"
#include "rows.hpp"

namespace bolt::written {

    // A sparse matrix by receiver: of row k the items [first[k], first[k + 1]), their senders ascending.
    struct ByReceiver {
        Ints first{1}, sender{1};
        Reals value{3};
        void add_rows(std::vector<std::vector<std::pair<int, Colour>>>& rows) {
            for (auto& row : rows) {
                first.add(static_cast<int>(sender.count()));
                std::stable_sort(row.begin(), row.end(),
                                 [](const auto& a, const auto& b) { return a.first < b.first; });
                for (const auto& [from, v] : row) {
                    sender.add(from);
                    value.add(v);
                }
            }
        }
        void write(const std::string& name) {
            first.add(static_cast<int>(sender.count()));
            first.write(name + "_first.npy");
            sender.write(name + "_sender.npy");
            value.write(name + "_value.npy");
        }
    };

    // The pieces of the faces with their polygons in the faces' coordinates; returns how many.
    struct PieceRows {
        Ints piece{6}, polygon_first{1}, corner_first{1};
        Reals area{1}, corner{2};
        void add(const CellEntries& entries) {
            for (std::size_t p = 0; p < entries.pieces.size(); ++p) {
                const EntryPiece& e = entries.pieces[p];
                for (const int v : {e.face, e.iu, e.iv, entries.in_group[p].first, entries.out_group[p].first,
                                    static_cast<int>(corner_first.count())}) {
                    piece.add(v);
                }
                area.add(e.area);
                for (const Polygon& polygon : e.polygons) {
                    corner_first.add(static_cast<int>(corner.count()));
                    for (const Vec2 v : polygon) {
                        corner.add(v);
                    }
                }
            }
        }
        // (A piece's polygons end where the next one's begin; the last row ends them all.)
        void write(const std::string& name) {
            for (const int v : {-1, 0, 0, 0, 0, static_cast<int>(corner_first.count())}) {
                piece.add(v);
            }
            area.add(Real(0));
            corner_first.add(static_cast<int>(corner.count()));
            piece.write(name + "_piece.npy");
            area.write(name + "_piece_area.npy");
            corner_first.write(name + "_polygon.npy");
            corner.write(name + "_polygon_corner.npy");
        }
    };

    // An asset's unknowns are numbered in one run: in-entries, private unknowns, out-entries.
    class Numbering {
    public:
        explicit Numbering(const gaze::Asset& a) : in_(a.entries.in_count()) {
            for (const PrivateSet& set : a.broad.sets) {
                first_.push_back(in_ + hidden_);
                hidden_ += set.count;
            }
        }
        int in() const { return in_; }
        int hidden() const { return hidden_; }
        int of(const SetId& set, int index) const {
            switch (set.kind) {
                case SetKind::IN:
                    return index;
                case SetKind::OUT:
                    return in_ + hidden_ + index;
                case SetKind::PRIVATE:
                    return first_.at(static_cast<std::size_t>(set.index)) + index;
                case SetKind::PRODUCT:
                    break;
            }
            throw std::logic_error("cell files: a block between products");
        }

    private:
        int in_ = 0, hidden_ = 0;
        std::vector<int> first_;
    };

    // What a product's element is made of (Callback::row), by element: the field's light and what lines laid.
    struct ProductRows : Receiver {
        void add(const Unknown& u, Colour w) override { field.push_back({numbering->of(u.set, u.index), w}); }
        void add_incident(const Unknown& u, Colour w) override { laid.push_back({numbering->of(u.set, u.index), w}); }
        const Numbering* numbering = nullptr;
        std::vector<std::pair<int, Colour>> field, laid;
    };

    // By receiver of the asset the items of these blocks.
    inline std::vector<std::vector<std::pair<int, Colour>>> rows_of(const std::vector<Block>& blocks,
                                                                    const Numbering& numbering, int outs) {
        std::vector<std::vector<std::pair<int, Colour>>> rows(
            static_cast<std::size_t>(numbering.in() + numbering.hidden() + outs));
        for (const Block& block : blocks) {
            const SparseBlock s = triplets_of(block);
            for (std::size_t k = 0; k < s.vals.size(); ++k) {
                rows[static_cast<std::size_t>(numbering.of(block.to, s.rows[k]))].push_back(
                    {numbering.of(block.from, s.cols[k]), s.vals[k]});
            }
        }
        return rows;
    }

    // What the assets are put together from beside the cells' own parts (AssetParts), their own light and their rings.
    struct PartRows {
        ByReceiver turned, turned_incident;
        Reals leaving{1}, laid{6}, laid_out{3}, light{6}, light_out{9}, ring_sum{1};
        Ints by_lines{1}, ring{4}, ring_unknown{1}, neighbour_first{1}, neighbour{1};
        Reals neighbour_length{1};
        void add(const gaze::Asset& a, int number, const Numbering& numbering) {
            const int outs = a.entries.out_count();
            auto rows = rows_of(a.parts->turned, numbering, outs);
            turned.add_rows(rows);
            for (std::size_t s = 0; s < a.broad.sets.size(); ++s) {
                std::vector<std::vector<std::pair<int, Colour>>> before(
                    static_cast<std::size_t>(a.broad.sets[s].count));
                if (s < a.turned_incident.size()) {
                    const gaze::RowTable& table = a.turned_incident[s];
                    for (std::size_t k = 0; k + 1 < table.start.size(); ++k) {
                        for (int at = table.start[k]; at < table.start[k + 1]; ++at) {
                            before[k].push_back(
                                {table.cols[static_cast<std::size_t>(at)], table.vals[static_cast<std::size_t>(at)]});
                        }
                    }
                }
                turned_incident.add_rows(before);
            }
            by_lines.add(a.emits_by_lines ? 1 : 0);
            for (const Real v : a.parts->leaving) {
                leaving.add(v);
            }
            add_two(a.parts->laid, a.parts->laid_again, numbering.hidden(), &laid);
            add_two(a.emitted_private, a.emitted_again, numbering.hidden(), &light);
            const auto at = [](const std::vector<Colour>& of, int o) {
                return of.empty() ? Colour{} : of[static_cast<std::size_t>(o)];
            };
            for (int o = 0; o < outs; ++o) {
                laid_out.add(at(a.parts->laid_out, o));
                for (const std::vector<Colour>& apart : a.emitted_apart) {
                    light_out.add(at(apart, o));
                }
            }
            for (const gaze::Ring& r : a.rings) {
                for (const int v :
                     {number, r.channel, static_cast<int>(ring_unknown.count()), static_cast<int>(ring_sum.count())}) {
                    ring.add(v);
                }
                for (const int k : r.unknowns) {
                    ring_unknown.add(numbering.of({SetKind::PRIVATE, r.set}, k));
                }
                for (const Real v : r.sums) {
                    ring_sum.add(v);
                }
            }
            for (const std::vector<EntryNeighbour>& of_piece : a.entries.neighbours) {
                neighbour_first.add(static_cast<int>(neighbour.count()));
                for (const EntryNeighbour& n : of_piece) {
                    neighbour.add(n.piece);
                    neighbour_length.add(n.length);
                }
            }
        }
        void write(const std::string& folder) {
            const std::string at = folder + "/asset.";
            turned.write(at + "turned");
            turned_incident.write(at + "turned_incident");
            leaving.write(at + "turned_leaving.npy");
            by_lines.write(at + "laid_by_lines.npy");
            laid.write(at + "laid.npy");
            laid_out.write(at + "laid_out.npy");
            light.write(at + "light.npy");
            light_out.write(at + "light_out.npy");
            for (const int v : {-1, 0, static_cast<int>(ring_unknown.count()), static_cast<int>(ring_sum.count())}) {
                ring.add(v);
            }
            ring.write(at + "ring.npy");
            ring_unknown.write(at + "ring_unknown.npy");
            ring_sum.write(at + "ring_sum.npy");
            neighbour_first.add(static_cast<int>(neighbour.count()));
            neighbour_first.write(at + "face_neighbour_first.npy");
            neighbour.write(at + "face_neighbour.npy");
            neighbour_length.write(at + "face_neighbour_length.npy");
        }

    private:
        static void add_two(const std::vector<std::vector<Colour>>& a, const std::vector<std::vector<Colour>>& b,
                            int count, Reals* to) {
            const std::size_t before = to->count();
            for (std::size_t s = 0; s < a.size(); ++s) {
                for (std::size_t k = 0; k < a[s].size(); ++k) {
                    to->add(a[s][k]);
                    to->add(b[s][k]);
                }
            }
            to->items.resize((before + static_cast<std::size_t>(count)) * to->width);
        }
    };

    // The assets of the cells the world was asked for: `asset.*`; by cell the number of its asset (-1: none).
    // Returns the numbers.
    inline std::map<const gaze::Asset*, int> write_assets(const std::string& folder, gaze::World& world,
                                                          std::size_t regions) {
        const std::string at = folder + "/asset.";
        std::map<const gaze::Asset*, int> number;
        std::vector<int> of_cell(regions, -1);
        Ints asset(8), place(5), neighbour_first(1), neighbour(1), triangle_first(1);
        Reals place_reals(14), triangle(9), private_measure(3), in_measure(1), out(9);
        ByReceiver matrix, through, field, laid;
        PieceRows pieces;
        PartRows parts;
        for (const int c : world.held()) {
            if (static_cast<std::size_t>(c) >= regions) {
                continue;
            }
            const gaze::Asset& a = world.asset(c);
            const auto [found, fresh] = number.insert({&a, static_cast<int>(number.size())});
            of_cell[static_cast<std::size_t>(c)] = found->second;
            if (!fresh) {
                continue;
            }
            const Numbering numbering(a);
            const int outs = a.entries.out_count(), places_before = static_cast<int>(place.count());
            for (const int v : {numbering.in(), numbering.hidden(), outs, static_cast<int>(pieces.piece.count()),
                                static_cast<int>(matrix.first.count()), places_before,
                                static_cast<int>(field.first.count()), static_cast<int>(in_measure.count())}) {
                asset.add(v);
            }
            pieces.add(a.entries);
            auto rows = rows_of(a.broad.blocks, numbering, outs);
            matrix.add_rows(rows);
            parts.add(a, found->second, numbering);
            std::vector<std::vector<std::pair<int, Colour>>> passes(static_cast<std::size_t>(outs));
            for (std::size_t k = 0; k < a.through.vals.size(); ++k) {
                passes[static_cast<std::size_t>(a.through.rows[k])].push_back({a.through.cols[k], a.through.vals[k]});
            }
            through.add_rows(passes);
            for (const Real v : a.entries.in_measure) {
                in_measure.add(v);
            }
            const auto share = [](const auto& of, std::size_t k) {
                return k < of.size() ? of[k] : typename std::decay_t<decltype(of)>::value_type{};
            };
            for (std::size_t o = 0; o < static_cast<std::size_t>(outs); ++o) {
                out.add(a.entries.out_measure[o]);
                out.add(share(a.through_share, o));
                out.add(share(a.passing_share, o));
                out.add(share(a.reflected_share, o));
                out.add(share(a.emitted_out, o));
            }
            for (const std::vector<Colour>& set : a.private_measure) {
                for (const Colour v : set) {
                    private_measure.add(v);
                }
            }
            for (std::size_t s = 0; s < a.broad.sets.size(); ++s) {
                for (const PrivatePlace& p : a.broad.sets[s].places) {
                    for (const int v :
                         {numbering.of({SetKind::PRIVATE, static_cast<int>(s)}, p.first), p.count, p.surface,
                          static_cast<int>(neighbour.count()), static_cast<int>(triangle.count())}) {
                        place.add(v);
                    }
                    place_reals.add(p.at);
                    place_reals.add(p.u);
                    place_reals.add(p.v);
                    place_reals.add(p.normal);
                    place_reals.add(p.side);
                    place_reals.add(p.area);
                    for (const int v : p.neighbours) {
                        neighbour.add(v);
                    }
                    for (const auto& t : p.triangles) {
                        for (const Vec3 v : t) {
                            triangle.add(v);
                        }
                    }
                }
            }
            // The products by element, as far as the cell says them: product 16 x (its place) begins its elements.
            for (const auto& [name, item] : a.bound.callbacks.items) {
                if (!item.row) {
                    continue;
                }
                for (int product = 0; product < static_cast<int>(item.products.size()); ++product) {
                    if (item.products[static_cast<std::size_t>(product)] != "arrival_field") {
                        continue;
                    }
                    // (The arriving states are numbered as the private unknowns are.)
                    std::vector<std::vector<std::pair<int, Colour>>> of_field, of_laid;
                    for (int e = 0; e < numbering.hidden(); ++e) {
                        ProductRows row;
                        row.numbering = &numbering;
                        item.row(product, e, {1.0, 1.0, 1.0}, row);
                        of_field.push_back(std::move(row.field));
                        of_laid.push_back(std::move(row.laid));
                    }
                    field.add_rows(of_field);
                    laid.add_rows(of_laid);
                }
            }
        }
        Ints cell(1);
        cell.items = of_cell;
        cell.write(at + "of_cell.npy");
        asset.write(at + "header.npy");
        pieces.write(folder + "/asset.face");
        parts.write(folder);
        matrix.write(at + "operator");
        through.write(at + "through");
        field.write(at + "arrival_field");
        laid.write(at + "arrival_laid");
        in_measure.write(at + "in_measure.npy");
        out.write(at + "out.npy");
        private_measure.write(at + "private_measure.npy");
        for (const int v : {0, 0, -1, static_cast<int>(neighbour.count()), static_cast<int>(triangle.count())}) {
            place.add(v);
        }
        place.write(at + "place.npy");
        place_reals.write(at + "place_reals.npy");
        neighbour.write(at + "place_neighbour.npy");
        triangle.write(at + "place_triangle.npy");
        std::printf("cells: %zu assets, %zu items of operators, %zu of free passage, %zu places\n", number.size(),
                    matrix.sender.count(), through.sender.count(), place_reals.count());
        return number;
    }

    // Cells taken as tables: the `most` cells with the fewest pieces of those that were asked for, each with the
    // operator that the framework's builder makes of its lines, and its answers to the lines that `asked` gave the cell
    // itself (carry/rays_from_field.hpp).
    inline void write_tables(const std::string& folder, gaze::World& world, const std::vector<UnifiedCell>& cells,
                             std::size_t regions, const FieldBuildCounts& counts, int most,
                             const std::vector<AskedLine>& asked) {
        std::map<int, std::size_t> lines;
        for (const AskedLine& q : asked) {
            lines[q.cell] += q.line.start == Line::Start::ENTER ? 1 : 0;
        }
        std::vector<std::pair<std::size_t, int>> held;
        for (const int c : world.held()) {
            if (static_cast<std::size_t>(c) < regions && lines[c] > 0 &&
                cells[static_cast<std::size_t>(c)].abilities.triangles.size() > 0) {
                held.push_back({cells[static_cast<std::size_t>(c)].abilities.triangles.size(), c});
            }
        }
        std::sort(held.begin(), held.end());
        held.resize(std::min(held.size(), static_cast<std::size_t>(most)));
        Ints table(5);
        ByReceiver columns;
        PieceRows pieces;
        std::vector<AskedLine> answered;
        for (const auto& [size, c] : held) {
            const gaze::Asset& a = world.asset(c);
            UnifiedCell as_table = a.bound;
            const SparseBlock whole = summed_table(build_field_part(a.bound, a.entries, counts).part);
            for (const int v : {c, a.entries.in_count(), a.entries.out_count(), static_cast<int>(pieces.piece.count()),
                                static_cast<int>(columns.first.count())}) {
                table.add(v);
            }
            pieces.add(a.entries);
            // By in-entry: a line draws from its column.
            std::vector<std::vector<std::pair<int, Colour>>> of(static_cast<std::size_t>(a.entries.in_count()));
            for (std::size_t k = 0; k < whole.vals.size(); ++k) {
                of[static_cast<std::size_t>(whole.cols[k])].push_back({whole.rows[k], whole.vals[k]});
            }
            columns.add_rows(of);
            as_table.field = FieldPart{};
            as_table.field.blocks.push_back({{SetKind::IN, 0}, {SetKind::OUT, 0}, Arrival::MIXED, whole});
            const RayPart rays = rays_from_field(as_table, a.entries);
            struct Nothing : Receiver {
                void add(const Unknown&, Colour) override {}
            } nothing;
            for (const AskedLine& q : asked) {
                if (q.cell == c) {
                    answered.push_back({c, q.line, rays.answer(q.line, nothing), {}, {}});
                }
            }
        }
        table.write(folder + "/table.cell.npy");
        columns.write(folder + "/table.column");
        pieces.write(folder + "/table.face");
        write_lines(folder + "/ask.table", answered);
        std::printf("cells: %zu taken as tables, %zu items, %zu lines asked of them\n", table.count(),
                    columns.sender.count(), answered.size());
    }

}  // namespace bolt::written
