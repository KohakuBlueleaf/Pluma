#include "operator_levels.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <variant>

#include "bolt/core/for_all.hpp"
#include "bolt/unified/storage.hpp"
#include "entry_groups.hpp"

namespace bolt::gaze {

    namespace {

        constexpr Colour ONE{1, 1, 1};

        // Two places may be taken together where their normals are nearer than the cap of a direction square is wide.
        bool alike(Vec3 a, Vec3 b, int K) {
            const Real sine = Real(1) / static_cast<Real>(K);
            return dot(a, b) > std::sqrt(1 - sine * sine);
        }

        void number(PlaceTree* tree, int unknowns) {
            int next = 0;
            for (PlaceTree::Node& n : tree->nodes) {
                n.first = next;
                next += n.squares;
                const auto level = static_cast<std::size_t>(n.level);
                tree->level_counts.resize(std::max(tree->level_counts.size(), level + 1));
                n.in_level = tree->level_counts[level];
                tree->level_counts[level] += n.squares;
            }
            tree->measure.assign(static_cast<std::size_t>(next), {});
            std::vector<int> held(tree->measure.size());
            for (int i = 0; i < unknowns; ++i) {
                const auto k = static_cast<std::size_t>(i);
                for (int n = tree->place_of[k]; n >= 0; n = tree->nodes[static_cast<std::size_t>(n)].parent) {
                    const auto at =
                        static_cast<std::size_t>(tree->nodes[static_cast<std::size_t>(n)].first + tree->square_of[k]);
                    tree->measure[at] = tree->measure[at] + tree->unknown_measure[k];
                    ++held[at];
                }
            }
            for (std::size_t at = 0; at < held.size(); ++at) {
                const Colour m = tree->measure[at];
                const Real one = Real(1) / static_cast<Real>(std::max(held[at], 1));
                tree->same.push_back({m.x > 0 ? 0 : one, m.y > 0 ? 0 : one, m.z > 0 ? 0 : one});
            }
            for (std::size_t n = 0; n < tree->nodes.size(); ++n) {
                if (tree->nodes[n].parent < 0) {
                    tree->roots.push_back(static_cast<int>(n));
                }
            }
        }

        // Puts the nodes of a level over those that have none yet: `block` by node of the last level, equal where they
        // are one.
        template <class Block> void put_over(PlaceTree* tree, std::vector<int>* last, int level, const Block& block) {
            std::map<decltype(block(0)), std::vector<int>> blocks;
            for (const int n : *last) {
                blocks[block(n)].push_back(n);
            }
            std::vector<int> made;
            for (const auto& [key, children] : blocks) {
                // (One alone goes on as it is and is found again in the next level.)
                if (children.size() == 1) {
                    made.push_back(children.front());
                    continue;
                }
                PlaceTree::Node node;
                node.level = level;
                node.label = tree->nodes[static_cast<std::size_t>(children.front())].label;
                node.squares = tree->nodes[static_cast<std::size_t>(children.front())].squares;
                node.children = children;
                const int number = static_cast<int>(tree->nodes.size());
                for (const int c : children) {
                    PlaceTree::Node& child = tree->nodes[static_cast<std::size_t>(c)];
                    child.parent = number;
                    node.places.insert(node.places.end(), child.places.begin(), child.places.end());
                }
                std::sort(node.places.begin(), node.places.end());
                tree->nodes.push_back(std::move(node));
                made.push_back(number);
            }
            *last = std::move(made);
        }

        // The pieces of the faces, as one side's entries: blocks of 2^l x 2^l grid cells (section 13).
        PlaceTree over_pieces(const Asset& asset, bool in) {
            const CellEntries& e = asset.entries;
            const CellGeometry& geometry = asset.bound.geometry;
            PlaceTree tree;
            const int squares = geometry.K * geometry.K;
            const auto size = [&](PlaceTree::Node* n) {
                const EntryPiece& one = e.pieces[static_cast<std::size_t>(n->places.front())];
                const FaceGeometry& face = geometry.faces[static_cast<std::size_t>(one.face)];
                const auto from = [n](int k) { return k >> n->level << n->level; };
                const auto to = [&](int k, int most) { return std::min(from(k) + (1 << n->level), most); };
                const auto part = [](int k, int most) { return static_cast<Real>(k) / static_cast<Real>(most); };
                const Vec2 lo{part(from(one.iu), face.grid.nu), part(from(one.iv), face.grid.nv)},
                    hi{part(to(one.iu, face.grid.nu), face.grid.nu), part(to(one.iv, face.grid.nv), face.grid.nv)};
                n->side = std::max((hi.x - lo.x) * length(face.eu), (hi.y - lo.y) * length(face.ev));
                n->middle = face.point(Real(0.5) * (lo + hi));
            };
            for (std::size_t p = 0; p < e.pieces.size(); ++p) {
                PlaceTree::Node n;
                n.label = e.pieces[p].face;
                n.squares = squares;
                n.places = {static_cast<int>(p)};
                size(&n);
                tree.nodes.push_back(std::move(n));
            }
            const std::vector<EntryRef>& refs = in ? e.in_ref : e.out_ref;
            const std::vector<Real>& measure = in ? e.in_measure : e.out_measure;
            for (std::size_t i = 0; i < refs.size(); ++i) {
                tree.place_of.push_back(refs[i].piece);
                tree.square_of.push_back(refs[i].square);
                tree.unknown_measure.push_back(measure[i] * ONE);
            }
            for (std::size_t f = 0; f < geometry.faces.size(); ++f) {
                std::vector<int> last;
                for (std::size_t p = 0; p < e.pieces.size(); ++p) {
                    if (e.pieces[p].face == static_cast<int>(f)) {
                        last.push_back(static_cast<int>(p));
                    }
                }
                const int most = last.empty() ? 0 : whole_face_level(e, static_cast<int>(f));
                for (int level = 1; level <= most; ++level) {
                    const std::vector<int> first = grouped_pieces(e, static_cast<int>(f), level);
                    const std::size_t before = tree.nodes.size();
                    put_over(&tree, &last, level, [&](int n) {
                        return first[static_cast<std::size_t>(tree.nodes[static_cast<std::size_t>(n)].places.front())];
                    });
                    for (std::size_t n = before; n < tree.nodes.size(); ++n) {
                        size(&tree.nodes[n]);
                    }
                }
            }
            number(&tree, static_cast<int>(refs.size()));
            return tree;
        }

        // The places of a private set: on each surface a grid of its own middle place's axes, as wide as the places are
        // on the mean, and blocks of 2^l x 2^l of it.
        PlaceTree over_places(const Asset& asset, std::size_t set) {
            const PrivateSet& of = asset.broad.sets[set];
            const int K = asset.bound.geometry.K;
            PlaceTree tree;
            tree.place_of.assign(static_cast<std::size_t>(of.count), -1);
            tree.square_of.assign(static_cast<std::size_t>(of.count), 0);
            tree.unknown_measure.resize(static_cast<std::size_t>(of.count));
            std::vector<PrivatePlace> places = of.places;
            if (places.empty()) {
                for (int k = 0; k < of.count; ++k) {
                    places.push_back({k, 1, -1, {}, {}, {}, {}, 0, 1});
                }
            }
            // Its light is shared by what radiance 1 brings; where that is nothing in a channel, by area.
            for (std::size_t p = 0; p < places.size(); ++p) {
                for (int k = 0; k < places[p].count; ++k) {
                    const auto at = static_cast<std::size_t>(places[p].first + k);
                    tree.place_of.at(at) = static_cast<int>(p);
                    tree.square_of[at] = k;
                    tree.unknown_measure[at] = asset.private_measure[set][at];
                }
                PlaceTree::Node n;
                n.label = places[p].surface;
                n.squares = places[p].count;
                n.places = {static_cast<int>(p)};
                n.middle = places[p].at;
                n.side = places[p].side;
                tree.nodes.push_back(std::move(n));
            }
            if (std::any_of(tree.place_of.begin(), tree.place_of.end(), [](int p) { return p < 0; })) {
                throw std::invalid_argument("gaze: the places of a private set leave an unknown out");
            }
            std::map<std::pair<int, int>, std::vector<int>> surfaces;
            for (std::size_t p = 0; p < places.size(); ++p) {
                if (places[p].surface >= 0) {
                    surfaces[{places[p].surface, places[p].count}].push_back(static_cast<int>(p));
                }
            }
            for (auto& [surface, last] : surfaces) {
                const PrivatePlace& one = places[static_cast<std::size_t>(last.front())];
                Real side = 0;
                std::vector<Vec2> at(places.size());
                Vec2 lo{}, hi{};
                for (std::size_t k = 0; k < last.size(); ++k) {
                    const PrivatePlace& p = places[static_cast<std::size_t>(last[k])];
                    side += std::sqrt(p.area) / static_cast<Real>(last.size());
                    const Vec3 r = p.at - one.at;
                    const Vec2 here{dot(r, one.u), dot(r, one.v)};
                    at[static_cast<std::size_t>(last[k])] = here;
                    lo = k == 0 ? here : Vec2{std::min(lo.x, here.x), std::min(lo.y, here.y)};
                    hi = k == 0 ? here : Vec2{std::max(hi.x, here.x), std::max(hi.y, here.y)};
                }
                if (!(side > 0)) {
                    continue;
                }
                int most = 0;
                while (std::max(hi.x - lo.x, hi.y - lo.y) >= side * static_cast<Real>(1 << most)) {
                    ++most;
                }
                for (int level = 1; level <= most; ++level) {
                    const Real pitch = side * static_cast<Real>(1 << level);
                    const std::size_t before = tree.nodes.size();
                    // Of the nodes in one block of the grid those are one that hang together there and look the same
                    // way: by the least place of what hangs together, whose normal says which way.
                    std::map<int, int> node_at;  // by place
                    std::map<int, int> least;    // by node: a place nearer the least one of its own
                    for (const int n : last) {
                        const PlaceTree::Node& node = tree.nodes[static_cast<std::size_t>(n)];
                        least[node.places.front()] = node.places.front();
                        for (const int p : node.places) {
                            node_at[p] = node.places.front();
                        }
                    }
                    const auto lead = [&](int p) {
                        p = node_at.at(p);
                        while (least.at(p) != p) {
                            p = least.at(p);
                        }
                        return p;
                    };
                    const auto bin = [&](int p) {
                        const Vec2 x = at[static_cast<std::size_t>(node_at.at(p))];
                        return std::pair{std::floor((x.x - lo.x) / pitch), std::floor((x.y - lo.y) / pitch)};
                    };
                    for (const auto& [p, node] : node_at) {
                        for (const int q : places[static_cast<std::size_t>(p)].neighbours) {
                            if (node_at.count(q) == 0 || node_at.at(q) == node || bin(p) != bin(q)) {
                                continue;
                            }
                            const int one_lead = lead(p), other = lead(q);
                            if (one_lead != other && alike(places[static_cast<std::size_t>(one_lead)].normal,
                                                           places[static_cast<std::size_t>(other)].normal, K)) {
                                least[std::max(one_lead, other)] = std::min(one_lead, other);
                            }
                        }
                    }
                    put_over(&tree, &last, level,
                             [&](int n) { return lead(tree.nodes[static_cast<std::size_t>(n)].places.front()); });
                    for (std::size_t n = before; n < tree.nodes.size(); ++n) {
                        PlaceTree::Node& node = tree.nodes[n];
                        node.side = pitch;
                        for (const int p : node.places) {
                            node.middle = node.middle + (Real(1) / static_cast<Real>(node.places.size())) *
                                                            places[static_cast<std::size_t>(p)].at;
                        }
                    }
                }
            }
            number(&tree, of.count);
            return tree;
        }

        // By unknown the node with a square of one level that holds it, or -1.
        std::vector<int> at_level(const PlaceTree& tree, int level) {
            std::vector<int> of(tree.place_of.size(), -1);
            for (std::size_t i = 0; i < of.size(); ++i) {
                int n = tree.place_of[i];
                while (n >= 0 && tree.nodes[static_cast<std::size_t>(n)].level < level) {
                    n = tree.nodes[static_cast<std::size_t>(n)].parent;
                }
                if (n >= 0 && tree.nodes[static_cast<std::size_t>(n)].level == level) {
                    of[i] = tree.nodes[static_cast<std::size_t>(n)].first + tree.square_of[i];
                }
            }
            return of;
        }

        // The least number of values that is worth handing to another thread.
        constexpr std::size_t SHARE = 1 << 14;

        // Values by column, in their order: those of column c are order[begin[c]] to order[begin[c + 1] - 1]. Shares of
        // about as many values each, of whole columns: share s has the columns first(s) to first(s + 1) - 1.
        struct ByColumn {
            std::vector<std::size_t> begin, order;

            std::size_t shares() const { return order.size() / SHARE + 1; }
            std::size_t first(std::size_t share) const {
                return share == shares() ? begin.size() - 1
                                         : static_cast<std::size_t>(std::lower_bound(begin.begin(), begin.end() - 1,
                                                                                     order.size() / shares() * share) -
                                                                    begin.begin());
            }
        };
        // `column_of` a value: its column, or -1.
        template <class Of> ByColumn by_column(std::size_t values, std::size_t columns, const Of& column_of) {
            std::vector<int> column(values);
            for_all(values, SHARE, [&](std::size_t k) { column[k] = column_of(k); });
            ByColumn by;
            by.begin.resize(columns + 1);
            for (const int c : column) {
                if (c >= 0) {
                    ++by.begin[static_cast<std::size_t>(c) + 1];
                }
            }
            std::partial_sum(by.begin.begin(), by.begin.end(), by.begin.begin());
            by.order.resize(by.begin.back());
            std::vector<std::size_t> next(by.begin.begin(), by.begin.end() - 1);
            for (std::size_t k = 0; k < values; ++k) {
                if (column[k] >= 0) {
                    by.order[next[static_cast<std::size_t>(column[k])]++] = k;
                }
            }
            return by;
        }

        // The columns of a share of a table between two levels: every value goes to the node that holds its row (`to`),
        // by the share of its column in the node that holds that (`from`).
        OperatorLevels::Table columns_of(const SparseBlock& t, const std::vector<int>& to, const std::vector<int>& from,
                                         const PlaceTree& cols, std::size_t rows, const ByColumn& by,
                                         std::size_t share) {
            OperatorLevels::Table out;
            // A dense sum for one column, emptied by what was put there.
            std::vector<Colour> sum(rows);
            std::vector<char> met(rows);
            std::vector<int> put;
            out.start.push_back(0);
            for (std::size_t c = by.first(share); c < by.first(share + 1); ++c) {
                put.clear();
                for (std::size_t n = by.begin[c]; n < by.begin[c + 1]; ++n) {
                    const std::size_t k = by.order[n];
                    const int g = to[static_cast<std::size_t>(t.rows[k])];
                    const auto at = static_cast<std::size_t>(g);
                    if (met[at] == 0) {
                        met[at] = 1;
                        put.push_back(g);
                    }
                    sum[at] = sum[at] + cols.share(t.cols[k], from[static_cast<std::size_t>(t.cols[k])]) * t.vals[k];
                }
                std::sort(put.begin(), put.end());
                for (const int g : put) {
                    const auto at = static_cast<std::size_t>(g);
                    out.rows.push_back(g);
                    out.vals.push_back(sum[at]);
                    sum[at] = {};
                    met[at] = 0;
                }
                out.start.push_back(out.rows.size());
            }
            out.rows.shrink_to_fit();
            out.vals.shrink_to_fit();
            return out;
        }

        // Every value goes to the pair of nodes that holds its row and its column, by the share of the column.
        OperatorLevels::Table table_of(const SparseBlock& t, const PlaceTree& rows, int to_level, const PlaceTree& cols,
                                       int from_level) {
            const std::vector<int> to = at_level(rows, to_level), from = at_level(cols, from_level);
            // By node with a square its number in the level.
            std::vector<int> column(static_cast<std::size_t>(cols.count()), -1);
            for (const PlaceTree::Node& n : cols.nodes) {
                for (int k = 0; n.level == from_level && k < n.squares; ++k) {
                    column[static_cast<std::size_t>(n.first + k)] = n.in_level + k;
                }
            }
            const auto count = static_cast<std::size_t>(cols.level_counts[static_cast<std::size_t>(from_level)]);
            const ByColumn by = by_column(t.vals.size(), count, [&](std::size_t k) {
                const int h = from[static_cast<std::size_t>(t.cols[k])];
                return h >= 0 && to[static_cast<std::size_t>(t.rows[k])] >= 0 ? column[static_cast<std::size_t>(h)]
                                                                              : -1;
            });
            // Whole columns are shared among the threads that are free, each with the values in their order.
            const std::size_t shares = by.shares();
            std::vector<OperatorLevels::Table> made(shares);
            for_all(shares, 1, [&](std::size_t share) {
                made[share] = columns_of(t, to, from, cols, static_cast<std::size_t>(rows.count()), by, share);
            });
            if (shares == 1) {
                return std::move(made.front());
            }
            OperatorLevels::Table out;
            out.start.push_back(0);
            for (const OperatorLevels::Table& part : made) {
                for (std::size_t c = 1; c < part.start.size(); ++c) {
                    out.start.push_back(out.rows.size() + part.start[c]);
                }
                out.rows.insert(out.rows.end(), part.rows.begin(), part.rows.end());
                out.vals.insert(out.vals.end(), part.vals.begin(), part.vals.end());
            }
            out.rows.shrink_to_fit();
            out.vals.shrink_to_fit();
            return out;
        }

        std::vector<int> firsts(const PlaceTree& tree, const std::vector<int>& cut, int* count) {
            std::vector<int> first(tree.nodes.size(), -1);
            *count = 0;
            for (const int n : cut) {
                first[static_cast<std::size_t>(n)] = *count;
                *count += tree.nodes[static_cast<std::size_t>(n)].squares;
            }
            return first;
        }

        AtCut::Places places_of(const PlaceTree& tree, const std::vector<int>& cut, int* count) {
            AtCut::Places at;
            at.of_node = firsts(tree, cut, count);
            std::size_t places = 0;
            for (const int n : tree.roots) {
                places += tree.nodes[static_cast<std::size_t>(n)].places.size();
            }
            at.slot.assign(places, -1);
            at.square.assign(places, -1);
            for (const int n : cut) {
                const PlaceTree::Node& node = tree.nodes[static_cast<std::size_t>(n)];
                for (const int p : node.places) {
                    at.slot[static_cast<std::size_t>(p)] = at.of_node[static_cast<std::size_t>(n)];
                    at.square[static_cast<std::size_t>(p)] = node.first;
                }
            }
            if (std::any_of(at.slot.begin(), at.slot.end(), [](int k) { return k < 0; })) {
                throw std::logic_error("gaze: a cut leaves an unknown out");
            }
            return at;
        }

        // Calls each(unknown, slot, node with a square) for all unknowns.
        template <class Each> void over(const PlaceTree& tree, const std::vector<int>& cut, Each&& each) {
            int count = 0;
            const AtCut::Places at = places_of(tree, cut, &count);
            for (std::size_t i = 0; i < tree.place_of.size(); ++i) {
                const auto p = static_cast<std::size_t>(tree.place_of[i]);
                each(i, static_cast<std::size_t>(at.slot[p] + tree.square_of[i]), at.square[p] + tree.square_of[i]);
            }
        }
        void add_to(Colour* sum, Colour c) {
            *sum = *sum + c;
        }

        // The multiply-adds of a cell's operator as it is.
        long work_of(const Asset& asset) {
            long all = static_cast<long>(asset.through.vals.size());
            for (const Block& b : asset.broad.blocks) {
                if (b.from.kind != SetKind::PRODUCT && b.to.kind != SetKind::PRODUCT) {
                    const auto* const sparse = std::get_if<SparseBlock>(&b.payload);
                    all += sparse != nullptr ? static_cast<long>(sparse->vals.size()) : cost_of(b).multiply_adds;
                }
            }
            return all;
        }
        // Calls each(values) with a block of the operator by its values.
        template <class Each> auto with_values(const Asset& asset, const OperatorLevels::Between& b, const Each& each) {
            if (b.block < 0) {
                return each(asset.through);
            }
            const Block& own = asset.broad.blocks[static_cast<std::size_t>(b.block)];
            const auto* const sparse = std::get_if<SparseBlock>(&own.payload);
            return sparse != nullptr ? each(*sparse) : each(triplets_of(own));
        }
        // The pairs between blocks of a cut that values of the operator fall on, from the values alone.
        std::size_t pairs_of(const SparseBlock& t, const PlaceTree& rows, const AtCut::Places& to, int row_count,
                             const PlaceTree& cols, const AtCut::Places& from, int column_count) {
            const auto slot = [](const PlaceTree& tree, const AtCut::Places& at, int unknown) {
                const auto k = static_cast<std::size_t>(unknown);
                return at.slot[static_cast<std::size_t>(tree.place_of[k])] + tree.square_of[k];
            };
            const ByColumn by = by_column(t.vals.size(), static_cast<std::size_t>(column_count),
                                          [&](std::size_t k) { return slot(cols, from, t.cols[k]); });
            std::vector<std::size_t> pairs(by.shares());
            for_all(pairs.size(), 1, [&](std::size_t share) {
                // By row the last column that met it.
                std::vector<std::size_t> met(static_cast<std::size_t>(row_count), by.begin.size());
                for (std::size_t c = by.first(share); c < by.first(share + 1); ++c) {
                    for (std::size_t n = by.begin[c]; n < by.begin[c + 1]; ++n) {
                        std::size_t& last = met[static_cast<std::size_t>(slot(rows, to, t.rows[by.order[n]]))];
                        pairs[share] += last != c ? 1 : 0;
                        last = c;
                    }
                }
            });
            return std::accumulate(pairs.begin(), pairs.end(), std::size_t(0));
        }
        // The pairs between blocks are worth their making where they are fewer than one of so many of the operator's
        // own.
        constexpr long WORTH = 2;

        int size_of(const PlaceTree& tree, const std::vector<int>& cut) {
            int count = 0;
            for (const int n : cut) {
                count += tree.nodes[static_cast<std::size_t>(n)].squares;
            }
            return count;
        }

    }  // namespace

    OperatorLevels::OperatorLevels(const Asset& asset) : in(over_pieces(asset, true)), out(over_pieces(asset, false)) {
        for (std::size_t s = 0; s < asset.broad.sets.size(); ++s) {
            sets.push_back(over_places(asset, s));
        }
        for (std::size_t k = 0; k < asset.broad.blocks.size(); ++k) {
            const Block& b = asset.broad.blocks[k];
            if (b.from.kind != SetKind::PRODUCT && b.to.kind != SetKind::PRODUCT) {
                blocks.push_back({b.from, b.to, static_cast<int>(k)});
            }
        }
        blocks.push_back({{SetKind::IN, 0}, {SetKind::OUT, 0}, -1});
        reflected.resize(static_cast<std::size_t>(out.count()));
        passes.resize(reflected.size());
        for (std::size_t j = 0; j < out.place_of.size(); ++j) {
            for (int n = out.place_of[j]; n >= 0; n = out.nodes[static_cast<std::size_t>(n)].parent) {
                const auto at =
                    static_cast<std::size_t>(out.nodes[static_cast<std::size_t>(n)].first + out.square_of[j]);
                add_to(&reflected[at], asset.entries.out_measure[j] * asset.reflected_share[j]);
                add_to(&passes[at], (asset.entries.out_measure[j] * asset.through_share[j]) * ONE);
            }
        }
    }

    const OperatorLevels::Table& OperatorLevels::table(const Asset& asset, std::size_t block, int to_level,
                                                       int from_level) const {
        const std::lock_guard<std::mutex> lock(making_);
        std::unique_ptr<const Table>& made = tables_[{block, to_level, from_level}];
        if (made == nullptr) {
            const Between& b = blocks[block];
            made = with_values(asset, b, [&](const SparseBlock& t) {
                return std::make_unique<const Table>(table_of(t, tree(b.to), to_level, tree(b.from), from_level));
            });
        }
        return *made;
    }

    std::size_t OperatorLevels::bytes() const {
        const std::lock_guard<std::mutex> lock(making_);
        std::size_t sum = 0;
        for (const auto& [key, t] : tables_) {
            sum +=
                t->start.size() * sizeof(std::size_t) + t->rows.size() * sizeof(int) + t->vals.size() * sizeof(Colour);
        }
        return sum;
    }

    const PlaceTree& OperatorLevels::tree(const SetId& set) const {
        switch (set.kind) {
            case SetKind::IN:
                return in;
            case SetKind::OUT:
                return out;
            case SetKind::PRIVATE:
                return sets.at(static_cast<std::size_t>(set.index));
            case SetKind::PRODUCT:
                break;
        }
        throw std::invalid_argument("gaze: a product has no levels");
    }

    const OperatorLevels& levels_of(const Asset& asset) {
        std::call_once(asset.levels->once, [&] { asset.levels->made = std::make_unique<const OperatorLevels>(asset); });
        return *asset.levels->made;
    }

    std::size_t operator_bytes(const Asset& asset) {
        // (A value stored has its row and its column.)
        constexpr std::size_t VALUE = sizeof(Colour) + 2 * sizeof(int);
        std::size_t values = asset.through.vals.size();
        for (const Block& b : asset.broad.blocks) {
            values += b.from.kind == SetKind::PRODUCT || b.to.kind == SetKind::PRODUCT ? 0 : triplets_of(b).vals.size();
        }
        return values * VALUE;
    }

    CellCut whole(const OperatorLevels& levels) {
        CellCut cut{levels.in.roots, levels.out.roots, {}};
        for (const PlaceTree& t : levels.sets) {
            cut.sets.push_back(t.roots);
        }
        return cut;
    }

    AtCut by_unknown(const OperatorLevels& levels, CellCut cut) {
        AtCut out;
        int count = 0;
        out.by_unknown = true;
        out.in = places_of(levels.in, cut.in, &count);
        out.cut = std::move(cut);
        return out;
    }

    AtCut at_cut(const Asset& asset, const OperatorLevels& levels, CellCut cut) {
        AtCut out;
        Asset& small = out.small;
        // By node with a square: its unknown in `small`.
        const auto slots = [](const PlaceTree& tree, const std::vector<int>& first) {
            std::vector<int> at(static_cast<std::size_t>(tree.count()), -1);
            for (std::size_t n = 0; n < first.size(); ++n) {
                for (int k = 0; first[n] >= 0 && k < tree.nodes[n].squares; ++k) {
                    at[static_cast<std::size_t>(tree.nodes[n].first + k)] = first[n] + k;
                }
            }
            return at;
        };
        int ins = 0, outs = 0;
        out.in = places_of(levels.in, cut.in, &ins);
        out.out = places_of(levels.out, cut.out, &outs);
        const std::vector<int> in_slots = slots(levels.in, out.in.of_node),
                               out_slots = slots(levels.out, out.out.of_node);
        std::vector<std::vector<int>> set_slots;
        std::vector<int> set_counts;
        for (std::size_t s = 0; s < levels.sets.size(); ++s) {
            int count = 0;
            out.sets.push_back(places_of(levels.sets[s], cut.sets[s], &count));
            set_slots.push_back(slots(levels.sets[s], out.sets.back().of_node));
            set_counts.push_back(count);
        }
        const auto slots_of = [&](const SetId& set) -> const std::vector<int>& {
            return set.kind == SetKind::IN    ? in_slots
                   : set.kind == SetKind::OUT ? out_slots
                                              : set_slots[static_cast<std::size_t>(set.index)];
        };
        const auto cut_of = [&](const SetId& set) -> const std::vector<int>& {
            return set.kind == SetKind::IN    ? cut.in
                   : set.kind == SetKind::OUT ? cut.out
                                              : cut.sets[static_cast<std::size_t>(set.index)];
        };
        // Calls each(node, square, tables) for the columns of a block that stand; the tables are those from the node's
        // level to the levels that stand of the rows.
        const auto over_columns = [&](std::size_t t, const auto& each) {
            const OperatorLevels::Between& between = levels.blocks[t];
            std::set<int> to_levels;
            for (const int n : cut_of(between.to)) {
                to_levels.insert(levels.tree(between.to).nodes[static_cast<std::size_t>(n)].level);
            }
            std::map<int, std::vector<const OperatorLevels::Table*>> tables;  // by the level of the column
            for (const int n : cut_of(between.from)) {
                const PlaceTree::Node& node = levels.tree(between.from).nodes[static_cast<std::size_t>(n)];
                const auto [found, fresh] = tables.try_emplace(node.level);
                for (const int level : to_levels) {
                    if (fresh) {
                        found->second.push_back(&levels.table(asset, t, level, node.level));
                    }
                }
                for (int q = 0; q < node.squares; ++q) {
                    each(node, q, found->second);
                }
            }
        };
        // The pairs are counted before any table is made, and no further than it takes to know that there are too many:
        // most cells the picture shows from near go by unknown, and theirs are the largest operators.
        const auto places = [&](const SetId& set) -> const AtCut::Places& {
            return set.kind == SetKind::IN    ? out.in
                   : set.kind == SetKind::OUT ? out.out
                                              : out.sets[static_cast<std::size_t>(set.index)];
        };
        const long work = work_of(asset);
        std::vector<std::size_t> pairs(levels.blocks.size());
        long counted = 0;
        for (std::size_t t = 0; t < levels.blocks.size(); ++t) {
            const OperatorLevels::Between& b = levels.blocks[t];
            pairs[t] = with_values(asset, b, [&](const SparseBlock& values) {
                return pairs_of(values, levels.tree(b.to), places(b.to), size_of(levels.tree(b.to), cut_of(b.to)),
                                levels.tree(b.from), places(b.from), size_of(levels.tree(b.from), cut_of(b.from)));
            });
            counted += static_cast<long>(pairs[t]);
            if (WORTH * counted >= work) {
                return by_unknown(levels, std::move(cut));
            }
        }
        small.entries.in_ref.resize(static_cast<std::size_t>(ins));
        for (int i = 0; i < ins; ++i) {
            small.entries.in_group.push_back({i, 1});
        }
        small.entries.out_ref.resize(static_cast<std::size_t>(outs));
        small.entries.in_measure.resize(static_cast<std::size_t>(ins));
        small.entries.out_measure.resize(static_cast<std::size_t>(outs));
        small.reflected_share.resize(static_cast<std::size_t>(outs));
        small.through_share.resize(static_cast<std::size_t>(outs));
        for (std::size_t g = 0; g < in_slots.size(); ++g) {
            if (in_slots[g] >= 0) {
                small.entries.in_measure[static_cast<std::size_t>(in_slots[g])] = levels.in.measure[g].x;
            }
        }
        for (std::size_t g = 0; g < out_slots.size(); ++g) {
            if (out_slots[g] >= 0) {
                const auto at = static_cast<std::size_t>(out_slots[g]);
                const Real nu = levels.out.measure[g].x;
                small.entries.out_measure[at] = nu;
                small.reflected_share[at] = (1 / nu) * levels.reflected[g];
                small.through_share[at] = levels.passes[g].x / nu;
            }
        }
        for (std::size_t s = 0; s < levels.sets.size(); ++s) {
            small.broad.sets.push_back({asset.broad.sets[s].name, set_counts[s], 1, {}});
            small.private_measure.emplace_back(static_cast<std::size_t>(set_counts[s]));
            for (std::size_t g = 0; g < set_slots[s].size(); ++g) {
                if (set_slots[s][g] >= 0) {
                    small.private_measure.back()[static_cast<std::size_t>(set_slots[s][g])] = levels.sets[s].measure[g];
                }
            }
        }
        for (std::size_t t = 0; t < levels.blocks.size(); ++t) {
            const OperatorLevels::Between& between = levels.blocks[t];
            const std::vector<int>&rows = slots_of(between.to), &cols = slots_of(between.from);
            // (The columns that stand come in the order of their unknowns: the block is kept by column.)
            SparseBlock block;
            block.rows.reserve(pairs[t]);
            block.cols.reserve(pairs[t]);
            block.vals.reserve(pairs[t]);
            over_columns(t,
                         [&](const PlaceTree::Node& node, int q, const std::vector<const OperatorLevels::Table*>& of) {
                             const auto h = static_cast<std::size_t>(node.in_level + q);
                             block.group_begin.push_back(static_cast<int>(block.vals.size()));
                             for (const OperatorLevels::Table* const table : of) {
                                 for (std::size_t k = table->start[h]; k < table->start[h + 1]; ++k) {
                                     const int row = rows[static_cast<std::size_t>(table->rows[k])];
                                     if (row >= 0) {
                                         block.rows.push_back(row);
                                         block.cols.push_back(cols[static_cast<std::size_t>(node.first + q)]);
                                         block.vals.push_back(table->vals[k]);
                                     }
                                 }
                             }
                         });
            block.group_begin.push_back(static_cast<int>(block.vals.size()));
            if (between.block < 0) {
                small.through = std::move(block);
                continue;
            }
            Block b;
            b.from = between.from;
            b.to = between.to;
            b.payload = std::move(block);
            small.broad.blocks.push_back(std::move(b));
        }
        out.cut = std::move(cut);
        return out;
    }

    std::vector<Colour> gathered(const PlaceTree& tree, const std::vector<int>& cut, const std::vector<Colour>& from) {
        if (from.empty()) {
            return {};
        }
        std::vector<Colour> to(static_cast<std::size_t>(size_of(tree, cut)));
        over(tree, cut, [&](std::size_t i, std::size_t slot, int) { to[slot] = to[slot] + from[i]; });
        return to;
    }

    std::vector<Colour> dealt(const PlaceTree& tree, const std::vector<int>& cut, const std::vector<Colour>& from) {
        if (from.empty()) {
            return {};
        }
        std::vector<Colour> to(tree.place_of.size());
        over(tree, cut, [&](std::size_t i, std::size_t slot, int at) {
            to[i] = tree.share(static_cast<int>(i), at) * from[slot];
        });
        return to;
    }

    std::vector<Colour> even(const PlaceTree& tree, const std::vector<int>& cut, const std::vector<Colour>& from) {
        std::vector<Colour> to(tree.place_of.size());
        over(tree, cut, [&](std::size_t i, std::size_t slot, int) { to[i] = from[slot]; });
        return to;
    }

    std::vector<Colour> mean(const PlaceTree& tree, const std::vector<int>& cut, const std::vector<Colour>& from) {
        std::vector<Colour> to(static_cast<std::size_t>(size_of(tree, cut)));
        over(tree, cut, [&](std::size_t i, std::size_t slot, int at) {
            to[slot] = to[slot] + tree.share(static_cast<int>(i), at) * from[i];
        });
        return to;
    }

}  // namespace bolt::gaze
