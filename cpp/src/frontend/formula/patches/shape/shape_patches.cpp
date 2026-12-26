#include "shape_builder.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <numeric>
#include <utility>

#include "bolt/core/numerics.hpp"
#include "edge_pairs.hpp"

namespace bolt::detail {

    namespace {

        // The side of the cube of the cell's axes that a normal looks through, 0 to 5. On an edge or a corner the
        // first of the sides that meet there, x before y before z, so that rounding decides nothing.
        int cube_side(Vec3 normal) {
            const Real most =
                std::max({std::abs(normal.x), std::abs(normal.y), std::abs(normal.z)}) - numerics().cube_edge;
            const int axis = std::abs(normal.x) >= most ? 0 : std::abs(normal.y) >= most ? 1 : 2;
            return 2 * axis + (normal[axis] < 0.0 ? 1 : 0);
        }

    }  // namespace

    // The patches: fragments of one box (entry piece), side and material that share an
    // edge, whose normals lie within the crease angle and look through one side of the cube of the
    // cell's axes: from facet to facet a round body has no crease, and a patch that wrapped it would
    // have a normal that faces half of it alone. The sweep along x stops at the
    // largest reach any pair of the group can have, not at the reach of the pair in hand
    // (a later fragment of a longer edge reaches farther).
    void ShapeBuilder::join_patches() {
        looks_.resize(shape_.fragments.size());
        std::transform(shape_.fragments.begin(), shape_.fragments.end(), looks_.begin(),
                       [](const Fragment& f) { return cube_side(f.normal); });
        const Real edge_share = numerics().component_edge;
        std::map<std::vector<int>, std::vector<int>> groups;
        for (std::size_t i = 0; i < shape_.fragments.size(); ++i) {
            const Fragment& f = shape_.fragments[i];
            const Piece& pc = pieces_[static_cast<std::size_t>(f.piece)];
            for (const int side : {1, -1}) {
                // The back of a one-sided piece has no patch (a surface lying in a face is one-sided here: the
                // back of a two-sided scene surface is a piece of its own). A TWO-SIDED piece has both, a
                // surface lying in a face included: for a transmitting or partly covered surface the back is
                // the inside of the body, met by the cell's own lines, and without a patch there nothing
                // arriving from the inside is held.
                if (side < 0 && !pc.two_sided) {
                    continue;
                }
                std::vector<int> key = {pc.face >= 0 ? 1 : 0, pc.material, side, pc.face >= 0 ? f.entry_piece : 0};
                for (const char s : box_signs_[i]) {
                    key.push_back(s);
                }
                groups[key].push_back(static_cast<int>(i));
            }
        }
        for (const auto& [key, members] : groups) {
            const int side = key[2];
            const std::size_t n = members.size();
            std::vector<const Poly3*> polygons;
            for (const int f : members) {
                polygons.push_back(&shape_.fragments[static_cast<std::size_t>(f)].poly);
            }
            const auto together = [&](std::size_t ia, std::size_t ib) {
                const std::size_t a = static_cast<std::size_t>(members[ia]), b = static_cast<std::size_t>(members[ib]);
                return !(dot(shape_.fragments[a].normal, shape_.fragments[b].normal) < crease_cosine_) &&
                       looks_[a] == looks_[b];
            };
            UnionFind uf(n);
            for (const auto& [ia, ib] : pairs_with_an_edge(polygons, edge_share, together)) {
                uf.join(static_cast<int>(ia), static_cast<int>(ib));
            }
            std::map<int, int> patch_of_root;
            for (std::size_t m = 0; m < n; ++m) {
                const int root = uf.find(static_cast<int>(m));
                auto it = patch_of_root.find(root);
                if (it == patch_of_root.end()) {
                    it = patch_of_root.emplace(root, static_cast<int>(shape_.patches.size())).first;
                    Patch p;
                    p.side = side;
                    shape_.patches.push_back(std::move(p));
                }
                Patch& p = shape_.patches[static_cast<std::size_t>(it->second)];
                const int fi = members[m];
                p.fragments.push_back(fi);
                shape_.fragments[static_cast<std::size_t>(fi)].patch[side > 0 ? 0 : 1] = it->second;
            }
        }
    }

    // The connected surfaces: every fragment of one material and one side (of one
    // face for a surface lying in a face) against its neighbours by an edge, over the
    // whole cell; two patches of one surface are the neighbours of the reconstruction. (By the crease
    // alone: a round body is one surface, whichever way its patches look.)
    void ShapeBuilder::join_surfaces() {
        surfaces_ = UnionFind(shape_.patches.size());
        // The graph of the patches that share an edge of their fragments (one side, one
        // material, the crease rule): what the supports follow, never nearness.
        shape_.adjacent.assign(shape_.patches.size(), {});
        const Real edge_share = numerics().component_edge;
        std::map<std::vector<int>, std::vector<std::pair<int, int>>> classes;  // key -> (fragment, side)
        for (std::size_t i = 0; i < shape_.fragments.size(); ++i) {
            const Piece& pc = pieces_[static_cast<std::size_t>(shape_.fragments[i].piece)];
            for (const int side : {1, -1}) {
                if (shape_.fragments[i].patch[side > 0 ? 0 : 1] >= 0) {
                    classes[{pc.face, pc.material, side}].push_back({static_cast<int>(i), side});
                }
            }
        }
        for (const auto& [key, members] : classes) {
            std::vector<const Poly3*> polygons;
            for (const auto& [f, side] : members) {
                polygons.push_back(&shape_.fragments[static_cast<std::size_t>(f)].poly);
            }
            const auto together = [&](std::size_t ia, std::size_t ib) {
                return !(dot(shape_.fragments[static_cast<std::size_t>(members[ia].first)].normal,
                             shape_.fragments[static_cast<std::size_t>(members[ib].first)].normal) < crease_cosine_);
            };
            for (const auto& [ia, ib] : pairs_with_an_edge(polygons, edge_share, together)) {
                const auto patch_of = [&](std::size_t m) {
                    const auto& [fragment, side] = members[m];
                    return shape_.fragments[static_cast<std::size_t>(fragment)].patch[side > 0 ? 0 : 1];
                };
                const int pa = patch_of(ia), pb = patch_of(ib);
                surfaces_.join(pa, pb);
                if (pa != pb) {
                    shape_.adjacent[static_cast<std::size_t>(pa)].push_back(pb);
                    shape_.adjacent[static_cast<std::size_t>(pb)].push_back(pa);
                }
            }
        }
        for (std::vector<int>& a : shape_.adjacent) {
            std::sort(a.begin(), a.end());
            a.erase(std::unique(a.begin(), a.end()), a.end());
        }
    }

    std::vector<int> ShapeBuilder::parts_of_patches() {
        std::vector<int> part(shape_.patches.size(), -1);
        for (std::size_t q = 0; q < shape_.patches.size(); ++q) {
            for (const int fi : shape_.patches[q].fragments) {
                const int piece = shape_.fragments[static_cast<std::size_t>(fi)].entry_piece;
                if (piece >= 0) {
                    part[q] = entry_parts_.find(piece);
                    break;
                }
            }
        }
        return part;
    }

    // The SLIVER patches: a patch whose area is below numerics().patch_sliver_share of its
    // largest neighbour's (a neighbour that shares an edge with it, on one side of one
    // material, that looks through the same side of the cube, within ONE BIN PART of a face's entry
    // pieces: never across a bin's border, a part's border or a contact line) is merged into that
    // neighbour, the smallest first, a neighbour that has taken others counted with them. The cut by the
    // lattice planes and the entry pieces leaves such patches. A sliver that lies in another bin than its
    // neighbour is a patch of its own, as the definition says (an interior patch is one connected piece of
    // surface inside one face-bin part): what the merge protected against, a small patch
    // taking a full patch's weight, cannot happen, for a patch is read by itself alone and its
    // reach (its stencil and the extent of its slope's fit) is its own size, `half`, taken from its
    // own fragments.
    void ShapeBuilder::merge_slivers() {
        UnionFind merged = merged_slivers();
        renumber(merged);
    }

    UnionFind ShapeBuilder::merged_slivers() {
        const std::size_t n = shape_.patches.size();
        const std::vector<int> part = parts_of_patches();
        // The bin of a patch lying in a face: its entry piece (every fragment of one patch of a
        // surface in a face has the same one before the merge); -1 for a surface that lies in no face.
        std::vector<int> bin(n, -1), side_of(n);
        for (std::size_t q = 0; q < n; ++q) {
            const auto first = static_cast<std::size_t>(shape_.patches[q].fragments.front());
            const Fragment& f = shape_.fragments[first];
            side_of[q] = looks_[first];
            if (pieces_[static_cast<std::size_t>(f.piece)].face >= 0) {
                bin[q] = f.entry_piece;
            }
        }
        const auto same_part = [&](std::size_t a, std::size_t b) {
            return (part[a] < 0 || part[b] < 0 || part[a] == part[b]) &&
                   (bin[a] < 0 || bin[b] < 0 || bin[a] == bin[b]) && side_of[a] == side_of[b];
        };
        std::vector<Real> mass(n, 0.0);
        for (std::size_t q = 0; q < n; ++q) {
            for (const int fi : shape_.patches[q].fragments) {
                mass[q] += shape_.fragments[static_cast<std::size_t>(fi)].area;
            }
        }
        std::vector<std::size_t> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return mass[a] < mass[b]; });
        UnionFind merged(n);
        std::vector<char> absorbed(n, 0);
        for (const std::size_t q : order) {
            if (absorbed[q]) {
                continue;
            }
            const int rq = merged.find(static_cast<int>(q));
            int best = -1;
            for (const int a : shape_.adjacent[q]) {
                const int ra = merged.find(a);
                if (ra == rq || !same_part(q, static_cast<std::size_t>(a))) {
                    continue;
                }
                if (best < 0 || mass[static_cast<std::size_t>(ra)] > mass[static_cast<std::size_t>(best)]) {
                    best = ra;
                }
            }
            if (best >= 0 && mass[static_cast<std::size_t>(rq)] <
                                 numerics().patch_sliver_share * mass[static_cast<std::size_t>(best)]) {
                const Real total = mass[static_cast<std::size_t>(rq)] + mass[static_cast<std::size_t>(best)];
                merged.join(rq, best);
                mass[static_cast<std::size_t>(merged.find(rq))] = total;
                absorbed[q] = 1;
            }
        }
        return merged;
    }

    // The patches that are left, in the order of their first member, with the
    // fragments of the patches merged into them.
    void ShapeBuilder::renumber(UnionFind& merged) {
        const std::size_t n = shape_.patches.size();
        std::map<int, int> index_of_root;
        std::vector<int> new_of(n, -1);
        std::vector<Patch> kept;
        std::vector<int> surface_of;
        for (std::size_t q = 0; q < n; ++q) {
            const int root = merged.find(static_cast<int>(q));
            auto it = index_of_root.find(root);
            if (it == index_of_root.end()) {
                it = index_of_root.emplace(root, static_cast<int>(kept.size())).first;
                Patch p;
                p.side = shape_.patches[q].side;
                kept.push_back(std::move(p));
                surface_of.push_back(surfaces_.find(static_cast<int>(q)));
            }
            new_of[q] = it->second;
            Patch& into = kept[static_cast<std::size_t>(it->second)];
            into.fragments.insert(into.fragments.end(), shape_.patches[q].fragments.begin(),
                                  shape_.patches[q].fragments.end());
        }
        for (Fragment& f : shape_.fragments) {
            for (int& id : f.patch) {
                if (id >= 0) {
                    id = new_of[static_cast<std::size_t>(id)];
                }
            }
        }
        std::vector<std::vector<int>> adjacent(kept.size());
        for (std::size_t q = 0; q < n; ++q) {
            for (const int a : shape_.adjacent[q]) {
                if (new_of[q] != new_of[static_cast<std::size_t>(a)]) {
                    adjacent[static_cast<std::size_t>(new_of[q])].push_back(new_of[static_cast<std::size_t>(a)]);
                }
            }
        }
        for (std::vector<int>& a : adjacent) {
            std::sort(a.begin(), a.end());
            a.erase(std::unique(a.begin(), a.end()), a.end());
        }
        for (std::size_t q = 0; q < kept.size(); ++q) {
            kept[q].surface = surface_of[q];
        }
        shape_.patches = std::move(kept);
        shape_.adjacent = std::move(adjacent);
    }

}  // namespace bolt::detail
