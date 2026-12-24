#include "surfaces.hpp"

#include <algorithm>
#include <map>
#include <set>
#include <utility>

#include "bolt/core/numerics.hpp"
#include "bolt/unified/shared_edges.hpp"
#include "triangle_setup.hpp"

namespace bolt {

    namespace {

        int find(std::vector<int>& parent, int x) {
            while (parent[static_cast<std::size_t>(x)] != x) {
                parent[static_cast<std::size_t>(x)] =
                    parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
                x = parent[static_cast<std::size_t>(x)];
            }
            return x;
        }
        // The lesser root stays the root, so the number of a component is its least triangle.
        void unite(std::vector<int>& parent, int a, int b) {
            a = find(parent, a);
            b = find(parent, b);
            parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
        }

        // The triangles of the cell that have a corner beyond the plane.
        LentTriangles beyond(const UnifiedCell& cell, const PencilClip& clip) {
            LentTriangles out(cell.abilities.triangles.origin());
            for (const LentTriangle& t : cell.abilities.triangles) {
                if (std::any_of(t.p.begin(), t.p.end(), [&](Vec3 p) {
                        const Vec3 at = cell.placement.to_world(p);
                        return dot(at - clip.point, clip.normal) >
                               numerics().pencil_distance_round * (length(at) + length(clip.point));
                    })) {
                    out.push_back(t);
                }
            }
            return out;
        }

    }  // namespace

    LentCells::LentCells(const Carrier& carrier, bool lamp_end, const PencilClip* clip, PencilCounts* counts)
        : carrier_(carrier) {
        const auto cells = static_cast<std::size_t>(carrier.count());
        auto lent = std::make_shared<std::vector<LentTriangles>>(cells);
        std::vector<int> lending;
        for (int c = 0; c < carrier.count(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            // For the lamp end a cell that is a meeting at its face is met at its region's entry, whatever it lends;
            // else the cells that hold content and do not lend are answered by lines.
            if (lamp_end ? meets_at_face(cell) : holds_unlent_content(cell)) {
                unlent_.push_back(c);
            }
            if (lends_triangles(cell) && cell.geometry.has_region() && !(lamp_end && meets_at_face(cell))) {
                (*lent)[static_cast<std::size_t>(c)] = clip != nullptr ? beyond(cell, *clip) : cell.abilities.triangles;
                if (!(*lent)[static_cast<std::size_t>(c)].empty()) {
                    lending.push_back(c);
                }
            }
        }
        lent_ = std::move(lent);
        first_.resize(cells);
        int next = 0;
        for (std::size_t c = 0; c < cells; ++c) {
            first_[c] = next;
            next += static_cast<int>((*lent_)[c].size());
        }
        // The largest first: no thread is left with one at the end.
        std::stable_sort(lending.begin(), lending.end(),
                         [&](int a, int b) { return triangles(a).size() > triangles(b).size(); });
        long edges = 0, shared = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : edges, shared)
        for (std::size_t k = 0; k < lending.size(); ++k) {
            const UnifiedCell& cell = carrier.cell(lending[k]);
            bool made = false;
            const LentMesh& mesh = triangles(lending[k]).mesh(cell.geometry, &made);
            edges += made ? mesh.edges : 0;
            shared += made ? mesh.shared : 0;
        }
        counts->edges_looked_up += edges;
        counts->edges_shared += shared;
        find_links(counts);
    }

    const LentMesh& LentCells::mesh(int cell) const {
        const UnifiedCell& c = carrier_.cell(cell);
        return triangles(cell).mesh(c.geometry);
    }

    const std::vector<LentCells::Link>& LentCells::links(int cell) const {
        static const std::vector<Link> none;
        const int p = place_[static_cast<std::size_t>(cell)];
        return p < 0 ? none : links_[static_cast<std::size_t>(p)];
    }

    const std::vector<int>& LentCells::linked(int cell) const {
        static const std::vector<int> none;
        const int p = place_[static_cast<std::size_t>(cell)];
        return p < 0 ? none : groups_[static_cast<std::size_t>(group_[static_cast<std::size_t>(p)])];
    }

    // Only edges in the faces of the regions can be two cells' at once. They are compared in the world, and with them
    // the loose edges of a cell that stands elsewhere than its triangles were made.
    void LentCells::find_links(PencilCounts* counts) {
        place_.assign(static_cast<std::size_t>(carrier_.count()), -1);
        const auto same = [](Vec3 a, Vec3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; };
        std::vector<DirectedEdge> edges;
        for (int c = 0; c < carrier_.count(); ++c) {
            if (triangles(c).empty()) {
                continue;
            }
            const Placement& at = carrier_.cell(c).placement;
            const LentMesh& alone = mesh(c);
            const auto add = [&](const LentMesh::Edge& e) {
                const std::array<Vec3, 3>& p = triangles(c)[static_cast<std::size_t>(e.triangle)].p;
                add_edge(&edges, at.to_world(p[static_cast<std::size_t>(e.edge)]),
                         at.to_world(p[static_cast<std::size_t>((e.edge + 1) % 3)]), c, e.triangle, e.edge);
            };
            const Placement made{};
            const bool moved = !same(at.origin, triangles(c).origin()) || !same(at.axis[0], made.axis[0]) ||
                               !same(at.axis[1], made.axis[1]) || !same(at.axis[2], made.axis[2]);
            for (const LentMesh::Edge& e : alone.rim) {
                if (!moved ||
                    alone.neighbour[static_cast<std::size_t>(e.triangle)][static_cast<std::size_t>(e.edge)] >= 0) {
                    add(e);
                }
            }
            if (moved) {
                std::for_each(alone.loose.begin(), alone.loose.end(), add);
            }
        }
        std::vector<int> cells;
        const auto links_of = [&](int c) -> std::vector<Link>& {
            int& p = place_[static_cast<std::size_t>(c)];
            if (p < 0) {
                p = static_cast<int>(cells.size());
                cells.push_back(c);
                links_.emplace_back();
            }
            return links_[static_cast<std::size_t>(p)];
        };
        std::vector<std::pair<int, int>> pairs;
        by_place(&edges, [&](const DirectedEdge* a, const DirectedEdge* end) {
            const bool one = joined(a, end);
            for (const DirectedEdge* e = a; e != end; ++e) {
                const DirectedEdge& other = one ? a[e == a ? 1 : 0] : *e;
                const int alone =
                    mesh(e->owner).neighbour[static_cast<std::size_t>(e->triangle)][static_cast<std::size_t>(e->edge)];
                if (one && (other.owner != e->owner || alone != other.triangle)) {
                    links_of(e->owner).push_back({e->triangle, e->edge, other.owner, other.triangle});
                    ++counts->edges_shared;
                    pairs.push_back({e->owner, other.owner});
                } else if (!one && alone >= 0) {
                    links_of(e->owner).push_back({e->triangle, e->edge, -1, -1});
                    --counts->edges_shared;
                }
            }
        });
        std::vector<int> parent(cells.size());
        for (std::size_t k = 0; k < parent.size(); ++k) {
            parent[k] = static_cast<int>(k);
        }
        for (const auto& [a, b] : pairs) {
            unite(parent, place_[static_cast<std::size_t>(a)], place_[static_cast<std::size_t>(b)]);
        }
        std::map<int, int> group_of;
        for (std::size_t k = 0; k < cells.size(); ++k) {
            const auto found = group_of.emplace(find(parent, static_cast<int>(k)), static_cast<int>(groups_.size()));
            if (found.second) {
                groups_.emplace_back();
            }
            group_.push_back(found.first->second);
            groups_[static_cast<std::size_t>(group_.back())].push_back(cells[k]);
        }
    }

    SeenSurfaces::SeenSurfaces(const LentCells& lent, const PencilView& view)
        : lent_(lent), view_(view), numbers_(std::make_shared<PencilComponents>()),
          count_(static_cast<std::size_t>(lent.carrier().count())) {
        numbers_->lent = lent.all();
        numbers_->first.assign(count_.size(), -1);
    }

    bool SeenSurfaces::same_for(const PencilView& view) const {
        const auto same = [](Vec3 a, Vec3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; };
        return view.kind == view_.kind && (view.kind == PencilKind::PERSPECTIVE ? same(view.origin, view_.origin)
                                                                                : same(view.forward, view_.forward));
    }

    void SeenSurfaces::add(const std::vector<int>& cells) {
        // With a cell go those that hang together with it: its surfaces may go on through one that no line meets.
        std::vector<int> fresh;
        std::set<int> joins;
        std::size_t size = numbers_->number.size();
        const auto take = [&](int c) {
            int& first = numbers_->first[static_cast<std::size_t>(c)];
            if (first < 0) {
                first = static_cast<int>(size);
                size += lent_.triangles(c).size();
                fresh.push_back(c);
            }
        };
        for (const int c : cells) {
            if (lent_.triangles(c).empty() || numbers_->first[static_cast<std::size_t>(c)] >= 0) {
                continue;
            }
            take(c);
            for (const int other : lent_.linked(c)) {
                take(other);
                joins.insert(lent_.linked(c).front());
            }
        }
        numbers_->number.resize(size);
        facing_.resize(size);
        cut_.resize(size);
        std::stable_sort(fresh.begin(), fresh.end(),
                         [&](int a, int b) { return lent_.triangles(a).size() > lent_.triangles(b).size(); });
#pragma omp parallel for schedule(dynamic, 1)
        for (std::size_t k = 0; k < fresh.size(); ++k) {
            make(fresh[k]);
        }
        for (const int c : joins) {
            join(lent_.linked(c));
        }
    }

    void SeenSurfaces::make(int cell) {
        const LentTriangles& triangles = lent_.triangles(cell);
        const LentMesh& mesh = lent_.mesh(cell);
        const Placement& placement = lent_.carrier().cell(cell).placement;
        const std::size_t n = triangles.size(), first = at(cell, 0);
        signed char* const facing = facing_.data() + first;
        for (std::size_t t = 0; t < n; ++t) {
            facing[t] = static_cast<signed char>(facing_of(view_, placement, triangles[t]));
        }
        std::vector<std::array<int, 3>> changed;
        const std::vector<std::array<int, 3>>* neighbour = &mesh.neighbour;
        if (!lent_.links(cell).empty()) {
            changed = mesh.neighbour;
            for (const LentCells::Link& l : lent_.links(cell)) {
                changed[static_cast<std::size_t>(l.triangle)][static_cast<std::size_t>(l.edge)] = -1;
            }
            neighbour = &changed;
        }
        std::vector<int> parent(n);
        for (std::size_t t = 0; t < n; ++t) {
            parent[t] = static_cast<int>(t);
        }
        for (std::size_t t = 0; t < n; ++t) {
            std::uint8_t cut = 0;
            for (int k = 0; k < 3; ++k) {
                const int m = (*neighbour)[t][static_cast<std::size_t>(k)];
                if (facing[t] == 0 || m < 0 || facing[m] != facing[t]) {
                    cut = static_cast<std::uint8_t>(cut | (1u << k));
                } else if (static_cast<std::size_t>(m) > t) {
                    unite(parent, static_cast<int>(t), m);
                }
            }
            cut_[first + t] = cut;
        }
        long roots = 0;
        for (std::size_t t = 0; t < n; ++t) {
            const int root = facing[t] == 0 ? -1 : find(parent, static_cast<int>(t));
            numbers_->number[first + t] = root < 0 ? -1 : lent_.first(cell) + root;
            roots += root == static_cast<int>(t) ? 1 : 0;
        }
        count_[static_cast<std::size_t>(cell)] = roots;
    }

    // The components of cells that share edges, joined across them.
    void SeenSurfaces::join(const std::vector<int>& group) {
        std::map<int, int> place;
        std::vector<int> number;
        for (const int c : group) {
            for (std::size_t t = 0; t < lent_.triangles(c).size(); ++t) {
                const int n = component(c, static_cast<int>(t));
                if (n >= 0) {
                    place.emplace(n, 0);
                }
            }
        }
        for (auto& [n, p] : place) {
            p = static_cast<int>(number.size());
            number.push_back(n);
        }
        std::vector<int> parent(number.size());
        for (std::size_t k = 0; k < parent.size(); ++k) {
            parent[k] = static_cast<int>(k);
        }
        for (const int c : group) {
            for (const LentCells::Link& l : lent_.links(c)) {
                const int side = facing(c, l.triangle);
                if (l.cell < 0 || side == 0 || facing(l.cell, l.other) != side) {
                    continue;
                }
                cut_[at(c, l.triangle)] = static_cast<std::uint8_t>(cut_[at(c, l.triangle)] & ~(1u << l.edge));
                unite(parent, place.at(component(c, l.triangle)), place.at(component(l.cell, l.other)));
            }
        }
        for (const int c : group) {
            long roots = 0;
            for (std::size_t t = 0; t < lent_.triangles(c).size(); ++t) {
                int& n = numbers_->number[at(c, static_cast<int>(t))];
                if (n >= 0) {
                    n = number[static_cast<std::size_t>(find(parent, place.at(n)))];
                    roots += n == lent_.first(c) + static_cast<int>(t) ? 1 : 0;
                }
            }
            count_[static_cast<std::size_t>(c)] = roots;
        }
    }

}  // namespace bolt
