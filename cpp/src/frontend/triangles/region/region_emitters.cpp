#include "region_emitters.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "../surface/surface_event.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/frontend/triangles/pieces/primitive.hpp"

namespace bolt {

    namespace detail {

        namespace {

            Real channel_sum(Colour c) {
                return c.x + c.y + c.z;
            }

        }  // namespace

        EmitterSet::EmitterSet(const Scene& scene, const RegionContent& content) {
            const std::vector<Piece>& pieces = content.pieces();
            Real running = 0.0;
            for (std::size_t i = 0; i < pieces.size(); ++i) {
                const Material& m = scene.materials[static_cast<std::size_t>(pieces[i].material)];
                if (!(channel_sum(m.emitted) > 0.0) || surface_kind(m) != SurfaceKind::LAMBERT) {
                    continue;
                }
                Emitter e;
                e.piece = static_cast<int>(i);
                if (m.opacity.partial()) {
                    e.cover = [fn = content.cover_function(), pc = pieces[i]](Vec3 p) { return fn(pc, p); };
                }
                e.pc = pieces[i];
                e.radiance = m.emitted;
                e.area = pieces[i].area;
                e.p = pieces[i].p;
                e.normal = pieces[i].frame.m;
                list_.push_back(e);
                running += PI * e.area * channel_sum(e.radiance);
                cumulative_.push_back(running);
                // A two-sided triangle emits from both sides. A surface in a face looks out of its region on one
                // side only and the other side is the cell across's, which meets it at the face; where the face has
                // no cell across (the other side is met from behind here, a partly covered piece) the back is this
                // cell's emitter too.
                const bool both = pieces[i].triangle >= 0 &&
                                  scene.triangles[static_cast<std::size_t>(pieces[i].triangle)].two_sided &&
                                  (pieces[i].face < 0 || (pieces[i].two_sided && !pieces[i].back_across));
                if (both) {
                    Emitter b = e;
                    b.back = true;
                    b.p = {e.pc.p[0], e.pc.p[2], e.pc.p[1]};
                    b.normal = -1.0 * e.pc.frame.m;
                    list_.push_back(b);
                    running += PI * b.area * channel_sum(b.radiance);
                    cumulative_.push_back(running);
                }
            }
            total_ = running;
            for (Real& c : cumulative_) {
                c /= total_;
            }
            for (std::size_t k = 0; k < list_.size(); ++k) {
                share_.push_back(k == 0 ? cumulative_[0] : cumulative_[k] - cumulative_[k - 1]);
            }
            if (list_.size() > kExactMax) {
                order_.resize(list_.size());
                for (std::size_t k = 0; k < order_.size(); ++k) {
                    order_[k] = static_cast<int>(k);
                }
                build_node(0, static_cast<int>(list_.size()));
                if (list_.size() <= kGroupedMax) {
                    make_groups();
                }
            }
        }

        int EmitterSet::build_node(int first, int count) {
            const int self = static_cast<int>(nodes_.size());
            nodes_.emplace_back();
            const Real inf = std::numeric_limits<Real>::infinity();
            Vec3 lo{inf, inf, inf}, hi{-inf, -inf, -inf};
            Real share_min = inf, per_area_min = inf;
            for (int t = first; t < first + count; ++t) {
                const std::size_t k = static_cast<std::size_t>(order_[static_cast<std::size_t>(t)]);
                share_min = std::min(share_min, share_[k]);
                per_area_min = std::min(per_area_min, share_[k] / list_[k].area);
                for (const Vec3& p : list_[k].p) {
                    lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                    hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
                }
            }
            nodes_[static_cast<std::size_t>(self)].lo = lo;
            nodes_[static_cast<std::size_t>(self)].hi = hi;
            nodes_[static_cast<std::size_t>(self)].share_min = share_min;
            nodes_[static_cast<std::size_t>(self)].per_area_min = per_area_min;
            nodes_[static_cast<std::size_t>(self)].first = first;
            nodes_[static_cast<std::size_t>(self)].count = count;
            if (count <= 4) {
                return self;
            }
            // Split at the median of the emitters' first corners along the box's longest axis.
            const Vec3 e = hi - lo;
            const int axis = e.x >= e.y && e.x >= e.z ? 0 : (e.y >= e.z ? 1 : 2);
            auto coordinate = [&](int k) {
                const Vec3& p = list_[static_cast<std::size_t>(k)].p[0];
                return axis == 0 ? p.x : (axis == 1 ? p.y : p.z);
            };
            const int half = count / 2;
            std::nth_element(order_.begin() + first, order_.begin() + first + half, order_.begin() + first + count,
                             [&](int a, int b) { return coordinate(a) < coordinate(b); });
            const int left = build_node(first, half);
            const int right = build_node(first + half, count - half);
            nodes_[static_cast<std::size_t>(self)].left = left;
            nodes_[static_cast<std::size_t>(self)].right = right;
            return self;
        }

        Real EmitterSet::density_lower(Vec3 x) const {
            const Real eps = std::numeric_limits<Real>::epsilon();
            const Real inf = std::numeric_limits<Real>::infinity();
            if (list_.empty() || !std::isfinite(x.x) || !std::isfinite(x.y) || !std::isfinite(x.z)) {
                return 0.0;
            }
            // Lowers *least to emitter k's reported density; false when x is in front of it and it has no draw (not
            // proved).
            const auto in_front = [&](const Emitter& e) {
                return dot(cross(e.p[1] - e.p[0], e.p[2] - e.p[0]), x - e.p[0]) > 0.0;
            };
            auto exact = [&](std::size_t k, Real* least) {
                const Emitter& e = list_[k];
                Vec3 point{};
                Real omega = 0.0;
                if (triangle_point_seen(e.p, x, {0.5, 0.5}, &point, &omega)) {
                    *least = std::min(*least, share_[k] / omega);
                } else if (in_front(e)) {
                    return false;
                }
                return true;
            };
            const Real keep = 1.0 - 64.0 * eps;
            if (list_.size() <= kExactMax) {
                std::array<Real, kExactMax> light;
                const Real all = seen_from(x, &light);
                Real least = inf;
                for (std::size_t k = 0; k < list_.size(); ++k) {
                    if (light[k] > 0.0) {
                        least = std::min(least, channel_sum(list_[k].radiance));
                    } else if (in_front(list_[k])) {
                        return 0.0;
                    }
                }
                return all > 0.0 && std::isfinite(least) ? keep * (least / all) : Real(0.0);
            }
            if (!groups_.empty()) {
                Real all = 0.0, least = inf;
                for (const Group& g : groups_) {
                    const Real light = estimate(g, x);
                    if (!(light > 0.0)) {
                        continue;
                    }
                    all += light;
                    const Real dx = std::max({g.lo.x - x.x, x.x - g.hi.x, Real(0.0)});
                    const Real dy = std::max({g.lo.y - x.y, x.y - g.hi.y, Real(0.0)});
                    const Real dz = std::max({g.lo.z - x.z, x.z - g.hi.z, Real(0.0)});
                    const Real near = dx * dx + dy * dy + dz * dz, r2 = squared_distance(g, x);
                    least = std::min(least, g.least * std::max(near / r2, light / (Real(2.0) * PI * g.radiance)));
                }
                return all > 0.0 ? keep * (least / all) : Real(0.0);
            }
            // The reported solid angle is within relative 8 eps of the true one plus an absolute eps / 100
            // (triangle_point_seen takes the triple product from h: the largest error measured is 1.1 eps relative
            // and 8e-4 eps absolute).
            const Real rel = 1.0 + 8.0 * eps, absolute = 0.01 * eps;
            auto node_bound = [&](const Node& n) {
                const Real dx = std::max({n.lo.x - x.x, x.x - n.hi.x, Real(0.0)});
                const Real dy = std::max({n.lo.y - x.y, x.y - n.hi.y, Real(0.0)});
                const Real dz = std::max({n.lo.z - x.z, x.z - n.hi.z, Real(0.0)});
                Real b = n.share_min / (2.0 * PI * rel + absolute);
                const Real near = n.per_area_min * (dx * dx + dy * dy + dz * dz);
                if (near > 0.0) {
                    b = std::max<Real>(b, 1.0 / (rel / near + absolute / n.share_min));
                }
                return b;
            };
            struct Item {
                Real value;
                int node;  // -1: an emitters' exact value
            };
            std::vector<Item> heap;
            auto later = [](const Item& a, const Item& b) { return a.value > b.value; };
            auto push = [&](Item it) {
                heap.push_back(it);
                std::push_heap(heap.begin(), heap.end(), later);
            };
            push({node_bound(nodes_[0]), 0});
            for (int step = 0; step < kRefine; ++step) {
                std::pop_heap(heap.begin(), heap.end(), later);
                const Item top = heap.back();
                heap.pop_back();
                if (top.node < 0) {
                    return std::isfinite(top.value) ? keep * top.value : Real(0.0);
                }
                const Node& n = nodes_[static_cast<std::size_t>(top.node)];
                if (n.left < 0) {
                    Real least = inf;
                    for (int t = n.first; t < n.first + n.count; ++t) {
                        if (!exact(static_cast<std::size_t>(order_[static_cast<std::size_t>(t)]), &least)) {
                            return 0.0;
                        }
                    }
                    push({least, -1});
                } else {
                    push({node_bound(nodes_[static_cast<std::size_t>(n.left)]), n.left});
                    push({node_bound(nodes_[static_cast<std::size_t>(n.right)]), n.right});
                }
            }
            std::pop_heap(heap.begin(), heap.end(), later);
            const Real value = heap.back().value;
            return std::isfinite(value) ? keep * value : Real(0.0);
        }

        std::string toward_gap_of(const Scene& scene, const RegionContent& content, const EmitterSet& emitters,
                                  bool medium_emits) {
            if (medium_emits) {
                return "the region's medium emits: a collision carries the emission in EVENT.value, which toward does "
                       "not draw (it is volume emission, not the surface's)";
            }
            const std::vector<Piece>& pieces = content.pieces();
            const std::vector<Emitter>& list = emitters.list();
            std::string reason;
            // What the list draws, by piece: the front emitters and the back emitters.
            std::vector<int> front(pieces.size(), 0), back(pieces.size(), 0);
            for (const Emitter& e : list) {
                (e.back ? back : front)[static_cast<std::size_t>(e.piece)] += 1;
            }
            bool any_emission = false;
            for (std::size_t i = 0; i < pieces.size(); ++i) {
                const Piece& pc = pieces[i];
                const Material& m = scene.materials[static_cast<std::size_t>(pc.material)];
                const bool event_emits = m.emitted.x > 0.0 || m.emitted.y > 0.0 || m.emitted.z > 0.0;
                const bool listed = channel_sum(m.emitted) > 0.0;
                if (!event_emits && !listed) {
                    if (front[i] != 0 || back[i] != 0) {
                        return "piece " + std::to_string(i) + " is drawn by toward and its material emits nothing";
                    }
                    continue;
                }
                any_emission = true;
                if (m.emitted.x < 0.0 || m.emitted.y < 0.0 || m.emitted.z < 0.0) {
                    return "piece " + std::to_string(i) +
                           ": a negative channel of the emission (the event's and the "
                           "list's tests of 'emits' differ)";
                }
                const SurfaceKind kind = surface_kind(m);
                if (kind != SurfaceKind::LAMBERT) {
                    static const char* const names[] = {"Lambert", "mirror", "rough (metallic-roughness)", "glass",
                                                        "frosted glass"};
                    return "piece " + std::to_string(i) + " emits and is a " + names[static_cast<int>(kind)] +
                           " surface: a line meets its emission in EVENT.value, toward draws Lambert emitters only";
                }
                // The sides. The event of a line that meets the piece from behind carries emission iff the piece
                // is met from behind (the cell's piece is two-sided) and surface_cover is not dead there (the
                // parent triangle is two-sided: `dead = back && !parent.two_sided && !transmits`).
                const bool parent_two_sided = scene.triangles[static_cast<std::size_t>(pc.triangle)].two_sided;
                const bool back_events = pc.two_sided && parent_two_sided && !pc.back_across;
                if (front[i] != 1) {
                    return "piece " + std::to_string(i) + ": its front is drawn " + std::to_string(front[i]) +
                           " times (the line meets the front once)";
                }
                if (back[i] != (back_events ? 1 : 0)) {
                    return "piece " + std::to_string(i) + ": the line meets its back " +
                           (back_events ? "with emission" : "without emission") + " and toward draws it " +
                           std::to_string(back[i]) + " times" + "";
                }
                // The emitters of the piece: the material's radiance, the piece's area and corners, the coverage.
                for (const Emitter& e : list) {
                    if (e.piece != static_cast<int>(i)) {
                        continue;
                    }
                    const std::array<Vec3, 3> want = e.back ? std::array<Vec3, 3>{pc.p[0], pc.p[2], pc.p[1]} : pc.p;
                    bool same = e.radiance.x == m.emitted.x && e.radiance.y == m.emitted.y &&
                                e.radiance.z == m.emitted.z && e.area == pc.area;
                    for (int k = 0; k < 3; ++k) {
                        const std::size_t c = static_cast<std::size_t>(k);
                        same = same && e.p[c].x == want[c].x && e.p[c].y == want[c].y && e.p[c].z == want[c].z;
                    }
                    if (!same) {
                        return "piece " + std::to_string(i) +
                               ": the emitter's radiance, area or corners are not the piece's";
                    }
                    if (static_cast<bool>(e.cover) != m.opacity.partial()) {
                        return "piece " + std::to_string(i) + ": the coverage of the emitter and of the event differ";
                    }
                }
            }
            if (!any_emission || list.empty()) {
                return "no piece of the cell emits: there is no source toward";
            }
            return "";
        }


        int EmitterSet::pick(Real x, Real* within) const {
            const std::size_t i = static_cast<std::size_t>(std::min<std::ptrdiff_t>(
                std::upper_bound(cumulative_.begin(), cumulative_.end(), x) - cumulative_.begin(),
                static_cast<std::ptrdiff_t>(list_.size()) - 1));
            const Real lo = i == 0 ? Real(0.0) : cumulative_[i - 1];
            *within = (x - lo) / (cumulative_[i] - lo);
            return static_cast<int>(i);
        }

        Real EmitterSet::seen_from(Vec3 x, std::array<Real, kExactMax>* light) const {
            Real all = 0.0;
            for (std::size_t k = 0; k < list_.size(); ++k) {
                (*light)[k] = channel_sum(list_[k].radiance) * triangle_solid_angle(list_[k].p, x);
                all += (*light)[k];
            }
            return all;
        }

        void EmitterSet::make_groups() {
            // The branches of the tree of at most as many emitters as can be asked one by one.
            std::vector<int> open{0}, cut;
            while (!open.empty()) {
                const int k = open.back();
                open.pop_back();
                const Node& n = nodes_[static_cast<std::size_t>(k)];
                if (n.count > static_cast<int>(kExactMax) && n.left >= 0) {
                    open.push_back(n.right);
                    open.push_back(n.left);
                } else {
                    cut.push_back(k);
                }
            }
            for (const int c : cut) {
                const Node& n = nodes_[static_cast<std::size_t>(c)];
                Group g;
                g.first = n.first;
                g.count = n.count;
                g.lo = n.lo;
                g.hi = n.hi;
                g.centre = Real(0.5) * (n.lo + n.hi);
                g.radius = Real(0.5) * length(n.hi - n.lo);
                g.least = std::numeric_limits<Real>::infinity();
                for (int t = g.first; t < g.first + g.count; ++t) {
                    const Emitter& e = list_[static_cast<std::size_t>(order_[static_cast<std::size_t>(t)])];
                    const Real radiance = channel_sum(e.radiance);
                    g.axis = g.axis + (radiance * e.area) * e.normal;
                    g.radiance += radiance;
                    g.power += radiance * e.area;
                    g.least = std::min(g.least, radiance);
                }
                const Real along = length(g.axis);
                if (along > 0.0) {
                    g.axis = (1.0 / along) * g.axis;
                    g.cos_cone = 1.0;
                    for (int t = g.first; t < g.first + g.count; ++t) {
                        const Emitter& e = list_[static_cast<std::size_t>(order_[static_cast<std::size_t>(t)])];
                        g.cos_cone = std::min(g.cos_cone, dot(g.axis, e.normal));
                    }
                    g.sin_cone = std::sqrt(std::max<Real>(0.0, 1.0 - g.cos_cone * g.cos_cone));
                }
                groups_.push_back(g);
            }
        }

        Real EmitterSet::squared_distance(const Group& g, Vec3 x) {
            return std::max(dot(x - g.centre, x - g.centre), g.radius * g.radius);
        }

        // Radiance x area over the squared distance, times the cosine at the emitters as large as any of them can have
        // it: the angle to the axis less the cone of the normals and the angle the sphere takes.
        Real EmitterSet::estimate(const Group& g, Vec3 x) {
            const Vec3 to = x - g.centre;
            const Real r2 = dot(to, to), wide2 = g.radius * g.radius;
            Real cosine = 1.0;
            if (r2 > wide2 && g.cos_cone > 0.0) {
                const Real r = std::sqrt(r2), sin_size = g.radius / r, cos_size = std::sqrt(1.0 - sin_size * sin_size);
                // The two cones together, then the angle to the axis less theirs.
                const Real cos_both = g.cos_cone * cos_size - g.sin_cone * sin_size,
                           sin_both = g.sin_cone * cos_size + g.cos_cone * sin_size;
                const Real cos_axis = std::clamp<Real>(dot(g.axis, to) / r, -1.0, 1.0);
                if (cos_axis < cos_both) {
                    const Real sin_axis = std::sqrt(std::max<Real>(0.0, 1.0 - cos_axis * cos_axis));
                    cosine = cos_axis * cos_both + sin_axis * sin_both;
                    // Not surely turned away while rounding could make it so.
                    if (cosine <= -64.0 * std::numeric_limits<Real>::epsilon()) {
                        return 0.0;
                    }
                    cosine = std::max<Real>(cosine, 64.0 * std::numeric_limits<Real>::epsilon());
                }
            }
            return g.power * cosine / squared_distance(g, x);
        }

        EmitterSet::Choice EmitterSet::choose(Vec3 x, Real number) const {
            Choice out;
            if (list_.size() > kGroupedMax) {
                out.emitter = static_cast<std::size_t>(pick(number, &out.within));
                out.density = share_[out.emitter];
                return out;
            }
            // One of `count` by their weights: the number goes on within it. The last that has a weight takes what
            // rounding leaves over.
            std::array<Real, kGroupsMost> weight;
            const auto draw = [&](std::size_t count, Real all) {
                Real left = number * all;
                std::size_t last = 0;
                for (std::size_t i = 0; i < count; ++i) {
                    if (weight[i] > 0.0) {
                        last = i;
                        if (left < weight[i]) {
                            break;
                        }
                        left -= weight[i];
                    }
                }
                number = std::clamp<Real>(left / weight[last], 0.0, 1.0);
                return last;
            };
            Real chance = 1.0;
            std::size_t first = 0, count = list_.size();
            if (!groups_.empty()) {
                Real all = 0.0;
                for (std::size_t g = 0; g < groups_.size(); ++g) {
                    weight[g] = estimate(groups_[g], x);
                    all += weight[g];
                }
                if (!(all > 0.0)) {
                    return out;
                }
                const std::size_t g = draw(groups_.size(), all);
                chance = weight[g] / all;
                first = static_cast<std::size_t>(groups_[g].first);
                count = static_cast<std::size_t>(groups_[g].count);
            }
            const auto member = [&](std::size_t i) {
                return groups_.empty() ? i : static_cast<std::size_t>(order_[first + i]);
            };
            Real all = 0.0;
            for (std::size_t i = 0; i < count; ++i) {
                const Emitter& e = list_[member(i)];
                weight[i] = channel_sum(e.radiance) * triangle_solid_angle(e.p, x);
                all += weight[i];
            }
            if (!(all > 0.0)) {
                return out;
            }
            const std::size_t i = draw(count, all);
            out.emitter = member(i);
            out.within = number;
            out.density = chance * (weight[i] / all);
            return out;
        }

        void EmitterSet::describe(Abilities* abilities) const {
            for (const Emitter& e : list_) {
                AnalyticEmitter a;
                a.vertices.assign(e.p.begin(), e.p.end());
                a.normal = e.normal;
                a.radiance = e.radiance;
                a.covered = static_cast<bool>(e.cover);
                abilities->emitters.push_back(std::move(a));
            }
        }

        // The mean of the coverage over the emitter: over the centroids of the triangle's SIDE^2 equal parts, exact
        // where it is one number and a quadrature where a texture holds it.
        static Real mean_cover(const Emitter& e) {
            constexpr int SIDE = 16;  // a structural count
            const auto at = [&](Real b, Real c) { return e.p[0] + b * (e.p[1] - e.p[0]) + c * (e.p[2] - e.p[0]); };
            const Real third = 1.0 / 3.0, part = 1.0 / static_cast<Real>(SIDE);
            Real sum = 0.0;
            for (int i = 0; i < SIDE; ++i) {
                for (int j = 0; i + j < SIDE; ++j) {
                    const Real b = static_cast<Real>(i), c = static_cast<Real>(j);
                    sum += e.cover(at(part * (b + third), part * (c + third)));
                    if (i + j + 1 < SIDE) {
                        sum += e.cover(at(part * (b + 2.0 * third), part * (c + 2.0 * third)));
                    }
                }
            }
            return part * part * sum;
        }

        Source EmitterSet::source(std::shared_ptr<const EmitterSet> self) const {
            Source s;
            const Real inf = std::numeric_limits<Real>::infinity();
            Vec3 lo{inf, inf, inf}, hi{-inf, -inf, -inf};
            Colour power{};
            for (const Emitter& e : list_) {
                for (const Vec3& p : e.p) {
                    lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                    hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
                }
                const Colour whole = (PI * e.area) * e.radiance;
                power = power + (e.cover ? mean_cover(e) * whole : whole);
            }
            s.bounds.box_lo = lo;
            s.bounds.box_hi = hi;
            s.bounds.cone_axis = {0.0, 0.0, 1.0};
            s.bounds.cone_cosine = -1.0;
            s.bounds.power = power;
            s.analytic_count = static_cast<int>(list_.size());
            s.emit = [self](int, int of, Vec2 u, Vec2 v) {
                Real within = 0.0;
                const int k = self->pick(u.x, &within);
                const Emitter& e = self->list_[static_cast<std::size_t>(k)];
                const Real share = (k == 0 ? self->cumulative_[0]
                                           : self->cumulative_[static_cast<std::size_t>(k)] -
                                                 self->cumulative_[static_cast<std::size_t>(k) - 1]);
                const Real su = std::sqrt(within), b1 = su * (1.0 - u.y), b2 = su * u.y;
                const Vec3 point = (1.0 - su) * e.pc.p[0] + b1 * e.pc.p[1] + b2 * e.pc.p[2];
                Line l;
                l.carries = Line::Carries::LIGHT;
                l.origin = point;
                l.direction = lambert_direction(e.pc.frame, e.back, v);
                l.weight = (PI * e.area / (static_cast<Real>(of) * share)) * e.radiance;
                if (e.cover) {
                    l.weight = e.cover(point) * l.weight;
                }
                if (e.pc.face >= 0) {
                    l.start = Line::Start::INSIDE;
                    l.face = e.pc.face;
                    l.st = (1.0 - su) * e.pc.st[0] + b1 * e.pc.st[1] + b2 * e.pc.st[2];
                } else {
                    l.start = Line::Start::LEAVE;
                    // The line that would arrive at the side it emits from: along the inward
                    // normal of that side.
                    l.handle = pack_surface(e.pc, e.piece, e.back, point, -1.0 * e.normal);
                }
                return l;
            };
            s.toward = [self](Vec3 x, Vec2 u) {
                SourceToward t;
                t.reachable = true;
                t.measure = DensityMeasure::SOLID_ANGLE;
                const Choice choice = self->choose(x, u.x);
                if (!(choice.density > 0.0)) {
                    return t;
                }
                const Emitter& e = self->list_[choice.emitter];
                Vec3 point{};
                Real omega = 0.0;
                if (!triangle_point_seen(e.p, x, {choice.within, u.y}, &point, &omega)) {
                    return t;
                }
                t.point = point;
                t.normal = e.normal;
                t.radiance = e.cover ? e.cover(point) * e.radiance : e.radiance;
                t.density = choice.density / omega;
                return t;
            };
            return s;
        }

    }  // namespace detail

}  // namespace bolt
