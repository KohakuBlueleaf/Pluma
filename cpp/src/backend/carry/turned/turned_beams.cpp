#include "bolt/backend/carry/turned/turned_beams.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "bolt/core/numerics.hpp"

namespace bolt {

    namespace {

        // A box over which no more beams end is not cut, nor one that holds more than the share SAME of what the box
        // held of which it was cut out by three cuts, one across each axis.
        constexpr std::size_t FEW = 8;
        constexpr Real SAME = 0.6;
        // The beams of a half that is worth a task of its own.
        constexpr std::size_t TASK = 256;

        Vec3 least(Vec3 a, Vec3 b) {
            return {std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)};
        }
        Vec3 most(Vec3 a, Vec3 b) {
            return {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)};
        }

        // The light at the share `at` of a side over the mean of the side: even in the middle, falling to nothing at
        // both ends, as the light of a tile of one width is that a part `fall` times as wide moves about.
        Real falling(Real at, Real fall) {
            if (!(fall > 0)) {
                return 1;
            }
            const Real whole = 1 + fall, from_end = whole * std::min(at, 1 - at);
            return whole * std::clamp<Real>(from_end / fall, 0, std::min<Real>(1, 1 / fall));
        }

        // The direction at x of a beam whose corners agree with their neighbours': by the place of x between them.
        Vec3 along_at(const TurnedBeam& b, Vec3 x, Vec3 n) {
            const Vec3 e = b.at[1] - b.at[0], f = b.at[3] - b.at[0], g = (b.at[2] - b.at[3]) - e;
            Real s = 0.5, t = 0.5;
            // Two steps toward the place: the first is exact for a parallelogram.
            for (int k = 0; k < 2; ++k) {
                const Vec3 left = x - (b.at[0] + s * e + t * f + (s * t) * g);
                const Vec3 by_s = e + t * g, by_t = f + s * g;
                const Real det = dot(n, cross(by_s, by_t));
                if (det == 0) {
                    break;
                }
                s = std::clamp<Real>(s + dot(n, cross(left, by_t)) / det, 0, 1);
                t = std::clamp<Real>(t + dot(n, cross(by_s, left)) / det, 0, 1);
            }
            return normalize(((1 - s) * (1 - t)) * b.along[0] + (s * (1 - t)) * b.along[1] + (s * t) * b.along[2] +
                             ((1 - s) * t) * b.along[3]);
        }

    }  // namespace

    TurnedBeams::Shape TurnedBeams::shape_of(const TurnedBeam& b) {
        Shape out;
        out.area = Real(0.5) * cross(b.at[2] - b.at[0], b.at[3] - b.at[1]);
        out.normal = normalize(out.area);
        out.origin = Real(0.25) * (b.at[0] + b.at[1] + b.at[2] + b.at[3]);
        const Vec3 along = normalize(b.along[0] + b.along[1] + b.along[2] + b.along[3]);
        const Real across = std::abs(dot(out.area, along));
        out.middle = {Real(-1) * along, across > 0 ? (1 / across) * b.flux : Colour{}, b.goes_on};
        out.fall = b.fall;
        // The way round the corners says which side of a wall is within.
        const Real in = dot(out.area, along) > 0 ? Real(-1) : Real(1);
        Real extent = 0, turns = 0, far = 0;
        for (std::size_t c = 0; c < 4; ++c) {
            const std::size_t d = (c + 1) % 4;
            const Vec3 n = dot(b.normal[c], out.normal) < 0 ? Real(-1) * b.normal[c] : b.normal[c];
            extent = std::max(extent, length(b.at[c] - b.at[0]));
            far = std::max(far, length(b.at[c]));
            turns = std::max(turns, length(n - out.normal));
            const Vec3 wall = cross(b.at[d] - b.at[c], b.along[c] + b.along[d]);
            out.wall[c] = in * wall;
            out.radius = std::max(out.radius, length(b.at[c] - out.origin));
            out.at[c] = dot(out.wall[c], b.at[c] - out.origin);
        }
        // A surface that turns by an angle over a width leaves its plane by less than their product; the rest is the
        // rounding of the points.
        out.bend = extent * std::max(turns, b.alone ? numerics().unfound_flat : Real(0)) +
                   numerics().unfound_same_place * (extent + far);
        out.radius += out.bend;
        return out;
    }

    TurnedBeams::Covers TurnedBeams::covers(const Shape& shape, const Box& box) {
        const Vec3 middle = Real(0.5) * (box.lo + box.hi) - shape.origin, half = Real(0.5) * (box.hi - box.lo);
        const auto reach = [&](Vec3 n) {
            return std::abs(n.x) * half.x + std::abs(n.y) * half.y + std::abs(n.z) * half.z;
        };
        const Vec3 off{std::max(std::abs(middle.x) - half.x, Real(0)), std::max(std::abs(middle.y) - half.y, Real(0)),
                       std::max(std::abs(middle.z) - half.z, Real(0))};
        if (dot(off, off) > shape.radius * shape.radius) {
            return Covers::NONE;
        }
        bool all = true;
        for (std::size_t c = 0; c < 4; ++c) {
            const Real at = dot(shape.wall[c], middle), by = reach(shape.wall[c]);
            if (at + by < shape.at[c]) {
                return Covers::NONE;
            }
            all = all && at - by >= shape.at[c];
        }
        if (std::abs(dot(shape.normal, middle)) > shape.bend + reach(shape.normal)) {
            return Covers::NONE;
        }
        return all ? Covers::ALL : Covers::SOME;
    }

    TurnedBeams::TurnedBeams(int cells, std::vector<TurnedBeam> beams)
        : beams_(std::move(beams)), index_(static_cast<std::size_t>(cells)), boxes_(static_cast<std::size_t>(cells)) {
        std::vector<std::vector<int>> by_cell(static_cast<std::size_t>(cells));
        for (std::size_t k = 0; k < beams_.size(); ++k) {
            const TurnedBeam& b = beams_[k];
            shapes_.push_back(shape_of(b));
            const auto c = static_cast<std::size_t>(b.cell);
            Box& box = boxes_[c];
            box = by_cell[c].empty() ? Box{b.at[0], b.at[0]} : box;
            const Real by = shapes_.back().bend;
            for (const Vec3& p : b.at) {
                box = {least(box.lo, p - Vec3{by, by, by}), most(box.hi, p + Vec3{by, by, by})};
            }
            by_cell[c].push_back(static_cast<int>(k));
        }
#pragma omp parallel
#pragma omp single
        for (std::size_t c = 0; c < by_cell.size(); ++c) {
            if (!by_cell[c].empty()) {
#pragma omp task shared(by_cell)
                index_[c] = build(boxes_[c], by_cell[c], {});
            }
        }
    }

    TurnedBeams::Index TurnedBeams::build(const Box& box, const std::vector<int>& beams, Above above) const {
        Index out;
        out.nodes.push_back({});
        const std::size_t edges = static_cast<std::size_t>(std::count_if(beams.begin(), beams.end(), [&](int k) {
            return covers(shapes_[static_cast<std::size_t>(k)], box) == Covers::SOME;
        }));
        const bool same = above.back() > 0 && static_cast<Real>(beams.size()) > SAME * static_cast<Real>(above.back());
        if (edges <= FEW || same) {
            out.nodes[0].count = beams.size();
            out.named = beams;
            return out;
        }
        // Cut where as many of their middles, as far as the box goes, lie to either side, across the axis they lie
        // widest apart on: most beams stand close together, and a few reach far.
        std::array<std::vector<Real>, 3> middles;
        int axis = 0;
        Real widest = 0;
        for (int a = 0; a < 3; ++a) {
            std::vector<Real>& at = middles[static_cast<std::size_t>(a)];
            for (const int k : beams) {
                at.push_back(std::clamp(shapes_[static_cast<std::size_t>(k)].origin[a], box.lo[a], box.hi[a]));
            }
            const auto tenth = static_cast<std::ptrdiff_t>(at.size() / 10);
            std::nth_element(at.begin(), at.begin() + tenth, at.end());
            const Real low = at[static_cast<std::size_t>(tenth)];
            std::nth_element(at.begin(), at.end() - 1 - tenth, at.end());
            const Real apart = *(at.end() - 1 - tenth) - low;
            if (apart > widest) {
                widest = apart;
                axis = a;
            }
        }
        std::vector<Real>& at = middles[static_cast<std::size_t>(axis)];
        std::nth_element(at.begin(), at.begin() + static_cast<std::ptrdiff_t>(at.size() / 2), at.end());
        const Real cut = at[at.size() / 2];
        std::array<Box, 2> halves{box, box};
        (axis == 0 ? halves[0].hi.x : axis == 1 ? halves[0].hi.y : halves[0].hi.z) = cut;
        (axis == 0 ? halves[1].lo.x : axis == 1 ? halves[1].lo.y : halves[1].lo.z) = cut;
        std::array<std::vector<int>, 2> in;
        for (std::size_t h = 0; h < 2; ++h) {
            for (const int k : beams) {
                if (covers(shapes_[static_cast<std::size_t>(k)], halves[h]) != Covers::NONE) {
                    in[h].push_back(k);
                }
            }
        }
        std::copy_backward(above.begin(), above.end() - 1, above.end());
        above.front() = beams.size();
        out.nodes[0].axis = axis;
        out.nodes[0].cut = cut;
        std::array<Index, 2> of;
#pragma omp task shared(of, halves, in) if (beams.size() > TASK)
        of[0] = build(halves[0], in[0], above);
        of[1] = build(halves[1], in[1], above);
#pragma omp taskwait
        out.nodes[0].other = static_cast<int>(of[0].nodes.size()) + 1;
        for (Index& half : of) {
            for (Node& n : half.nodes) {
                n.first += out.named.size();
                out.nodes.push_back(n);
            }
            out.named.insert(out.named.end(), half.named.begin(), half.named.end());
        }
        return out;
    }

    void TurnedBeams::at(int cell, Vec3 x, Vec3 normal, bool matt, std::vector<Light>* out) const {
        const auto c = static_cast<std::size_t>(cell);
        if (index_.empty() || index_[c].nodes.empty()) {
            return;
        }
        const Box& box = boxes_[c];
        if (x.x < box.lo.x || x.y < box.lo.y || x.z < box.lo.z || x.x > box.hi.x || x.y > box.hi.y || x.z > box.hi.z) {
            return;
        }
        const Index& index = index_[c];
        const Node* node = index.nodes.data();
        while (node->axis >= 0) {
            node += x[node->axis] < node->cut ? 1 : node->other;
        }
        at(std::span(index.named).subspan(node->first, node->count), x, normal, matt, out);
    }

    std::optional<std::vector<int>> TurnedBeams::over(int cell, const Rectangle& on, long places) const {
        const auto c = static_cast<std::size_t>(cell);
        if (index_.empty() || index_[c].nodes.empty()) {
            return std::vector<int>{};
        }
        // (The rounding of the places that it was drawn round.)
        const Real touch = numerics().unfound_same_place * length(on.middle);
        const auto reach = [&](Vec3 n) {
            return std::abs(dot(n, on.along)) + std::abs(dot(n, on.across)) + touch * length(n);
        };
        const Vec3 half{reach({1, 0, 0}), reach({0, 1, 0}), reach({0, 0, 1})};
        const Index& index = index_[c];
        // The leaves it lies in, and how many beams they name together.
        std::vector<const Node*> leaves;
        std::size_t named = 0;
        std::vector<std::size_t> open{0};
        while (!open.empty()) {
            const std::size_t at = open.back();
            open.pop_back();
            const Node& node = index.nodes[at];
            if (node.axis < 0) {
                leaves.push_back(&node);
                named += node.count;
                if (leaves.size() >= static_cast<std::size_t>(places)) {
                    return std::nullopt;
                }
                continue;
            }
            if (on.middle[node.axis] - half[node.axis] < node.cut) {
                open.push_back(at + 1);
            }
            if (on.middle[node.axis] + half[node.axis] >= node.cut) {
                open.push_back(at + static_cast<std::size_t>(node.other));
            }
        }
        std::vector<int> out;
        for (const Node* leaf : leaves) {
            for (std::size_t k = leaf->first; k < leaf->first + leaf->count; ++k) {
                const Shape& shape = shapes_[static_cast<std::size_t>(index.named[k])];
                const Vec3 from = on.middle - shape.origin;
                bool may = std::abs(dot(shape.normal, on.normal)) > std::sqrt(Real(0.5)) &&
                           std::abs(dot(shape.normal, from)) <= shape.bend + reach(shape.normal);
                for (std::size_t w = 0; may && w < 4; ++w) {
                    may = dot(shape.wall[w], from) + reach(shape.wall[w]) >= shape.at[w];
                }
                if (may) {
                    out.push_back(index.named[k]);
                }
            }
        }
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        if (out.size() * leaves.size() >= named && !out.empty()) {
            return std::nullopt;  // (as many as a leaf names)
        }
        return out;
    }

    void TurnedBeams::at(std::span<const int> among, Vec3 x, Vec3 normal, bool matt, std::vector<Light>* out) const {
        for (const int number : among) {
            const auto beam = static_cast<std::size_t>(number);
            const Shape& shape = shapes_[beam];
            const Vec3 from = x - shape.origin;
            bool over = dot(from, from) <= shape.radius * shape.radius;
            std::array<Real, 4> within{};
            for (std::size_t w = 0; over && w < 4; ++w) {
                within[w] = dot(shape.wall[w], from) - shape.at[w];
                over = within[w] >= 0;
            }
            if (!over || !(std::abs(dot(shape.normal, normal)) > std::sqrt(Real(0.5))) ||
                std::abs(dot(shape.normal, from)) > shape.bend) {
                continue;  // beside it, or on another surface
            }
            if (shape.fall.x > 0 || shape.fall.y > 0) {
                // (Its light comes by one direction.)
                const Real light = falling(within[3] / (within[3] + within[1]), shape.fall.x) *
                                   falling(within[0] / (within[0] + within[2]), shape.fall.y);
                if (light > 0) {
                    out->push_back({shape.middle.toward, light * shape.middle.irradiance, shape.middle.goes_on});
                }
                continue;
            }
            if (matt) {
                out->push_back(shape.middle);
                continue;
            }
            const Vec3 along = along_at(beams_[beam], x, shape.normal);
            const Real across = std::abs(dot(shape.area, along));
            if (across > 0) {
                out->push_back({Real(-1) * along, (1 / across) * beams_[beam].flux, beams_[beam].goes_on});
            }
        }
    }

}  // namespace bolt
