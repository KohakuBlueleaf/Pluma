#include "shape_builder.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

#include "../../geometry/formula_matter.hpp"

namespace bolt::detail {

    // The medium's boxes: the cells of the lattice that hold FREE SPACE, found by a
    // regular sample of the region (4 points a lattice cell along each axis) whose
    // points inside a closed solid (opaque or transmitting: it displaces the medium) are left out, each box
    // with its volume (the sample's count of its points times the volume one stands for), centroid and the
    // disc that holds its samples (formula_matter.hpp: which points a solid holds).
    void ShapeBuilder::find_boxes(long& probes) {
        Vec3 spacing{};
        for (const auto& [key, samples] : sample_free_space(&spacing, probes)) {
            add_box(key, samples, spacing);
        }
        const std::size_t first_box = static_cast<std::size_t>(shape_.first_box);
        for (std::size_t q = first_box; q < shape_.patches.size(); ++q) {
            Patch& p = shape_.patches[q];
            p.neighbours.push_back(static_cast<int>(q));
            for (std::size_t r = first_box; r < shape_.patches.size(); ++r) {
                if (r != q && length(shape_.patches[r].centroid - p.centroid) < shape_.patches[r].radius + p.radius) {
                    p.neighbours.push_back(static_cast<int>(r));
                }
            }
        }
    }

    std::map<std::string, ShapeBuilder::BoxSamples> ShapeBuilder::sample_free_space(Vec3* spacing, long& probes) const {
        Vec3 lo = geometry_.faces[0].point(geometry_.faces[0].polygon[0]), hi = lo;
        for (const FaceGeometry& f : geometry_.faces) {
            for (const Vec2& st : f.polygon) {
                const Vec3 v = f.point(st);
                lo = {std::min(lo.x, v.x), std::min(lo.y, v.y), std::min(lo.z, v.z)};
                hi = {std::max(hi.x, v.x), std::max(hi.y, v.y), std::max(hi.z, v.z)};
            }
        }
        int grid = 1;
        for (const FaceGeometry& f : geometry_.faces) {
            grid = std::max({grid, f.grid.nu, f.grid.nv});
        }
        const int N = std::min(64, std::max(8, 4 * grid));
        const Vec3 h{(hi.x - lo.x) / N, (hi.y - lo.y) / N, (hi.z - lo.z) / N};
        // A closed solid (a mesh) displaces the region's medium, an opaque one and one
        // that transmits alike: the medium of the region is not inside it.
        const Matter matter(scene_, pieces_);
        std::map<std::string, BoxSamples> cells;
        const auto key_at = [&](Vec3 x) {
            std::string key;
            key.reserve(shape_.planes.size());
            for (const Plane3& pl : shape_.planes) {
                key.push_back(pl.value(x) >= 0.0 ? 1 : 0);
            }
            return key;
        };
        for (int a = 0; a < N; ++a) {
            for (int b = 0; b < N; ++b) {
                for (int c = 0; c < N; ++c) {
                    const Vec3 x{Real(lo.x + (a + 0.5) * h.x), Real(lo.y + (b + 0.5) * h.y),
                                 Real(lo.z + (c + 0.5) * h.z)};
                    bool inside = true;
                    for (const FaceGeometry& f : geometry_.faces) {
                        inside = inside && dot(f.normal(), x - f.origin) <= 0.0;
                    }
                    if (!inside || matter.holds(x)) {
                        continue;
                    }
                    BoxSamples& acc = cells[key_at(x)];
                    acc.count += 1;
                    acc.sum = acc.sum + x;
                    acc.points.push_back(x);
                }
            }
        }
        probes += matter.probes();
        *spacing = h;
        return cells;
    }

    void ShapeBuilder::add_box(const std::string& key, const BoxSamples& acc, Vec3 h) {
        const Real cell_volume = h.x * h.y * h.z;
        const Real half_diagonal = 0.5 * length(h);
        Patch box;
        box.box = true;
        box.side = 0;
        box.volume = static_cast<Real>(acc.count) * cell_volume;
        box.centroid = (1.0 / static_cast<Real>(acc.count)) * acc.sum;
        box.samples = acc.points;
        Vec3 box_lo = acc.points.front(), box_hi = box_lo;
        for (const Vec3& x : acc.points) {
            box_lo = {std::min(box_lo.x, x.x), std::min(box_lo.y, x.y), std::min(box_lo.z, x.z)};
            box_hi = {std::max(box_hi.x, x.x), std::max(box_hi.y, x.y), std::max(box_hi.z, x.z)};
        }
        box.extent =
            Vec3{Real(box_hi.x - box_lo.x + h.x), Real(box_hi.y - box_lo.y + h.y), Real(box_hi.z - box_lo.z + h.z)};
        Real far = 0.0;
        for (const Vec3& x : acc.points) {
            far = std::max(far, length(x - box.centroid));
        }
        box.radius = 1.5 * (far + half_diagonal);
        box.surface = -2;
        shape_.box_by_signs[key] = static_cast<int>(shape_.patches.size());
        shape_.box_signs.push_back(key);
        shape_.patches.push_back(std::move(box));
    }

}  // namespace bolt::detail
