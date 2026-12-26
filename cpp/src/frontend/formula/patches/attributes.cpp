#include "../formula_patches.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>

#include "../geometry/formula_matter.hpp"
#include "bolt/frontend/formula/formula_constants.hpp"
#include "bolt/scene/base_colour.hpp"

namespace bolt::detail {

    namespace {

        // The mean of the base colour over the open surface of a patch, at points of the patch's own, even over the
        // area of its fragments, whatever lines come to it. A point that a solid stands on (a leg's foot in the
        // middle of a floor's patch) sends nothing and is left out; a patch without an open point has the mean of
        // all.
        template <class Covered>
        Colour own_albedo(const Scene& scene, const std::vector<Piece>& pieces, Vec3 world_origin,
                          const std::vector<Fragment>& fragments, const Patch& patch, const Covered& covered) {
            constexpr Real GOLDEN = 0.6180339887498949;
            using formula_constants::OWN_POINTS;
            const Real each = patch.area / static_cast<Real>(OWN_POINTS);
            // The sums are of what differs from the first point's colour: a patch of one colour has it to the bit.
            Colour first{}, open{}, all{};
            int k = 0, opens = 0;
            Real before = 0.0;
            for (const int fi : patch.fragments) {
                const Fragment& f = fragments[static_cast<std::size_t>(fi)];
                const Piece& piece = pieces[static_cast<std::size_t>(f.piece)];
                const std::array<Vec3, 3>& triangle = scene.triangles[static_cast<std::size_t>(piece.triangle)].p;
                for (std::size_t j = 1; j + 1 < f.poly.size(); ++j) {
                    const Real part = 0.5 * length(cross(f.poly[j] - f.poly[0], f.poly[j + 1] - f.poly[0]));
                    for (; k < OWN_POINTS && (k + 0.5) * each < before + part; ++k) {
                        const Real u = std::max<Real>(0.0, ((k + 0.5) * each - before) / part), v = 0.5 + k * GOLDEN;
                        const Vec3 x = triangle_map(f.poly[0], f.poly[j], f.poly[j + 1], u, v - std::floor(v));
                        const Colour c = base_colour(scene, piece.triangle, barycentric(triangle, x + world_origin));
                        first = k == 0 ? c : first;
                        all = all + (c - first);
                        if (!covered(x, piece)) {
                            open = open + (c - first);
                            ++opens;
                        }
                    }
                    before += part;
                }
            }
            return first + (opens > 0 ? (1.0 / opens) * open : k > 0 ? (1.0 / k) * all : Colour{});
        }

    }  // namespace

    void PatchSet::find_attributes(const Scene& scene, const std::vector<Piece>& pieces, Vec3 world_origin) {
        std::optional<Matter> matter;  // made where a texture asks which points are open
        for (int q = 0; q < shape_->first_box; ++q) {
            Patch& p = patches_[static_cast<std::size_t>(q)];
            p.uniform = true;
            for (const int fi : p.fragments) {
                const Piece& pc =
                    pieces[static_cast<std::size_t>(shape_->fragments[static_cast<std::size_t>(fi)].piece)];
                const Material& m = scene.materials[static_cast<std::size_t>(pc.material)];
                p.uniform =
                    p.uniform && uniform_surface(scene, m, scene.triangles[static_cast<std::size_t>(pc.triangle)]);
            }
            p.material =
                pieces[static_cast<std::size_t>(shape_->fragments[static_cast<std::size_t>(p.fragments.front())].piece)]
                    .material;
            const Material& mat = scene.materials[static_cast<std::size_t>(p.material)];
            p.rho = mat.rho;
            if (p.uniform && mat.base_texture >= 0) {
                if (!matter) {
                    matter.emplace(scene, pieces);
                }
                // Where nothing that stands on the patch ends within it, all of it is open or none, and the mean is
                // that of all its points.
                const Real gap = formula_constants::COVER_GAP * std::sqrt(p.area);
                Vec3 lo = shape_->fragments[static_cast<std::size_t>(p.fragments.front())].poly[0], hi = lo;
                for (const int fi : p.fragments) {
                    for (const Vec3& v : shape_->fragments[static_cast<std::size_t>(fi)].poly) {
                        lo = {std::min(lo.x, v.x), std::min(lo.y, v.y), std::min(lo.z, v.z)};
                        hi = {std::max(hi.x, v.x), std::max(hi.y, v.y), std::max(hi.z, v.z)};
                    }
                }
                const Vec3 aside{gap, gap, gap};
                const int of = shape_->fragments[static_cast<std::size_t>(p.fragments.front())].piece;
                const bool parted = matter->ends_within(lo - aside, hi + aside, of);
                p.rho = own_albedo(scene, pieces, world_origin, shape_->fragments, p, [&](Vec3 x, const Piece& piece) {
                    return parted && matter->covers(x, static_cast<Real>(p.side) * piece.frame.m, piece.plane, gap);
                });
            }
            // The back emits where the triangle is two-sided and the back is this cell's: the condition of the
            // emitters' lines (region_emitters.cpp).
            const Piece& piece = pieces[static_cast<std::size_t>(
                shape_->fragments[static_cast<std::size_t>(p.fragments.front())].piece)];
            const bool back = piece.two_sided && !piece.back_across &&
                              scene.triangles[static_cast<std::size_t>(piece.triangle)].two_sided;
            const bool emits = p.side > 0 || back;
            p.emitted = emits ? mat.emitted : Colour{};
            p.branch = has_branch(mat);
            p.diffuse_average = !p.uniform && !mat.mirror && !mat.gltf && !(mat.transmission > 0) &&
                                !mat.opacity.partial() && !mat.coat.present() && !mat.normal.present() &&
                                mat.base_texture < 0 && p.emitted.x == 0 && p.emitted.y == 0 && p.emitted.z == 0;
        }
        shape_probes_ += matter ? matter->probes() : 0;
    }

    // The MEASURES (Patch::measure) are the AREAS, the tables' basis (the patches' indicator
    // functions: the unknown of a patch is its mean). Only a set made `by_weights` (the
    // comparison value of `FormulaCounts::deposit`, a SECOND basis, the weights' functions
    // against the tables' indicators) has the measures below: the unknown of a uniform patch
    // is the phi-weighted mean of the light, and the weight the deposit gives it from a point x of patch q is
    // phi_p(x) = the row reconstruction's weight over the uniform patches of q's support,
    // normalised; so its measure is m_p = the integral over the surface of phi_p, by a
    // lattice of a x a points of the area-preserving map on every triangle of a fan of
    // every fragment (a = K, the cell's own count), the weights the points' share of the
    // area. The sum of the measures is the area (phi sums to one at every point).
    // (The arrival is recorded as incident light where it is laid: no albedo is divided.)
    void PatchSet::find_measures(bool by_weights) {
        for (Patch& p : patches_) {
            p.measure = p.area;
        }
        if (!by_weights) {
            return;
        }
        std::vector<Real> mass(patches_.size(), 0.0);
        std::vector<std::pair<int, Real>> support;
        const int a = std::max(1, K_);
        for (int q = 0; q < shape_->first_box; ++q) {
            const Patch& P = patches_[static_cast<std::size_t>(q)];
            if (!P.uniform) {
                continue;
            }
            for (const int fi : P.fragments) {
                const Fragment& f = shape_->fragments[static_cast<std::size_t>(fi)];
                for (std::size_t i = 1; i + 1 < f.poly.size(); ++i) {
                    const Real at = 0.5 * length(cross(f.poly[i] - f.poly[0], f.poly[i + 1] - f.poly[0]));
                    const Real each = at / static_cast<Real>(a * a);
                    for (int v = 0; v < a; ++v) {
                        for (int u = 0; u < a; ++u) {
                            const Vec3 x =
                                triangle_map(f.poly[0], f.poly[i], f.poly[i + 1], (u + 0.5) / a, (v + 0.5) / a);
                            row_reconstruction(q, x, &support);
                            Real held = 0.0;
                            for (const auto& [r, w] : support) {
                                held += patches_[static_cast<std::size_t>(r)].uniform ? w : Real(0.0);
                            }
                            if (!(held > 0.0)) {
                                mass[static_cast<std::size_t>(q)] += each;
                                continue;
                            }
                            for (const auto& [r, w] : support) {
                                if (patches_[static_cast<std::size_t>(r)].uniform) {
                                    const Real share = each * w / held;
                                    mass[static_cast<std::size_t>(r)] += share;
                                }
                            }
                        }
                    }
                }
            }
        }
        for (int q = 0; q < shape_->first_box; ++q) {
            Patch& P = patches_[static_cast<std::size_t>(q)];
            if (P.uniform && mass[static_cast<std::size_t>(q)] > 0.0) {
                P.measure = mass[static_cast<std::size_t>(q)];
            }
        }
    }

}  // namespace bolt::detail
