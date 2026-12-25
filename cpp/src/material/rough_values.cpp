// The metallic-roughness law toward many directions at once: the arithmetic of `rough_response`, on arrays, with all
// that does not depend on the direction taken before the loop and no branch in it.
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include "bolt/core/by_width.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/material/gltf.hpp"

namespace bolt {

    namespace {

        constexpr std::size_t BLOCK = 64;
        constexpr int NODES = 48;

        struct Block {
            std::array<Real, BLOCK> x, y, z, r, g, b;
            // The cosine against the law's normal; its place between two nodes of the tables, and A1 and A5 there.
            std::array<Real, BLOCK> cosine, part, a1, a5;
            std::array<int, BLOCK> node;
        };

        // What the loop reads: the two unit normals, the viewer, and the law with its constants drawn together.
        struct Constants {
            Vec3 n{}, plane{}, wo{};
            Real co = 0, a2 = 0, root_o = 0;
            // The Fresnel term as f0 + (1 - o.h)^5 f1, by channel; the multiple scattering before (1 - A1).
            Colour f0{}, f1{}, scattered{};
            // The diffuse base before (1 - E), and E's two colours.
            Colour base{}, layer_f0{}, layer_fms{};
            // The density's three terms: only whether their sum is above 0 is asked.
            Real specular = 0, scatter = 0, diffuse = 0;
            Real field = 0, reflection = 0, scale = 0;
            // A1 and A5 along the cosine, at the law's roughness.
            std::array<Real, NODES> a1{}, a5{};
        };

        BOLT_BY_WIDTH void nodes_of(Vec3 n, int count, Block& at) {
            const Real* const __restrict x = at.x.data(), * const __restrict y = at.y.data(), * const __restrict z = at.z.data();
            Real* const __restrict cosine = at.cosine.data(), * const __restrict part = at.part.data();
            int* const __restrict node = at.node.data();
            const Real nx = n.x, ny = n.y, nz = n.z;
#pragma omp simd
            for (int k = 0; k < count; ++k) {
                const Real ci = x[k] * nx + y[k] * ny + z[k] * nz;
                const Real up = ci > 0 ? ci : Real(0), s = (NODES - 1) * std::sqrt(up < 1 ? up : Real(1));
                const int whole = static_cast<int>(s), i = whole < NODES - 2 ? whole : NODES - 2;
                cosine[k] = ci;
                node[k] = i;
                part[k] = s - static_cast<Real>(i);
            }
        }
        // (By itself: a loop that reads a table by a number it has just made does not go eight at a time.)
        void albedos_of(const Constants& c, int count, Block& at) {
            for (int k = 0; k < count; ++k) {
                const auto n = static_cast<std::size_t>(k), i = static_cast<std::size_t>(at.node[n]);
                at.a1[n] = (1 - at.part[n]) * c.a1[i] + at.part[n] * c.a1[i + 1];
                at.a5[n] = (1 - at.part[n]) * c.a5[i] + at.part[n] * c.a5[i + 1];
            }
        }
        BOLT_BY_WIDTH void values_of(const Constants& given, int count, Block& at) {
            // (A copy of its own: nothing that is written can be one of its numbers.)
            const Constants c = given;
            const Real* const __restrict x = at.x.data(), * const __restrict y = at.y.data(), * const __restrict z = at.z.data();
            Real* const __restrict r = at.r.data(), * const __restrict g = at.g.data(), * const __restrict b = at.b.data();
            const Real *const __restrict cosine = at.cosine.data(), *const __restrict a1 = at.a1.data(),
                              *const __restrict a5 = at.a5.data();
#pragma omp simd
            for (int k = 0; k < count; ++k) {
                const Real ci = cosine[k];
                const Real over = x[k] * c.plane.x + y[k] * c.plane.y + z[k] * c.plane.z;
                // The half vector, D and V.
                const Real sx = c.wo.x + x[k], sy = c.wo.y + y[k], sz = c.wo.z + z[k];
                const Real one = 1 / std::sqrt(sx * sx + sy * sy + sz * sz);
                const Real hx = one * sx, hy = one * sy, hz = one * sz;
                const Real oh = c.wo.x * hx + c.wo.y * hy + c.wo.z * hz;
                const Real across = c.n.x * hx + c.n.y * hy + c.n.z * hz;
                const Real nh = across > 0 ? across : Real(0);
                const Real px = hx - nh * c.n.x, py = hy - nh * c.n.y, pz = hz - nh * c.n.z;
                const Real q = c.a2 * nh * nh + (px * px + py * py + pz * pz);
                const Real d = c.a2 / (PI * q * q);
                const Real v = Real(0.5) / (ci * c.root_o + c.co * std::sqrt(ci * ci * (1 - c.a2) + c.a2));
                const Real f = 1 - oh > 0 ? 1 - oh : Real(0), f5 = f * f * f * f * f;
                // The layer's albedos at the direction's cosine.
                const Real one1 = a1[k], one5 = a5[k];
                const Real left = 1 - one1;
                const Real density = c.specular * d + c.scatter * (left > 0 ? left : Real(0)) * ci + c.diffuse * ci;
                const Real shines = density > 0 ? c.reflection * (d * v) : Real(0),
                           again = density > 0 ? c.reflection * left : Real(0);
                const Real weight = ci > 0 ? (over > 0 ? c.scale * ci : Real(0)) : Real(0);
                const auto channel = [&](Real f0, Real f1, Real scattered, Real base, Real layer_f0, Real layer_fms) {
                    const Real e = (one1 - one5) * layer_f0 + one5 + left * layer_fms;
                    return c.field * base * (1 - e) + shines * (f0 + f5 * f1) + again * scattered;
                };
                // (Under the plane the numbers above may be none; the weight of 0 is taken as the value.)
                const Real red = channel(c.f0.x, c.f1.x, c.scattered.x, c.base.x, c.layer_f0.x, c.layer_fms.x);
                const Real green = channel(c.f0.y, c.f1.y, c.scattered.y, c.base.y, c.layer_f0.y, c.layer_fms.y);
                const Real blue = channel(c.f0.z, c.f1.z, c.scattered.z, c.base.z, c.layer_f0.z, c.layer_fms.z);
                r[k] = weight > 0 ? weight * red : Real(0);
                g[k] = weight > 0 ? weight * green : Real(0);
                b[k] = weight > 0 ? weight * blue : Real(0);
            }
        }

    }  // namespace

    void rough_values(const RoughPrepared& p, const RoughAsked& asked, Vec3 wo, std::span<const Vec3> directions,
                      std::span<Colour> values) {
        if (!p.above) {
            std::fill(values.begin(), values.end(), Colour{});
            return;
        }
        const RoughLayers& l = p.l;
        const RoughTableData tables = rough_table_data();
        if (tables.nodes != NODES) {
            throw std::logic_error("rough_values: the tables have another count of nodes");
        }
        const Colour white{1, 1, 1};
        Constants c;
        c.n = asked.normal;
        c.plane = asked.plane;
        c.wo = wo;
        c.co = p.co;
        c.a2 = l.a2;
        c.root_o = std::sqrt(p.co * p.co * (1 - l.a2) + l.a2);
        c.f0 = l.metallic * l.base + (1 - l.metallic) * l.f0_dielectric;
        c.f1 = l.metallic * (white - l.base) + (1 - l.metallic) * (white - l.f0_dielectric);
        c.scattered = (p.has_k ? p.one_minus_ao / p.pi_denominator : Real(0)) * p.ms_colour;
        const auto base = [&](int k) {
            return p.has_diffuse[k] ? p.diffuse_prefix[k] / p.diffuse_denominator[k] : Real(0);
        };
        c.base = {base(0), base(1), base(2)};
        c.layer_f0 = l.f0_dielectric;
        c.layer_fms = l.fms_dielectric;
        c.specular = p.specular_g1 / p.four_co;
        c.scatter = p.total > 0 ? p.share_scatter / (PI * p.total) : Real(0);
        c.diffuse = p.share_diffuse / PI;
        c.field = asked.field ? 1 : 0;
        c.reflection = asked.reflection ? 1 : 0;
        c.scale = asked.scale;
        const Real y = (NODES - 1) * std::sqrt(std::min(Real(1), std::max(Real(0), l.roughness)));
        const int j = std::min(NODES - 2, static_cast<int>(y));
        const Real fy = y - static_cast<Real>(j);
        for (int i = 0; i < NODES; ++i) {
            const int n = j * NODES + i;
            c.a1[static_cast<std::size_t>(i)] = (1 - fy) * tables.a1[n] + fy * tables.a1[n + NODES];
            c.a5[static_cast<std::size_t>(i)] = (1 - fy) * tables.a5[n] + fy * tables.a5[n + NODES];
        }
        Block at;
        for (std::size_t begin = 0; begin < directions.size(); begin += BLOCK) {
            const std::size_t count = std::min(BLOCK, directions.size() - begin);
            for (std::size_t k = 0; k < count; ++k) {
                at.x[k] = directions[begin + k].x;
                at.y[k] = directions[begin + k].y;
                at.z[k] = directions[begin + k].z;
            }
            nodes_of(c.n, static_cast<int>(count), at);
            albedos_of(c, static_cast<int>(count), at);
            values_of(c, static_cast<int>(count), at);
            for (std::size_t k = 0; k < count; ++k) {
                values[begin + k] = {at.r[k], at.g[k], at.b[k]};
            }
        }
    }

}  // namespace bolt
