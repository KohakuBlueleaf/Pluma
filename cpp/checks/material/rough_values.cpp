// Check: the metallic-roughness law toward many directions at once (rough_values) against the same law one direction at a
// time (rough_response): the diffuse base, the reflections and both, over a grid of roughness, metallic and the viewer's
// cosine, toward directions all round the sphere, with the plane of the face turned from the law's and without; and a
// count of directions that is no multiple of what the loop takes. The largest difference over the largest value of the
// case, against 8 epsilon / alpha: the half vector is rounded by an epsilon, and the lobe is alpha wide in it. Arguments: none.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

#include "bolt/core/frame.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "bolt/material/gltf.hpp"

using namespace bolt;

int main() {
    constexpr int DIRECTIONS = 1003;
    std::vector<Vec3> to;
    for (int k = 0; k < DIRECTIONS; ++k) {
        const Real z = 1 - 2 * (static_cast<Real>(k) + Real(0.5)) / DIRECTIONS, a = 2 * PI * keyed_uniform(7, 0, 0, static_cast<std::uint64_t>(k)), s = std::sqrt(1 - z * z);
        to.push_back({s * std::cos(a), s * std::sin(a), z});
    }
    const Vec3 up = normalize(Vec3{1, 2, 3});
    const auto [along, over] = across(up);
    const Frame side{along, over, up};
    const Vec3 turned = normalize(side.m + Real(0.2) * side.t1);
    Real worst = 0;
    long shining = 0;
    for (const Real roughness : {0.02, 0.1, 0.35, 0.7, 1.0}) {
        for (const Real metallic : {0.0, 0.4, 1.0}) {
            for (const Real cosine : {0.03, 0.4, 0.99}) {
                Material m;
                m.gltf = true;
                m.rho = {0.8, 0.3, 0.05};
                m.metallic = metallic;
                m.roughness = roughness;
                const Vec3 wo = cosine * side.m + std::sqrt(1 - cosine * cosine) * side.t2;
                const RoughPrepared law = rough_prepare(m, side, wo);
                for (const Vec3 plane : {side.m, turned}) {
                    for (int asked = 1; asked < 4; ++asked) {
                        const bool field = (asked & 1) != 0, reflection = (asked & 2) != 0;
                        std::vector<Colour> values(to.size());
                        rough_values(law, {side.m, plane, field, reflection, Real(0.7)}, wo, to, values);
                        Real most = 0, off = 0;
                        for (std::size_t k = 0; k < to.size(); ++k) {
                            const Real c = dot(to[k], side.m);
                            Colour one{};
                            if (c > 0 && dot(to[k], plane) > 0) {
                                const LawResponse r = rough_response(law, side, wo, to[k]);
                                one = Real(0.7) * c * ((field ? Real(1) : Real(0)) * r.diffuse + (reflection && r.pdf > 0 ? Real(1) : Real(0)) * r.reflected);
                            }
                            most = std::max({most, one.x, one.y, one.z});
                            const Colour d = values[k] - one;
                            off = std::max({off, std::abs(d.x), std::abs(d.y), std::abs(d.z)});
                            // (A number that is none is no rounding.)
                            off = off == off && d.x == d.x && d.y == d.y && d.z == d.z ? off : std::numeric_limits<Real>::infinity();
                        }
                        shining += most > 0 ? 1 : 0;
                        const Real rounding = 8 * std::numeric_limits<Real>::epsilon() / law.alpha;
                        worst = std::max(worst, (most > 0 ? off / most : off) / rounding);
                    }
                }
            }
        }
    }
    std::printf("the law toward %d directions at once and one by one, %ld cases with light: the largest difference is %.3f of 8 epsilon / alpha\n", DIRECTIONS, shining, double(worst));
    const bool good = worst <= 1 && shining > 200;
    std::printf("%s\n", good ? "all checks passed" : "CHECKS FAILED");
    return good ? 0 : 1;
}
