#include "region_id.hpp"

#include <algorithm>
#include <array>
#include <cstring>
#include <map>

#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/geometry/polygon.hpp"

namespace bolt::detail {

    namespace {

        std::uint64_t bits(Real r) {
            std::uint64_t w = 0;
            std::memcpy(&w, &r, sizeof(Real));
            return w;
        }

        class Numbers {
        public:
            RegionId id{mix64(0x7472692d6b696e64ULL), mix64(0x666f726d2d747269ULL), {}};

            void word(std::uint64_t w) {
                id.content = mix64(id.content ^ w);
                id.form = mix64(id.form ^ w);
            }
            void number(Real r) { word(bits(r)); }
            void number(Vec3 v) {
                number(v.x);
                number(v.y);
                number(v.z);
            }
            // A length of the own frame, which a move of the region leaves equal to rounding only.
            void length(Real r) {
                id.content = mix64(id.content ^ bits(r));
                id.lengths.push_back(r);
            }
            void length(Vec3 v) {
                length(v.x);
                length(v.y);
                length(v.z);
            }
        };

        // The pairs of pieces in one plane that face opposite ways and overlap, each with the side of the first that
        // the second lies on (-1, 0, 1). Their distance is below what makes two planes, and can be below what a move
        // rounds; which is in front decides the light all the same.
        std::vector<std::array<int, 3>> faces_against(const std::vector<Piece>& pieces) {
            std::map<int, std::vector<int>> by_plane;
            for (std::size_t i = 0; i < pieces.size(); ++i) {
                by_plane[pieces[i].plane].push_back(static_cast<int>(i));
            }
            std::vector<std::array<int, 3>> out;
            for (const auto& [plane, members] : by_plane) {
                for (std::size_t a = 0; a < members.size(); ++a) {
                    const Piece& p = pieces[static_cast<std::size_t>(members[a])];
                    Polygon mine;
                    const auto flat = [&](const Piece& q) {
                        Polygon t;
                        for (const Vec3& v : q.p) {
                            t.push_back({dot(v - p.p[0], p.frame.t1), dot(v - p.p[0], p.frame.t2)});
                        }
                        return counter_clockwise(t);
                    };
                    for (std::size_t b = a + 1; b < members.size(); ++b) {
                        const Piece& q = pieces[static_cast<std::size_t>(members[b])];
                        if (dot(p.frame.m, q.frame.m) >= 0) {
                            continue;
                        }
                        mine = mine.empty() ? flat(p) : mine;
                        const Polygon theirs = flat(q);
                        const Real least = std::min(area(mine), area(theirs));
                        if (!(area(intersect_convex(mine, theirs)) > numerics().surface_twice_overlap * least)) {
                            continue;
                        }
                        const Real off = dot(p.frame.m, q.p[0] - p.p[0]) + dot(p.frame.m, q.p[1] - p.p[0]) +
                                         dot(p.frame.m, q.p[2] - p.p[0]);
                        out.push_back({members[a], members[b], off > 0 ? 1 : off < 0 ? -1 : 0});
                    }
                }
            }
            return out;
        }

    }  // namespace

    RegionId region_id(const Scene& scene, const RegionContent& content, const std::optional<MediumLaw>& medium,
                       const std::vector<std::vector<BodySection>>& bodies,
                       const std::vector<std::uint64_t>& texture_numbers) {
        Numbers of;
        const auto texture = [&](int t) { of.word(t < 0 ? 0 : texture_numbers.at(static_cast<std::size_t>(t))); };
        const auto material = [&](int number) {
            // (Each named: a number that is added to a material does not compile until it is said here.)
            const auto& [rho, emitted, mirror, base_texture, gltf, metallic, roughness, transmission, ior, attenuation,
                         opacity, coat, normal] = scene.materials[static_cast<std::size_t>(number)];
            const auto& [mode, cutoff, factor, alpha_texture] = opacity;
            const auto& [coat_factor, coat_roughness, coat_texture, coat_roughness_texture] = coat;
            const auto& [normal_texture, scale] = normal;
            // (Two materials of equal numbers stay apart: what they share is missed, nothing is wrong.)
            of.word(static_cast<std::uint64_t>(number));
            for (const Vec3 v : {rho, emitted, attenuation}) {
                of.number(v);
            }
            of.word((mirror ? 1 : 0) | (gltf ? 2 : 0) | (static_cast<std::uint64_t>(mode) << 2));
            for (const Real r :
                 {metallic, roughness, transmission, ior, cutoff, factor, coat_factor, coat_roughness, scale}) {
                of.number(r);
            }
            for (const int t : {base_texture, alpha_texture, coat_texture, coat_roughness_texture, normal_texture}) {
                texture(t);
            }
        };
        std::map<int, std::uint64_t> planes;  // which pieces lie in one plane, by the first of each
        for (const Piece& pc : content.pieces()) {
            for (const Vec3& p : pc.p) {
                of.length(p);
            }
            of.word(static_cast<std::uint64_t>(pc.face + 1));
            of.word((pc.two_sided ? 1 : 0) | (pc.back_across ? 2 : 0));
            material(pc.material);
            of.word(static_cast<std::uint64_t>(pc.mesh + 1));
            of.word(planes.emplace(pc.plane, planes.size()).first->second);
            if (pc.triangle >= 0) {
                // What the piece takes from its parent triangle: where it lies in it (a texture of any kind, the
                // corners' normals and tangents are interpolated there).
                const Triangle& t = scene.triangles[static_cast<std::size_t>(pc.triangle)];
                of.word(t.two_sided ? 1 : 0);
                for (int k = 0; k < 3; ++k) {
                    const std::size_t c = static_cast<std::size_t>(k);
                    of.length(t.p[c] - content.origin());
                    of.number(t.uv[c].x);
                    of.number(t.uv[c].y);
                    of.number(t.normal[c]);
                    of.number(t.tangent[c]);
                    of.number(t.tangent_w[c]);
                }
            }
        }
        for (const std::array<int, 3>& pair : faces_against(content.pieces())) {
            for (const int i : pair) {
                of.word(static_cast<std::uint64_t>(i + 1));
            }
        }
        if (medium) {
            for (const Real r : {medium->sigma, medium->g}) {
                of.number(r);
            }
            of.number(medium->albedo);
            of.number(medium->emitted);
            of.word(medium->sharp ? 1 : 0);
        }
        for (std::size_t f = 0; f < bodies.size(); ++f) {
            const FaceGeometry& face = content.geometry().faces[f];
            const Real size = std::max(length(face.eu), length(face.ev));
            of.word(bodies[f].size());
            for (const BodySection& b : bodies[f]) {
                material(b.material);
                Vec2 lo{1, 1}, hi{0, 0};
                for (const Polygon& p : b.section) {
                    Vec2 a, z;
                    bounds(p, a, z);
                    lo = {std::min(lo.x, a.x), std::min(lo.y, a.y)};
                    hi = {std::max(hi.x, z.x), std::max(hi.y, z.y)};
                }
                for (const Real r : {area(b.section), lo.x, lo.y, hi.x, hi.y}) {
                    of.length(size * r);
                }
            }
        }
        // (0 says that a cell is its own.)
        of.id.content += of.id.content == 0 ? 1 : 0;
        of.id.form += of.id.form == 0 ? 1 : 0;
        return std::move(of.id);
    }

}  // namespace bolt::detail
