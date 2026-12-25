#include "bolt/backend/read/front/lamps/mirrored_lamps.hpp"

#include <algorithm>
#include <cmath>

#include "bolt/backend/read/front/lamps/blockers.hpp"

namespace bolt::front {

    namespace {

        Vec3 reflected(Vec3 d, Vec3 n) {
            return d - (2 * dot(d, n)) * n;
        }

        Vec3 reflected(Vec3 x, const EvenFlat& mirror) {
            return x - (2 * dot(x - mirror.corners.front(), mirror.normal)) * mirror.normal;
        }

        // Twice the signed volume over a third of it: of a, b and p as seen from x; linear in each of them.
        Real volume(Vec3 x, Vec3 a, Vec3 b, Vec3 p) {
            return dot(cross(a - x, b - x), p - x);
        }

        // Leaves of a convex polygon what is in front of the plane, nothing where that has no area.
        void cut(std::vector<Vec3>* polygon, Vec3 point, Vec3 normal) {
            std::size_t ahead = 0;
            for (const Vec3 p : *polygon) {
                ahead += dot(normal, p - point) > 0 ? 1 : 0;
            }
            if (ahead == 0) {
                polygon->clear();
            } else if (ahead < polygon->size()) {
                *polygon = in_front(*polygon, point, normal);
                if (polygon->size() < 3) {
                    polygon->clear();
                }
            }
        }

        // The area of the triangle a, b, c.
        Real area(Vec3 a, Vec3 b, Vec3 c) {
            return Real(0.5) * length(cross(b - a, c - a));
        }

    }  // namespace

    MirroredLamps::MirroredLamps(const Carrier& carrier, std::span<const std::vector<EvenFlat>> flats) : flats_(flats) {
        for (int c = 0; c < carrier.count(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            if (!flats[static_cast<std::size_t>(c)].empty()) {
                lamps_.push_back(c);
            }
            if (!cell.abilities.has(Ability::FLAT_MIRRORS)) {
                continue;
            }
            std::vector<EvenFlat> faces;
            for (const FlatMirror& m : cell.abilities.mirrors) {
                pieces_.insert({c, m.key});
                std::vector<Vec3> corners(m.p.begin(), m.p.end());
                const Vec3 n = normalize(cross(m.p[1] - m.p[0], m.p[2] - m.p[0]));
                join(&faces, corners, n, m.reflectance);
                if (m.two_sided) {
                    std::reverse(corners.begin(), corners.end());
                    join(&faces, corners, -1.0 * n, m.reflectance);
                }
            }
            for (EvenFlat& face : faces) {
                Mirror mirror;
                mirror.cell = c;
                mirror.face = placed(std::move(face), cell.placement);
                for (const Vec3 p : mirror.face.corners) {
                    mirror.middle = mirror.middle + (Real(1) / static_cast<Real>(mirror.face.corners.size())) * p;
                }
                mirrors_.push_back(std::move(mirror));
            }
        }
    }

    bool MirroredLamps::may_bring(const Mirror& mirror, int lamp, std::span<const Vec3> corners, Vec3 normal,
                                  Real touch) const {
        const std::vector<Vec3>& edge = mirror.face.corners;
        // The corners behind the mirror, from where its lamps are seen themselves.
        std::vector<Vec3> from;
        for (const Vec3 c : corners) {
            from.push_back(reflected(c, mirror.face));
        }
        const Vec3 up = reflected(normal, mirror.face.normal);
        for (const EvenFlat& flat : flats_[static_cast<std::size_t>(lamp)]) {
            const Real wide = std::max(touch, Blockers::touch(flat.corners));
            const std::vector<Vec3> ahead = in_front(flat.corners, edge.front(), mirror.face.normal);
            if (std::none_of(ahead.begin(), ahead.end(), [&](Vec3 p) {
                    return dot(mirror.face.normal, p - edge.front()) > wide && dot(up, p - from.front()) > wide;
                })) {
                continue;
            }
            if (std::all_of(from.begin(), from.end(),
                            [&](Vec3 x) { return dot(flat.normal, x - flat.corners.front()) <= wide; })) {
                continue;
            }
            bool outside = false;
            for (std::size_t i = 0; i < edge.size() && !outside; ++i) {
                const Vec3 a = edge[i], b = edge[(i + 1) % edge.size()];
                outside = std::all_of(from.begin(), from.end(), [&](Vec3 x) {
                    const Real side = volume(x, a, b, mirror.middle) < 0 ? Real(-1) : Real(1);
                    const Real doubt = wide * length(cross(a - x, b - x));
                    return std::all_of(ahead.begin(), ahead.end(),
                                       [&](Vec3 p) { return side * volume(x, a, b, p) < -doubt; });
                });
            }
            if (!outside) {
                return true;
            }
        }
        return false;
    }

    std::vector<LampImage> MirroredLamps::of(std::span<const Vec3> corners, Vec3 normal,
                                             const std::vector<LampImage>* among) const {
        std::vector<LampImage> out;
        int last = -1;
        bool open = false;
        Real touch = 0;
        const auto take = [&](const LampImage& image) {
            const Mirror& mirror = mirrors_[static_cast<std::size_t>(image.mirror)];
            const std::vector<Vec3>& edge = mirror.face.corners;
            if (image.mirror != last) {
                last = image.mirror;
                touch = std::max(Blockers::touch(corners), Blockers::touch(edge));
                open = std::any_of(corners.begin(), corners.end(),
                                   [&](Vec3 c) { return dot(mirror.face.normal, c - edge.front()) > touch; }) &&
                       std::any_of(edge.begin(), edge.end(),
                                   [&](Vec3 p) { return dot(normal, p - corners.front()) > touch; });
            }
            if (open && may_bring(mirror, image.lamp, corners, normal, touch)) {
                out.push_back(image);
            }
        };
        if (among != nullptr) {
            std::for_each(among->begin(), among->end(), take);
            return out;
        }
        for (std::size_t m = 0; m < mirrors_.size(); ++m) {
            for (const int lamp : lamps_) {
                take({static_cast<int>(m), lamp});
            }
        }
        return out;
    }

    template <class Take> Vec3 MirroredLamps::seen(const LampImage& image, Vec3 x, const Take& take) const {
        const Mirror& mirror = mirrors_[static_cast<std::size_t>(image.mirror)];
        const std::vector<Vec3>& edge = mirror.face.corners;
        const Vec3 from = reflected(x, mirror.face);
        if (!(dot(mirror.face.normal, x - edge.front()) > 0)) {
            return from;
        }
        thread_local std::vector<Vec3> left;
        for (const EvenFlat& flat : flats_[static_cast<std::size_t>(image.lamp)]) {
            if (!(dot(flat.normal, from - flat.corners.front()) > 0)) {
                continue;
            }
            left.assign(flat.corners.begin(), flat.corners.end());
            cut(&left, edge.front(), mirror.face.normal);
            for (std::size_t i = 0; i < edge.size() && !left.empty(); ++i) {
                const Vec3 across = cross(edge[i] - from, edge[(i + 1) % edge.size()] - from);
                cut(&left, from, dot(across, mirror.middle - from) < 0 ? -1.0 * across : across);
            }
            if (!left.empty()) {
                take(std::span<const Vec3>(left), flat);
            }
        }
        return from;
    }

    Colour MirroredLamps::unshadowed(const LampImage& image, Vec3 x, Vec3 normal, Vec3 ground) const {
        const EvenFlat& mirror = mirrors_[static_cast<std::size_t>(image.mirror)].face;
        const Vec3 from = reflected(x, mirror), n = reflected(normal, mirror.normal),
                   own = reflected(ground, mirror.normal);
        Colour sum{};
        seen(image, x, [&](std::span<const Vec3> corners, const EvenFlat& flat) {
            sum = sum + std::max(dot(seen_moment(corners, from, n, own), n), Real(0)) * flat.radiance;
        });
        return mirror.radiance * sum;
    }

    MirroredLamps::Point MirroredLamps::point(const LampImage& image, Vec3 x, Vec2 u) const {
        const EvenFlat& mirror = mirrors_[static_cast<std::size_t>(image.mirror)].face;
        Point out;
        struct Part {
            Vec3 a, b, c;
            Real area;
            const EvenFlat* of;
        };
        thread_local std::vector<Part> parts;
        parts.clear();
        Real all = 0;
        out.from = seen(image, x, [&](std::span<const Vec3> corners, const EvenFlat& flat) {
            for (std::size_t i = 1; i + 1 < corners.size(); ++i) {
                const Part part{corners[0], corners[i], corners[i + 1], area(corners[0], corners[i], corners[i + 1]),
                                &flat};
                if (part.area > 0) {
                    parts.push_back(part);
                    all += part.area;
                }
            }
        });
        if (parts.empty()) {
            return out;
        }
        // One of the triangles by its area; what the number leaves inside it goes on.
        Real rest = u.x * all;
        std::size_t k = 0;
        while (k + 1 < parts.size() && !(rest < parts[k].area)) {
            rest -= parts[k++].area;
        }
        const Part& at = parts[k];
        const Real r = std::sqrt(std::min(rest / at.area, Real(1)));
        out.on_lamp = at.a + (r * (1 - u.y)) * (at.b - at.a) + (r * u.y) * (at.c - at.a);
        const Vec3 way = out.on_lamp - out.from;
        const Real along = dot(mirror.normal, way);
        if (!(along > 0)) {
            return out;
        }
        out.on_mirror = out.from + (dot(mirror.normal, mirror.corners.front() - out.from) / along) * way;
        out.normal = at.of->normal;
        out.radiance = at.of->radiance;
        out.per_area = all;
        return out;
    }

}  // namespace bolt::front
