// The lamps seen in perfect flat mirrors: an event asks for the image of one as for a lamp
// (docs/implementation/readers.md 7.1, "A lamp in a flat mirror is one more lamp"). Everything is in the world's frame.
#pragma once

#include <cstdint>
#include <set>
#include <span>
#include <utility>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/front/lamps/even_lamp.hpp"

namespace bolt::front {

    // The lamp of a cell in a mirror of MirroredLamps.
    struct LampImage {
        int mirror = -1, lamp = -1;
    };

    class MirroredLamps {
    public:
        // `flats`: by cell the polygons of its lamp, none where it has no lamp or not one of such polygons alone. Must
        // outlive it.
        MirroredLamps(const Carrier& carrier, std::span<const std::vector<EvenFlat>> flats);

        // No mirror, or no lamp.
        bool empty() const { return mirrors_.empty() || lamps_.empty(); }
        // Whether the lamp of the cell is asked by its images.
        bool has(int lamp) const { return !flats_[static_cast<std::size_t>(lamp)].empty(); }

        // The images that may bring light to a surface with this normal at a point of the convex hull of `corners`,
        // which lie in its plane. `among`: no other than these can, or null.
        std::vector<LampImage> of(std::span<const Vec3> corners, Vec3 normal,
                                  const std::vector<LampImage>* among) const;

        // The irradiance of the image on a surface at x whose law's normal and own are `normal` and `ground`, if
        // nothing stood in the way.
        Colour unshadowed(const LampImage& image, Vec3 x, Vec3 normal, Vec3 ground) const;

        // A point of the lamp, evenly over the area seen of it, the point of the mirror x sees it at, and the
        // reflection of x. `per_area`: 1 over the density by area; 0: nothing is seen.
        struct Point {
            Vec3 on_lamp{}, on_mirror{}, normal{}, from{};
            Colour radiance{};
            Real per_area = 0;
        };
        Point point(const LampImage& image, Vec3 x, Vec2 u) const;

        int mirror_cell(const LampImage& image) const { return mirrors_[static_cast<std::size_t>(image.mirror)].cell; }
        // By number: the polygon of a mirror with its normal, its `radiance` the reflectance; and its cell.
        std::size_t mirrors() const { return mirrors_.size(); }
        const EvenFlat& face(std::size_t mirror) const { return mirrors_[mirror].face; }
        int cell_of(std::size_t mirror) const { return mirrors_[mirror].cell; }
        Colour reflectance(const LampImage& image) const {
            return mirrors_[static_cast<std::size_t>(image.mirror)].face.radiance;
        }

    private:
        // The side of a mirror that `face.normal` looks to; `face.radiance` is the reflectance.
        struct Mirror {
            int cell = -1;
            EvenFlat face;
            Vec3 middle{};
        };
        // What x sees of an image, unfolded: gives back the reflection of x, from where the lamp stands as it does in
        // the mirror, and calls `take` with the corners of what is seen of each of its polygons and the polygon.
        template <class Take> Vec3 seen(const LampImage& image, Vec3 x, const Take& take) const;
        bool may_bring(const Mirror& mirror, int lamp, std::span<const Vec3> corners, Vec3 normal, Real touch) const;

        std::span<const std::vector<EvenFlat>> flats_;
        std::vector<Mirror> mirrors_;
        std::vector<int> lamps_;
        std::set<std::pair<int, std::uint64_t>> pieces_;
    };

}  // namespace bolt::front
