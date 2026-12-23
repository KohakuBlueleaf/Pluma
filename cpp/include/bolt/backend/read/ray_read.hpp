// The Ray read of a camera by its two halves and the instrument (docs/read_halves.md): the lines of some pixels ask the
// world, their record reads the light, and the answers are weighed into the pixels.
#pragma once

#include <vector>

#include "bolt/backend/read/camera_lines.hpp"
#include "bolt/backend/read/camera_read.hpp"
#include "bolt/backend/read/front/ask.hpp"
#include "bolt/backend/read/front/light.hpp"

namespace bolt {

    // What the first repetition of each line counted, and the others.
    struct RayCounts {
        ReadStats first, repeated;
        long lines = 0, repeats = 0;
    };

    // FRONT A for the pixels begin .. end - 1 of `out` (its size, lattice and repetitions; `cell` is filled): their
    // lines land, then their events are served. `spent`: the seconds of both and the size of the landings are added.
    void ask_pixels(const front::World& world, const CameraLines& camera, int begin, int end, LookupPicture& out,
                    front::Record& record, RayCounts& counts, LookupPicture::Halves* spent = nullptr);

    // Its two steps apart. All first repetitions land; when they are served each line is followed by its others, which
    // land and are served one by one. `first_sky`, `other_sky`: the sky's light is left for later
    // (front::World::serve), that of the first repetitions and that of the others.
    void land_pixels(const front::World& world, const CameraLines& camera, int begin, int end, LookupPicture& out,
                     front::Landing& landed, RayCounts& counts);
    void serve_pixels(const front::World& world, const CameraLines& camera, int begin, int end,
                      const LookupPicture& out, const front::Landing& landed, front::Record& record, RayCounts& counts,
                      front::OpenSky* first_sky = nullptr, front::OpenSky* other_sky = nullptr);

    // FRONT B for the lines of a record, their answers appended. `control`: null, no line has one.
    void read_record(const front::Light& light, const front::Control* control, const front::Record& record,
                     std::vector<LineAnswer>& answers, RayCounts& counts);

    // The picture, by blocks of pixels: the two parts and weigh_pixels (picture.hpp) for each. No line knows of
    // another, so the size of a block changes the memory held and nothing else.
    void ray_render(const Reader& reader, const Carrier& carrier, const CameraLines& camera, LookupPicture& out);

}  // namespace bolt
