// A cell's answer to an increment of light (docs/gaze.md 2): its blocks applied to what changed.
#pragma once

#include "bolt/backend/gaze/world.hpp"

namespace bolt::gaze {

    // The light on a cell's unknowns that one wave brought; empty vectors until it is first lit.
    struct Increment {
        std::vector<Colour> in, out, through;
        std::vector<std::vector<Colour>> sets;
        // Whether anything in it is not zero.
        bool lit = false;
    };

    void size_to(const Asset& asset, Increment* increment);
    void clear(Increment* increment);
    bool is_dark(const Colour& c);
    bool any_light(const std::vector<Colour>& x);
    // Zero where `closed` is not 0.
    void leave_out(const std::vector<char>& closed, std::vector<Colour>* values);

    // through += K in, free passage alone. Returns the multiply-adds.
    long pass_on(const Asset& asset, const std::vector<Colour>& in, std::vector<Colour>* through);

    // The light `now.in` that arrives in this wave and the private light `before.sets` of the last one
    // give now.sets, and with them now.out and now.through, each added to what is there. Returns the
    // multiply-adds. `closed` (null: none): the private unknowns that take no more light.
    long respond(const Asset& asset, const Increment& before, Increment* now,
                 const std::vector<std::vector<char>>* closed);

}  // namespace bolt::gaze
