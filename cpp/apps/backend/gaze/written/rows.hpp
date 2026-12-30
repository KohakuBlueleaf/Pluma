// Arrays of rows on their way to a .npy file.
#pragma once

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "bolt/core/colour.hpp"
#include "bolt/core/vec.hpp"
#include "bolt/io/npy.hpp"
#include "bolt/unified/ray_part.hpp"

namespace bolt::written {

    // An array of rows of `width` numbers, filled number by number.
    template <class T> struct Rows {
        explicit Rows(std::size_t w) : width(w) {}
        std::size_t width;
        std::vector<T> items;

        void add(T v) { items.push_back(v); }
        void add(Vec2 v) { items.insert(items.end(), {v.x, v.y}); }
        void add(Vec3 v) { items.insert(items.end(), {v.x, v.y, v.z}); }
        // A 64-bit word, its low half first.
        void add_word(std::uint64_t w) {
            add(static_cast<std::int32_t>(static_cast<std::uint32_t>(w)));
            add(static_cast<std::int32_t>(static_cast<std::uint32_t>(w >> 32)));
        }
        std::size_t count() const { return items.size() / width; }
        void write(const std::string& path) const {
            if (items.size() % width != 0) {
                throw std::logic_error("cell files: a row of " + path + " is not whole");
            }
            write_npy(path, items, {count(), width});
        }
    };
    using Ints = Rows<std::int32_t>;
    using Reals = Rows<Real>;

    // A handle: 12 integers and 3 reals.
    inline void add_handle(const Handle& h, Ints* ints, Reals* reals) {
        for (const std::uint64_t w : h.word) {
            ints->add_word(w);
        }
        ints->add(h.lines);
        ints->add(h.collision ? 1 : 0);
        ints->add(static_cast<std::int32_t>(h.narrow));
        ints->add(h.lattice);
        reals->add(h.carried);
        reals->add(h.shift);
    }

}  // namespace bolt::written
