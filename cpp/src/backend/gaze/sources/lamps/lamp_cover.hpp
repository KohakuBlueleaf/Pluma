// Which lines a piece of a face has to the lamps (docs/gaze.md 7, COVER): every lamp is covered once, one worth more
// than the price by lines of its own, the weak ones of a branch of the index together by one.
#pragma once

#include <cstdint>
#include <set>
#include <vector>

#include "bolt/backend/carry/source_index.hpp"
#include "bolt/backend/gaze/sources.hpp"

namespace bolt::gaze {

    // A piece that takes light: its middle, its area and the normal of its face.
    struct LitPlace {
        Vec3 x{};
        Real area = 0;
        Vec3 n{};
    };

    // The lamps no line of a place serves: its own cell, and, where it is given, those near it.
    struct Unserved {
        int own = -1;
        const std::set<int>* near = nullptr;
        bool has(int cell) const { return cell == own || (near != nullptr && near->count(cell) > 0); }
    };

    // Lines to one lamp, each for 1 / (count * chance) of its light: line k has the k-th number of `even_after(u, k)`.
    struct LampLines {
        int lamp = -1;
        long count = 0;
        Real chance = 1, u = 0;
    };

    class LampCover {
    public:
        explicit LampCover(const SourceIndex& index);

        // The size of a branch at a place (docs/gaze.md 7, SIZE): what its lamps would send there at the nearest, with
        // nothing in the way. Never less than those of its two sides together.
        static Real size_of(const SourceIndex::Branch& branch, const LitPlace& at);
        // From a point to the box of a branch.
        static Real distance(const SourceIndex::Branch& branch, Vec3 x);
        const std::vector<SourceIndex::Branch>& lamps() const { return lamps_; }
        // The lines of a place where a unit of light is worth `worth`, with `price` what one line may stand for.
        // `stream`, `key`: of the numbers that belong to the place.
        void lines(const LitPlace& at, const Unserved& none, Real worth, Real price, std::uint64_t stream,
                   std::uint64_t key, std::vector<LampLines>* lines, LampLedger* ledger) const;

        // The k-th of numbers that are each even over [0, 1) with u, and lie evenly together however many there are.
        static Real even_after(Real u, long k);

    private:
        Real size(int branch, const LitPlace& at, const Unserved& none, long* tested) const;

        int root_;
        std::vector<SourceIndex::Branch> branches_, lamps_;
        // By branch what its number hangs on: its box and how many lamps it holds.
        std::vector<std::uint64_t> key_;
    };

}  // namespace bolt::gaze
