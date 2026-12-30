#include "lamp_cover.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <type_traits>

#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::gaze {

    namespace {

        // Kept apart from the other numbers of the frame.
        constexpr std::uint64_t STREAM_COVER = 0x1d8af6c2b39e5047ULL;

        // The bits of a real, of 0 the same whatever its sign.
        std::uint64_t bits_of(Real r) {
            using Word = std::conditional_t<sizeof(Real) == sizeof(std::uint32_t), std::uint32_t, std::uint64_t>;
            return std::bit_cast<Word>(r + Real(0));
        }

        std::uint64_t key_of(const SourceIndex::Branch& b) {
            std::uint64_t key = mix64(static_cast<std::uint64_t>(b.lamps));
            for (int a = 0; a < 3; ++a) {
                key = mix64(key ^ bits_of(b.lo[a]));
                key = mix64(key ^ bits_of(b.hi[a]));
            }
            return key;
        }

    }  // namespace

    LampCover::LampCover(const SourceIndex& index) : root_(index.root()) {
        for (std::size_t k = 0; k < index.branches(); ++k) {
            branches_.push_back(index.branch(static_cast<int>(k)));
            key_.push_back(key_of(branches_.back()));
            if (branches_.back().left < 0) {
                lamps_.push_back(branches_.back());
            }
        }
    }

    Real LampCover::distance(const SourceIndex::Branch& b, Vec3 x) {
        const auto out = [&](int a) { return std::max({b.lo[a] - x[a], x[a] - b.hi[a], Real(0)}); };
        return length({out(0), out(1), out(2)});
    }

    Real LampCover::size_of(const SourceIndex::Branch& b, const LitPlace& at) {
        const Real wide = std::sqrt(at.area);
        Real ahead = 0;
        for (int a = 0; a < 3; ++a) {
            ahead += at.n[a] * ((at.n[a] > 0 ? b.hi[a] : b.lo[a]) - at.x[a]);
        }
        if (!(ahead > -wide)) {
            return 0;
        }
        const Real d = std::max(distance(b, at.x), wide / 2);
        return b.power / (PI * d * d) * std::min(Real(1), (ahead + wide) / d);
    }

    Real LampCover::size(int branch, const LitPlace& at, const Unserved& none, long* tested) const {
        if (branch < 0) {
            return 0;
        }
        const SourceIndex::Branch& b = branches_[static_cast<std::size_t>(branch)];
        if (b.left < 0 && none.has(b.cell)) {
            return 0;
        }
        ++*tested;
        return size_of(b, at);
    }

    Real LampCover::even_after(Real u, long k) {
        Real turned = 0, digit = Real(1) / 2;
        for (; k > 0; k >>= 1, digit /= 2) {
            turned += (k & 1) != 0 ? digit : Real(0);
        }
        return u + turned < 1 ? u + turned : u + turned - 1;
    }

    void LampCover::lines(const LitPlace& at, const Unserved& none, Real worth, Real price, std::uint64_t stream,
                          std::uint64_t key, std::vector<LampLines>* lines, LampLedger* ledger) const {
        const auto own = [&](int branch) {
            return branch < 0 ? Real(0)
                              : keyed_uniform(stream, STREAM_COVER, key, key_[static_cast<std::size_t>(branch)]);
        };
        struct Standing {
            int branch;
            Real size, u;
        };
        // The side of a fork that a number goes to, and what is left of the number, even again.
        struct Fork {
            Real left, right, share;
            Fork(Real l, Real r) : left(l), right(r), share(l / (l + r)) {}
            bool goes_left(Real u) const { return !(right > 0) || (left > 0 && u < share); }
            Real rest(Real u) const {
                return std::clamp(goes_left(u) ? u / share : (u - share) / (1 - share), Real(0), Real(1));
            }
        };
        std::vector<Standing> standing{{root_, size(root_, at, none, &ledger->tested), 0}};
        standing.back().u = own(root_);
        while (!standing.empty()) {
            const Standing here = standing.back();
            standing.pop_back();
            const Real stands_for = worth * here.size;
            if (!(stands_for > 0)) {
                continue;
            }
            const SourceIndex::Branch* b = &branches_[static_cast<std::size_t>(here.branch)];
            if (b->left < 0) {
                ledger->worth += stands_for;
                lines->push_back({b->cell, std::max(1L, static_cast<long>(std::ceil(stands_for / price))), 1, here.u});
                continue;
            }
            Real u = here.u, chance = 1;
            if (stands_for > price) {
                const Fork fork(size(b->left, at, none, &ledger->tested), size(b->right, at, none, &ledger->tested));
                if (fork.left + fork.right > 0) {
                    // The side the branch's number goes to keeps it; the other has one of its own.
                    const bool left = fork.goes_left(u);
                    standing.push_back({b->right, fork.right, left ? own(b->right) : fork.rest(u)});
                    standing.push_back({b->left, fork.left, left ? fork.rest(u) : own(b->left)});
                }
                continue;
            }
            ledger->worth += stands_for;
            ledger->shared += stands_for;
            while (b->left >= 0) {
                const Fork fork(size(b->left, at, none, &ledger->tested), size(b->right, at, none, &ledger->tested));
                if (!(fork.left + fork.right > 0)) {
                    chance = 0;
                    break;
                }
                const bool left = fork.goes_left(u);
                chance *= left ? fork.share : 1 - fork.share;
                u = fork.rest(u);
                b = &branches_[static_cast<std::size_t>(left ? b->left : b->right)];
            }
            ledger->without += stands_for * (1 - chance);
            if (chance > 0) {
                lines->push_back({b->cell, 1, chance, u});
            }
        }
    }

}  // namespace bolt::gaze
