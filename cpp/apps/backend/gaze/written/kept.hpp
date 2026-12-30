// Of all questions of one sort a stated number, the same whatever the threads do.
#pragma once

#include <algorithm>
#include <atomic>
#include <bit>
#include <cstdint>
#include <mutex>
#include <utility>
#include <vector>

#include "bolt/core/keyed.hpp"
#include "bolt/core/vec.hpp"
#include "bolt/unified/ray_part.hpp"

namespace bolt::written {

    // The number of a question: a function of the question alone.
    class Number {
    public:
        explicit Number(int cell) : h_(mix64(static_cast<std::uint64_t>(cell))) {}
        Number& add(std::uint64_t w) {
            h_ = mix64(h_ ^ w);
            return *this;
        }
        Number& add(Real r) { return add(std::bit_cast<std::uint64_t>(static_cast<double>(r))); }
        Number& add(Vec2 v) { return add(v.x).add(v.y); }
        Number& add(Vec3 v) { return add(v.x).add(v.y).add(v.z); }
        Number& add(const Handle& h) {
            for (const std::uint64_t w : h.word) {
                add(w);
            }
            return *this;
        }
        std::uint64_t value() const { return h_; }

    private:
        std::uint64_t h_;
    };

    // Of the questions given it keeps the `most` with the lowest numbers; one asked twice is kept once.
    template <class Asked> class Kept {
    public:
        explicit Kept(std::size_t most) : most_(most) {}
        bool takes(std::uint64_t number) const { return number < below_.load(std::memory_order_relaxed); }
        void keep(std::uint64_t number, Asked asked) {
            const std::lock_guard<std::mutex> lock(mutex_);
            if (number >= below_.load(std::memory_order_relaxed)) {
                return;
            }
            held_.push_back({number, std::move(asked)});
            if (held_.size() >= 2 * most_ + 1024) {
                settle();
            }
        }
        // In the order of their numbers.
        const std::vector<std::pair<std::uint64_t, Asked>>& all() {
            const std::lock_guard<std::mutex> lock(mutex_);
            settle();
            return held_;
        }

    private:
        void settle() {
            const auto lower = [](const auto& a, const auto& b) { return a.first < b.first; };
            const auto same = [](const auto& a, const auto& b) { return a.first == b.first; };
            std::stable_sort(held_.begin(), held_.end(), lower);
            held_.erase(std::unique(held_.begin(), held_.end(), same), held_.end());
            if (held_.size() > most_) {
                held_.resize(most_);
                below_.store(held_.back().first, std::memory_order_relaxed);
            }
        }

        std::size_t most_;
        std::mutex mutex_;
        std::atomic<std::uint64_t> below_{~std::uint64_t(0)};
        std::vector<std::pair<std::uint64_t, Asked>> held_;
    };

}  // namespace bolt::written
