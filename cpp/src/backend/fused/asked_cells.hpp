// The cells of a world as a line asks them before the region is known: each bound to its entries by its asset, at this
// frame's place, made at the first question.
#pragma once

#include <atomic>
#include <memory>
#include <mutex>
#include <vector>

#include "bolt/backend/gaze/world.hpp"

namespace bolt::fused {

    class AskedCells {
    public:
        explicit AskedCells(gaze::World& world)
            : world_(world), places_(static_cast<std::size_t>(world.carrier().count())) {}

        // From several threads inside gaze::World::in_parallel, which makes an asset that is missing and runs the task
        // that asked for it again.
        const UnifiedCell& at(int c) {
            std::atomic<const UnifiedCell*>& place = places_[static_cast<std::size_t>(c)];
            if (const UnifiedCell* const made = place.load(std::memory_order_acquire)) {
                return *made;
            }
            const UnifiedCell& own = world_.cell(c);
            if (!own.geometry.has_region()) {
                place.store(&own, std::memory_order_release);
                return own;
            }
            const gaze::Asset& asset = world_.asset(c);
            const std::lock_guard<std::mutex> lock(making_);
            if (const UnifiedCell* const made = place.load(std::memory_order_acquire)) {
                return *made;
            }
            made_.push_back(std::make_unique<UnifiedCell>(asset.bound));
            made_.back()->placement = own.placement;
            place.store(made_.back().get(), std::memory_order_release);
            return *made_.back();
        }

    private:
        gaze::World& world_;
        std::vector<std::atomic<const UnifiedCell*>> places_;
        std::vector<std::unique_ptr<UnifiedCell>> made_;
        std::mutex making_;
    };

}  // namespace bolt::fused
