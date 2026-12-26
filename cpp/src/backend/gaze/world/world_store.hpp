// The assets kept from one frame's world to the next (docs/gaze.md 9, 5).
#pragma once

#include <atomic>
#include <functional>
#include <future>
#include <map>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

#include "bolt/backend/gaze/world.hpp"
#include "bolt/geometry/polygon.hpp"
#include "asset/world_entries.hpp"

namespace bolt::gaze {

    // What decides that two cells have one asset: the cell's own description, its geometry and its pieces in its own
    // frame, and the builder's counts. Words are compared exactly; lengths within what a move rounds,
    // numerics().moved_length of the largest world coordinate of either cell; and a set of polygons as a set: as
    // far apart as two whose borders are that far apart, however each is divided (a move divides a piece anew).
    struct AssetKey {
        std::vector<std::uint64_t> words;
        std::vector<Real> lengths;
        std::vector<ConvexSet> sets;  // on their faces, in lengths
        std::vector<Real> powers;     // of what it emits, which are sums over areas
        Real side = 0;                // the shortest side of a face
        Real reach = 0;               // the largest world coordinate
        bool same(const AssetKey& other) const;
    };
    AssetKey asset_key(const UnifiedCell& cell, const CellEntries& entries, const FieldBuildCounts& counts);
    // Whether an asset of the cell can be found again: a cell whose content is its own (Declaration::content
    // 0) has no name but its address, which another cell can have later.
    bool can_be_kept(const UnifiedCell& cell);

    struct AssetStore::State {
        template <class T> using Made = std::shared_ptr<const T>;
        std::mutex mutex;
        // What is kept, and the last world that asked for it, by its number on this store.
        struct KeptAsset {
            AssetKey key;
            Made<Asset> asset;
            long used = 0;
            long number = 0;  // how many were kept before it, ever
        };
        struct KeptCut {
            std::shared_future<Made<CutCell>> made;
            long used = 0;
        };
        std::map<std::vector<std::uint64_t>, std::vector<KeptAsset>> kept;
        std::map<std::vector<std::uint64_t>, KeptCut> cuts;
        std::atomic<long> worlds{0};
        long numbers = 0;  // how many assets were ever kept

        // A further world begins on this store.
        void begin();

        // The first asset kept whose key is the same; null where there is none.
        Made<Asset> find(const AssetKey& key);
        // The same among those with a number under `before`.
        Made<Asset> find(const AssetKey& key, long before);
        long kept_so_far();
        // Keeps an asset by its key, after those kept before; gives back the one that holds from now on (another
        // world may have kept one meanwhile).
        Made<Asset> keep(const AssetKey& key, Made<Asset> asset);
        // The cut made from what the words name (the cells with their numbers and all they give to an interface, to
        // the bit), by `make` where none is kept. Who asks for one that is being made waits for it.
        Made<CutCell> cut_at(const std::vector<std::uint64_t>& words, const std::function<Made<CutCell>()>& make);
    };

}  // namespace bolt::gaze
