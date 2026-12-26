// The shapes of patches made so far, one for all cells of the same geometry.
#pragma once

#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

#include "../../formula_patches.hpp"
#include "bolt/unified/build_field.hpp"

namespace bolt::detail {

    // What decides that two cells have the same geometry for the patches: the integers
    // exactly (counts, the grids, the faces each piece lies in, the entry pieces and their
    // neighbours, which pieces are one material, which lie in one plane, which belong to one mesh, which meshes
    // are opaque matter), and the numbers up to the rounding allowance of the builder's key (build_field.hpp,
    // FieldKey): the faces' origins and axes, their polygons, the pieces' corners and frames, the entry pieces'
    // polygons. A material is in it by its rank among the cell's, for the patches are numbered in the order of
    // their materials' numbers: all that the shape reads is in the key, so that it does not matter which of two
    // cells made it.
    FieldKey shape_key(const Scene& scene, const std::vector<Piece>& pieces, const CellGeometry& geometry,
                       const CellEntries& entries, bool with_boxes);

    // The shapes made so far, by key: one entry a key, locked while it is made so that
    // cells of one geometry made at once make it once; held weakly, so that a shape no cell
    // uses any more is made again if asked for.
    class ShapeCache {
    public:
        template <class Make> std::shared_ptr<const PatchShape> get(const FieldKey& key, const Make& make) {
            std::shared_ptr<Entry> entry;
            {
                std::lock_guard<std::mutex> lock(mutex_);
                auto& bucket = by_words_[key.words];
                for (auto& [other, e] : bucket) {
                    // A roundoff-sized coordinate difference can change a
                    // tie in the neighbour stencil. Do not let the first
                    // concurrent builder pick that stencil for another cell.
                    if (other.values == key.values) {
                        entry = e;
                        break;
                    }
                }
                if (!entry) {
                    entry = std::make_shared<Entry>();
                    bucket.push_back({key, entry});
                }
            }
            std::lock_guard<std::mutex> lock(entry->mutex);
            std::shared_ptr<const PatchShape> shape = entry->shape.lock();
            if (!shape) {
                shape = make();
                entry->shape = shape;
            }
            return shape;
        }

    private:
        struct Entry {
            std::mutex mutex;
            std::weak_ptr<const PatchShape> shape;
        };
        std::mutex mutex_;
        std::map<std::vector<std::uint64_t>, std::vector<std::pair<FieldKey, std::shared_ptr<Entry>>>> by_words_;
    };

    ShapeCache& shape_cache();

}  // namespace bolt::detail
