#include "world_store.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

#include "bolt/core/numerics.hpp"

namespace bolt::gaze {

    namespace {

        std::uint64_t bits(Real r) {
            return std::bit_cast<std::uint64_t>(static_cast<double>(r));
        }

        // Whether the two sets are one but for a border moved by `by` (one of them can be empty then, and the other
        // a sliver).
        bool same_set(ConvexSet a, ConvexSet b, Real by) {
            Vec2 lo, hi;
            bool any = false;
            for (const ConvexSet* s : {&a, &b}) {
                for (const Polygon& p : *s) {
                    Vec2 l, h;
                    bounds(p, l, h);
                    lo = any ? Vec2{std::min(lo.x, l.x), std::min(lo.y, l.y)} : l;
                    hi = any ? Vec2{std::max(hi.x, h.x), std::max(hi.y, h.y)} : h;
                    any = true;
                }
            }
            if (!any) {
                return true;
            }
            // (From a corner of their own: an area is a difference of products of the coordinates.)
            for (ConvexSet* s : {&a, &b}) {
                for (Polygon& p : *s) {
                    for (Vec2& v : p) {
                        v = v - lo;
                    }
                }
            }
            const Real border = 2 * (hi.x - lo.x + hi.y - lo.y);
            return std::fabs(area(a) + area(b) - 2 * area(intersect(a, b))) <= by * border;
        }

        // Polygon by polygon and corner by corner, which says it without an intersection.
        bool same_corners(const ConvexSet& a, const ConvexSet& b, Real by) {
            return std::equal(a.begin(), a.end(), b.begin(), b.end(), [&](const Polygon& p, const Polygon& q) {
                return std::equal(p.begin(), p.end(), q.begin(), q.end(), [&](Vec2 v, Vec2 w) {
                    return std::fabs(v.x - w.x) <= by && std::fabs(v.y - w.y) <= by;
                });
            });
        }

        Real largest(Vec3 v) {
            return std::max({std::fabs(v.x), std::fabs(v.y), std::fabs(v.z)});
        }

        class Parts {
        public:
            AssetKey key;
            void word(std::uint64_t w) { key.words.push_back(w); }
            void word(int i) { word(static_cast<std::uint64_t>(i)); }
            void length(Real r) { key.lengths.push_back(r); }
            void length(Vec3 v) {
                length(v.x);
                length(v.y);
                length(v.z);
            }
            void set(const ConvexSet& s, Vec2 side) {
                ConvexSet in_lengths = s;
                for (Polygon& p : in_lengths) {
                    for (Vec2& v : p) {
                        v = {v.x * side.x, v.y * side.y};
                    }
                }
                key.sets.push_back(std::move(in_lengths));
            }
        };

        // What stands at `place` (called with the lock held; with an empty future where nothing does yet), made by the
        // first who comes. Who waits for it gets its fault too; the next to ask makes it again.
        template <class T, class Place, class Forget>
        std::shared_ptr<const T> made_once(std::mutex& mutex, long world, const Place& place, const Forget& forget,
                                           const std::function<std::shared_ptr<const T>()>& make) {
            std::promise<std::shared_ptr<const T>> promise;
            std::shared_future<std::shared_ptr<const T>> found;
            {
                const std::lock_guard<std::mutex> lock(mutex);
                auto& here = place();
                found = here.made;
                here.used = world;
                if (!found.valid()) {
                    here.made = promise.get_future().share();
                }
            }
            if (found.valid()) {
                return found.get();
            }
            try {
                std::shared_ptr<const T> made = make();
                promise.set_value(made);
                return made;
            } catch (...) {
                {
                    const std::lock_guard<std::mutex> lock(mutex);
                    forget();
                }
                promise.set_exception(std::current_exception());
                throw;
            }
        }

    }  // namespace

    bool AssetKey::same(const AssetKey& other) const {
        if (words != other.words || lengths.size() != other.lengths.size() || sets.size() != other.sets.size()) {
            return false;
        }
        const Real by = numerics().moved_length * std::max(reach, other.reach);
        if (!std::equal(lengths.begin(), lengths.end(), other.lengths.begin(),
                        [by](Real a, Real b) { return std::fabs(a - b) <= by; })) {
            return false;
        }
        // (An area takes the rounding of its two sides, each over its own length.)
        const Real share = 2 * by / std::min(side, other.side);
        if (!std::equal(
                powers.begin(), powers.end(), other.powers.begin(), other.powers.end(),
                [share](Real a, Real b) { return std::fabs(a - b) <= share * std::max(std::fabs(a), std::fabs(b)); })) {
            return false;
        }
        for (std::size_t i = 0; i < sets.size(); ++i) {
            if (!same_corners(sets[i], other.sets[i], by) && !same_set(sets[i], other.sets[i], by)) {
                return false;
            }
        }
        return true;
    }

    AssetStore::AssetStore() : state_(std::make_unique<State>()) {
    }
    AssetStore::~AssetStore() = default;

    void AssetStore::State::begin() {
        const std::lock_guard<std::mutex> lock(mutex);
        ++worlds;
    }

    void AssetStore::let_go(int frames) {
        if (frames < 1) {
            throw std::invalid_argument("gaze: a store keeps what the last world asked for, or more");
        }
        const std::lock_guard<std::mutex> lock(state_->mutex);
        const long last = state_->worlds - frames;  // whoever asked last is this one or an earlier one: let go
        std::erase_if(state_->cuts, [last](const auto& cut) { return cut.second.used <= last; });
        for (auto& [words, alike] : state_->kept) {
            std::erase_if(alike, [last](const auto& asset) { return asset.used <= last; });
        }
        std::erase_if(state_->kept, [](const auto& alike) { return alike.second.empty(); });
    }

    AssetStore::State::Made<Asset> AssetStore::State::find(const AssetKey& key) {
        return find(key, std::numeric_limits<long>::max());
    }

    AssetStore::State::Made<Asset> AssetStore::State::find(const AssetKey& key, long before) {
        const std::lock_guard<std::mutex> lock(mutex);
        const auto alike = kept.find(key.words);
        if (alike == kept.end()) {
            return nullptr;
        }
        for (KeptAsset& k : alike->second) {
            if (k.number < before && k.key.same(key)) {
                k.used = worlds;
                return k.asset;
            }
        }
        return nullptr;
    }

    AssetStore::State::Made<Asset> AssetStore::State::keep(const AssetKey& key, Made<Asset> asset) {
        if (const Made<Asset> before = find(key)) {
            return before;
        }
        const std::lock_guard<std::mutex> lock(mutex);
        return kept[key.words].emplace_back(key, std::move(asset), worlds, numbers++).asset;
    }

    long AssetStore::State::kept_so_far() {
        const std::lock_guard<std::mutex> lock(mutex);
        return numbers;
    }

    AssetStore::State::Made<CutCell> AssetStore::State::cut_at(const std::vector<std::uint64_t>& words,
                                                               const std::function<Made<CutCell>()>& make) {
        return made_once<CutCell>(
            mutex, worlds.load(), [&]() -> KeptCut& { return cuts[words]; }, [&] { cuts.erase(words); }, make);
    }

    bool can_be_kept(const UnifiedCell& cell) {
        return cell.declaration.content != 0;
    }

    AssetKey asset_key(const UnifiedCell& cell, const CellEntries& entries, const FieldBuildCounts& counts) {
        Parts of;
        of.word(cell.declaration.form != 0 ? cell.declaration.form : cell.declaration.content);
        const auto& [l_p, l_d, max_events, stream, share, hand_on, further_lines, private_places, keep_parts] = counts;
        static_cast<void>(keep_parts);  // what is kept beside it changes no asset
        for (const int i : {l_p, l_d, max_events, further_lines, private_places ? 1 : 0, static_cast<int>(share),
                            static_cast<int>(hand_on), cell.geometry.K, cell.callbacks.express ? 1 : 0,
                            cell.callbacks.express_source ? 1 : 0, static_cast<int>(cell.declaration.gives)}) {
            of.word(i);
        }
        of.word(stream);
        Real farthest = 0;  // of the numbers of the own frame
        for (const Real r : cell.declaration.lengths) {
            of.length(r);
            farthest = std::max(farthest, std::fabs(r));
        }
        std::vector<Vec2> sides;
        for (const FaceGeometry& f : cell.geometry.faces) {
            sides.push_back({length(f.eu), length(f.ev)});
            const Real shortest = std::min(sides.back().x, sides.back().y);
            of.key.side = sides.size() == 1 ? shortest : std::min(of.key.side, shortest);
            for (const Vec3 v : {f.origin, f.eu, f.ev}) {
                of.length(v);
            }
            for (const Vec2 st : f.polygon) {
                farthest = std::max(farthest, largest(f.point(st)));
            }
            for (const int i : {static_cast<int>(f.hand), f.grid.nu, f.grid.nv}) {
                of.word(i);
            }
            of.set({f.polygon}, sides.back());
            of.set(f.blocked, sides.back());
            of.set(f.footprint, sides.back());
        }
        for (const EntryPiece& p : entries.pieces) {
            for (const int i : {p.face, p.iu, p.iv}) {
                of.word(i);
            }
            of.set(p.polygons, sides[static_cast<std::size_t>(p.face)]);
        }
        of.key.reach = largest(cell.placement.origin) + farthest;
        // What it emits: in the description's radiances and lengths where it gives them apart, else by its power.
        const Colour power = cell.source.bounds.power;
        for (const Real r : {power.x, power.y, power.z}) {
            of.word(std::uint64_t(r > 0));
            if (cell.declaration.form == 0) {
                of.key.powers.push_back(r);
            }
        }
        for (const AnalyticEmitter& e : cell.abilities.emitters) {
            for (const Real r : {e.radiance.x, e.radiance.y, e.radiance.z}) {
                of.word(bits(r));
            }
        }
        return std::move(of.key);
    }

}  // namespace bolt::gaze
