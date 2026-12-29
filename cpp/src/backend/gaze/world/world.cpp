#include "bolt/backend/gaze/world.hpp"

#include <omp.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <ctime>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../in_parallel.hpp"
#include "asset/world_asset.hpp"
#include "space/world_divide.hpp"
#include "asset/world_entries.hpp"
#include "space/world_sky.hpp"
#include "space/world_space.hpp"
#include "world_store.hpp"

namespace bolt::gaze {

    // What a world and the view beside it share: nothing here depends on who asks first.
    struct World::Common {
        const Carrier& carrier;
        const FieldBuildCounts builder;
        const int cut_side;
        AssetStore::State& store;
        const SpaceIndex space;
        const SourceIndex sources;
        const SkyFound sky;
        // What was touched, by place (a cell, a face): found without a lock, for every line and every look asks for it.
        // A place a cell, like the index of space; what stands there is made at the first touch and stays.
        template <class T> class Touched {
        public:
            explicit Touched(int cells)
                : places_(static_cast<std::size_t>(cells)), first_(static_cast<std::size_t>(cells)) {}
            const T* find(int c) const {
                const auto k = static_cast<std::size_t>(c);
                return c >= 0 && k < places_.size() ? places_[k].load(std::memory_order_acquire) : nullptr;
            }
            // What stands there, made by `make` at the first touch; who comes meanwhile waits for it, and a cell
            // elsewhere is made at the same time.
            template <class Make> const T& at(int c, Make&& make) {
                if (const T* done = find(c)) {
                    return *done;
                }
                const auto k = static_cast<std::size_t>(c);
                std::call_once(first_.at(k), [&] {
                    std::shared_ptr<const T> made = make();
                    const T* kept = made.get();
                    {
                        const std::lock_guard<std::mutex> lock(keeping_);
                        held_.push_back({c, std::move(made)});
                    }
                    places_[k].store(kept, std::memory_order_release);
                });
                return *find(c);
            }
            long count() const {
                const std::lock_guard<std::mutex> lock(keeping_);
                return static_cast<long>(held_.size());
            }
            // What stands somewhere, with its place.
            std::vector<std::pair<int, std::shared_ptr<const T>>> held() const {
                const std::lock_guard<std::mutex> lock(keeping_);
                return held_;
            }

        private:
            std::vector<std::atomic<const T*>> places_;
            std::vector<std::once_flag> first_;
            std::vector<std::pair<int, std::shared_ptr<const T>>> held_;
            mutable std::mutex keeping_;
        };
        std::vector<int> first_face;  // by cell, the place of its first face
        Touched<FaceContacts> contacts;
        Touched<std::array<std::uint64_t, 2>> placed;  // by cell: placed_geometry
        Touched<CutCell> cuts;
        // By cell: the asset made of the cell itself, once for all views: `express` writes into the cell, so two that
        // made it at the same time would take each other's tables away.
        Touched<std::shared_ptr<const Asset>> of_cell;
        FacesMet faces;
        std::atomic<long> made{0}, regions_tested{0}, sources_tested{0};
        // Of a world with a tree: the one in which every node is open, by whose contacts the cells are cut whatever
        // stands now, so that no entry changes when a node opens or closes. A node is cut by nothing.
        Common* all_open = nullptr;
        const ScaleTree* tree = nullptr;

        Common(const Carrier& c, const FieldBuildCounts& b, int side, AssetStore& s)
            : Common(c, SourceIndex(c), b, side, s) {}
        Common(const Carrier& c, SourceIndex lamps, const FieldBuildCounts& b, int side, AssetStore& s)
            : carrier(c), builder(b), cut_side(side), store(s.state()), space(c), sources(std::move(lamps)), sky(c),
              first_face(faces_before(c)), contacts(first_face.back()), placed(c.count()), cuts(c.count()),
              of_cell(c.count()) {}

        static std::vector<int> faces_before(const Carrier& c) {
            std::vector<int> out{0};
            for (int k = 0; k < c.count(); ++k) {
                out.push_back(out.back() + static_cast<int>(c.cell(k).geometry.faces.size()));
            }
            return out;
        }
        const FaceContacts& contacts_at(CellFace f) {
            return contacts.at(first_face[static_cast<std::size_t>(f.cell)] + f.face,
                               [&] { return std::make_shared<const FaceContacts>(contacts_of(carrier, space, f)); });
        }
        const std::array<std::uint64_t, 2>& placed_at(int c) {
            return placed.at(c, [&] {
                return std::make_shared<const std::array<std::uint64_t, 2>>(placed_geometry(carrier.cell(c)));
            });
        }
        const CutCell& cut(int c) {
            if (all_open != nullptr && !tree->is_node(c)) {
                return all_open->cut(c);
            }
            return cuts.at(c, [&] {
                if (!carrier.cell(c).geometry.has_region()) {
                    throw std::invalid_argument("gaze: cell " + std::to_string(c) + " has no region");
                }
                const std::vector<int> by =
                    all_open != nullptr
                        ? std::vector<int>{c}
                        : cells_that_cut(carrier, c, [&](CellFace f) -> const FaceContacts& { return contacts_at(f); });
                std::vector<std::uint64_t> words{static_cast<std::uint64_t>(c), static_cast<std::uint64_t>(cut_side)};
                for (const int b : by) {
                    const auto& placed = placed_at(b);
                    words.insert(words.end(), {static_cast<std::uint64_t>(b), placed[0], placed[1]});
                }
                return store.cut_at(words,
                                    [&] { return std::make_shared<const CutCell>(cut_by(carrier, c, by, cut_side)); });
            });
        }
    };

    struct World::State {
        const std::shared_ptr<Common> common;
        Common::Touched<Asset> assets;
        // Of a view beside a world: how many assets the store had kept when it began, and where it keeps its own.
        const long kept_before;
        const std::unique_ptr<AssetStore> own;
        std::vector<AssetsMade> assets_made;

        State(std::shared_ptr<Common> c, long before, std::unique_ptr<AssetStore> o)
            : common(std::move(c)), assets(common->carrier.count()), kept_before(before), own(std::move(o)),
              wanting(static_cast<std::size_t>(common->carrier.count())) {}

        const UnifiedCell& cell(int c) const { return common->carrier.cell(c); }
        std::shared_ptr<const Asset> find(const AssetKey& key) {
            std::shared_ptr<const Asset> found = common->store.find(key, kept_before);
            return found || !own ? found : own->state().find(key);
        }
        std::shared_ptr<const Asset> keep(const AssetKey& key, std::shared_ptr<const Asset> asset) {
            return (own ? own->state() : common->store).keep(key, std::move(asset));
        }

        // An asset asked for in a loop of World::in_parallel that is neither there nor kept.
        struct NotMade {
            int cell;
        };
        std::vector<std::atomic<char>> wanting;  // by cell: whether one was asked for in vain in this loop
        bool in_loop = false;

        AssetKey key_of(int c) { return asset_key(cell(c), common->cut(c).entries, common->builder); }
        std::shared_ptr<const Asset> make(int c) {
            return common->of_cell.at(c, [&] {
                ++common->made;
                return std::make_shared<const std::shared_ptr<const Asset>>(
                    make_asset(cell(c), c, common->cut(c).entries, common->builder));
            });
        }
        const Asset& asset(int c) {
            if (const Asset* there = assets.find(c)) {
                return *there;
            }
            if (in_loop && wanting.at(static_cast<std::size_t>(c)).load(std::memory_order_acquire)) {
                throw NotMade{c};
            }
            return assets.at(c, [&]() -> std::shared_ptr<const Asset> {
                const bool keeps = can_be_kept(cell(c));
                const AssetKey key = keeps ? key_of(c) : AssetKey{};
                std::shared_ptr<const Asset> found = keeps ? find(key) : nullptr;
                if (!found && in_loop) {
                    wanting[static_cast<std::size_t>(c)].store(1, std::memory_order_release);
                    throw NotMade{c};
                }
                if (!found) {
                    found = keeps ? keep(key, make(c)) : make(c);
                }
                return found;
            });
        }
    };

    World::World(const Carrier& carrier, const FieldBuildCounts& counts, int cut_side, AssetStore& store)
        : state_(std::make_unique<State>(std::make_shared<Common>(carrier, counts, cut_side, store),
                                         std::numeric_limits<long>::max(), nullptr)) {
        store.state().begin();
    }
    World::World(std::unique_ptr<State> state) : state_(std::move(state)) {
    }

    struct World::Scaled {
        std::vector<const UnifiedCell*> cells;
        const ScaleTree& tree;
        FieldBuildCounts counts;
        int cut_side;
        AssetStore& store;
        std::vector<char> open;
        // In the place of a cell that does not stand.
        const UnifiedCell nothing{};
        // The carriers so far and the states on them: a line of the read may still be on one.
        std::vector<std::unique_ptr<const Carrier>> carriers;
        std::vector<std::unique_ptr<State>> before;
        long made = 0;
        std::unique_ptr<Common> all_open;

        // What stands with these nodes open.
        std::shared_ptr<Common> standing() {
            if (!all_open) {
                all_open = std::make_unique<Common>(of(std::vector<char>(cells.size(), 1)), counts, cut_side, store);
            }
            const Carrier& stand = of(open);
            auto common = std::make_shared<Common>(stand, SourceIndex(stand, cells, tree), counts, cut_side, store);
            common->all_open = all_open.get();
            common->tree = &tree;
            return common;
        }
        const Carrier& of(const std::vector<char>& opened) {
            std::vector<const UnifiedCell*> stand;
            for (std::size_t c = 0; c < cells.size(); ++c) {
                stand.push_back(tree.stands(static_cast<int>(c), opened) ? cells[c] : &nothing);
            }
            carriers.push_back(std::make_unique<const Carrier>(std::move(stand)));
            return *carriers.back();
        }
    };

    World::World(std::vector<const UnifiedCell*> cells, const ScaleTree& tree, const FieldBuildCounts& counts,
                 int cut_side, AssetStore& store) {
        const std::size_t count = cells.size();
        if (tree.parent.size() != count || tree.node.size() != count) {
            throw std::invalid_argument("gaze: a tree of other cells than the world's");
        }
        scaled_ = std::unique_ptr<Scaled>(new Scaled{
            std::move(cells), tree, counts, cut_side, store, std::vector<char>(count, 0), {}, {}, {}, 0, nullptr});
        state_ = std::make_unique<State>(scaled_->standing(), std::numeric_limits<long>::max(), nullptr);
        store.state().begin();
    }

    const ScaleTree* World::tree() const {
        return scaled_ ? &scaled_->tree : nullptr;
    }

    const std::vector<char>& World::open_nodes() const {
        if (!scaled_) {
            throw std::logic_error("gaze: a world without a tree has no nodes");
        }
        return scaled_->open;
    }

    const std::vector<const UnifiedCell*>& World::all_cells() const {
        if (!scaled_) {
            throw std::logic_error("gaze: a world without a tree has no nodes");
        }
        return scaled_->cells;
    }

    bool World::stands(int c) const {
        return cell(c).geometry.has_region();
    }

    void World::open(const std::vector<char>& nodes) {
        if (nodes.size() != open_nodes().size()) {
            throw std::invalid_argument("gaze: which nodes are open is said of every cell");
        }
        if (nodes == scaled_->open) {
            return;
        }
        Scaled& s = *scaled_;
        s.open = nodes;
        s.made += state_->common->made.load();
        s.before.push_back(std::move(state_));
        state_ = std::make_unique<State>(s.standing(), std::numeric_limits<long>::max(), nullptr);
        state_->assets_made = std::move(s.before.back()->assets_made);
    }
    World::~World() = default;

    const Carrier& World::carrier() const {
        return state_->common->carrier;
    }

    const UnifiedCell& World::cell(int c) const {
        return state_->cell(c);
    }

    const Asset& World::asset(int c) {
        return state_->asset(c);
    }

    std::vector<int> World::held() const {
        std::vector<int> cells;
        for (const auto& [c, asset] : state_->assets.held()) {
            cells.push_back(c);
        }
        std::sort(cells.begin(), cells.end());
        return cells;
    }

    const std::vector<World::AssetsMade>& World::assets_made() const {
        return state_->assets_made;
    }

    void World::make_assets(const std::vector<int>& cells) {
        State& s = *state_;
        // Of each cell its key, and its asset where one is kept.
        struct Asked {
            int cell;
            AssetKey key;
            std::shared_ptr<const Asset> asset;
            Real cost = 0;
        };
        const std::set<int> numbers(cells.begin(), cells.end());
        std::vector<Asked> asked;
        for (const int c : numbers) {
            if (!s.assets.find(c)) {
                asked.push_back({c, {}, nullptr, 0});
            }
        }
        gaze::in_parallel(asked.size(), [&](std::size_t k) {
            if (can_be_kept(s.cell(asked[k].cell))) {
                asked[k].key = s.key_of(asked[k].cell);
                asked[k].asset = s.find(asked[k].key);
            }
            if (!asked[k].asset) {
                const Real pieces = static_cast<Real>(s.cell(asked[k].cell).declaration.costs.pieces);
                const Real entries = static_cast<Real>(s.common->cut(asked[k].cell).entries.in_count());
                asked[k].cost = entries * (1 + std::log2(1 + pieces)) + pieces;
            }
        });
        // The first of alike ones, in the order of the numbers, makes the asset.
        std::vector<std::size_t> makers, maker_of(asked.size());
        std::map<std::vector<std::uint64_t>, std::vector<std::size_t>> by_words;
        for (std::size_t k = 0; k < asked.size(); ++k) {
            maker_of[k] = k;
            if (asked[k].asset) {
                continue;
            }
            if (can_be_kept(s.cell(asked[k].cell))) {
                std::vector<std::size_t>& alike = by_words[asked[k].key.words];
                const auto same = std::find_if(alike.begin(), alike.end(),
                                               [&](std::size_t m) { return asked[m].key.same(asked[k].key); });
                if (same != alike.end()) {
                    maker_of[k] = *same;
                    continue;
                }
                alike.push_back(k);
            }
            makers.push_back(k);
        }
        // Of equal cost the first by number.
        std::vector<std::size_t> order = makers;
        std::stable_sort(order.begin(), order.end(),
                         [&](std::size_t a, std::size_t b) { return asked[a].cost > asked[b].cost; });
        const auto seconds_since = [](std::chrono::steady_clock::time_point start) {
            return std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count();
        };
        if (!order.empty()) {
            const auto start = std::chrono::steady_clock::now();
            const std::clock_t used = std::clock();
            AssetsMade made;
            made.assets.resize(order.size());
            gaze::in_parallel(order.size(), [&](std::size_t k) {
                const auto begun = std::chrono::steady_clock::now();
                Asked& a = asked[order[k]];
                a.asset = s.make(a.cell);
                made.assets[k] = {a.cell, a.cost, seconds_since(begun)};
            });
            made.seconds = seconds_since(start);
            made.processor_seconds = static_cast<Real>(std::clock() - used) / static_cast<Real>(CLOCKS_PER_SEC);
            s.assets_made.push_back(std::move(made));
        }
        // Kept in that order too: a later cell within the tolerance of two takes the first.
        for (const std::size_t m : makers) {
            if (can_be_kept(s.cell(asked[m].cell))) {
                asked[m].asset = s.keep(asked[m].key, asked[m].asset);
            }
        }
        for (std::size_t k = 0; k < asked.size(); ++k) {
            s.assets.at(asked[k].cell, [&] { return asked[maker_of[k]].asset; });
        }
    }

    std::unique_ptr<World> World::beside() {
        const State& s = *state_;
        auto view = std::make_unique<State>(s.common, s.common->store.kept_so_far(), std::make_unique<AssetStore>());
        for (const auto& [c, asset] : s.assets.held()) {
            view->assets.at(c, [&] { return asset; });
        }
        return std::unique_ptr<World>(new World(std::move(view)));
    }

    void World::take(const World& beside) {
        State& s = *state_;
        const State& view = *beside.state_;
        if (view.common != s.common || !view.own) {
            throw std::invalid_argument("gaze: a world takes what a view beside it has made, and nothing else");
        }
        for (const auto& [words, alike] : view.own->state().kept) {
            for (const AssetStore::State::KeptAsset& k : alike) {
                s.common->store.keep(k.key, k.asset);
            }
        }
        for (const auto& [c, asset] : view.assets.held()) {
            s.assets.at(c, [&] { return asset; });
        }
    }

    void World::in_parallel(std::size_t n, const std::function<void(std::size_t k)>& each) {
        State& s = *state_;
        std::vector<std::size_t> open(n);
        std::iota(open.begin(), open.end(), std::size_t(0));
        while (!open.empty()) {
            // What the loop finds kept is the same for every thread: nothing is made while it runs.
            std::vector<int> lacks(open.size(), -1);
            s.in_loop = true;
            try {
                gaze::in_parallel(open.size(), [&](std::size_t k) {
                    try {
                        each(open[k]);
                    } catch (const State::NotMade& asset) {
                        lacks[k] = asset.cell;
                    }
                });
            } catch (...) {
                s.in_loop = false;
                throw;
            }
            s.in_loop = false;
            std::vector<std::size_t> again;
            std::vector<int> cells;
            for (std::size_t k = 0; k < open.size(); ++k) {
                if (lacks[k] >= 0) {
                    again.push_back(open[k]);
                    cells.push_back(lacks[k]);
                    s.wanting[static_cast<std::size_t>(lacks[k])] = 0;
                }
            }
            make_assets(cells);
            open = std::move(again);
        }
    }

    const std::vector<int>& World::touching(int c) {
        return state_->common->cut(c).touching;
    }

    World::PieceAcross World::piece_across(int cell, int piece) {
        const CutCell& mine = state_->common->cut(cell);
        const OtherSide& other = mine.across.at(static_cast<std::size_t>(piece));
        // (One that does not stand lies in a closed node, whose box is met at the distance 0 like any region.)
        if (other.cell < 0 || !state_->common->carrier.cell(other.cell).geometry.has_region()) {
            return {};
        }
        const int face = mine.entries.pieces[static_cast<std::size_t>(piece)].face;
        const std::vector<int>& theirs = state_->common->cut(other.cell).shared_pieces.at({other.face, cell, face});
        return {other.cell, theirs.at(static_cast<std::size_t>(other.rank))};
    }

    World::Division World::divide(int cell, int piece, Vec3 d) {
        Common& s = *state_->common;
        const CutCell& mine = s.cut(cell);
        const UnifiedCell& u = s.carrier.cell(cell);
        const EntryPiece& p = mine.entries.pieces.at(static_cast<std::size_t>(piece));
        const FaceGeometry& face = u.geometry.faces[static_cast<std::size_t>(p.face)];
        std::vector<Vec3> aperture;
        for (const Polygon& poly : p.polygons) {
            for (const Vec2 st : poly) {
                aperture.push_back(u.placement.to_world(face.point(st)));
            }
        }
        std::vector<int> cells;
        regions_met(aperture, d, cell, &cells);
        return s.faces.divide(s.carrier, cell, piece, d, cells, [&](int c) -> const CutCell& { return s.cut(c); });
    }

    Colour World::sky(Vec3 d) const {
        return state_->common->sky(d);
    }

    void World::regions_met(const std::vector<Vec3>& aperture, Vec3 d, int skip, std::vector<int>* cells) const {
        state_->common->regions_tested += state_->common->space.met(aperture, d, skip, cells);
    }

    void World::regions_along(Vec3 lo, Vec3 hi, Vec3 d, int skip, const std::function<Real(int cell)>& take) const {
        state_->common->regions_tested += state_->common->space.along(lo, hi, d, skip, take);
    }

    const RegionShape& World::shape(int c) const {
        return state_->common->space.shape(c);
    }

    const PieceGrid& World::pieces_by_place(int c) {
        return state_->common->cut(c).places;
    }

    bool World::draw_source(Vec3 x, Real reach, Vec3 n, Real u, SourceDrawn* drawn) const {
        long tested = 0;
        const bool found = state_->common->sources.draw(x, reach, n, u, drawn, &tested);
        state_->common->sources_tested += tested;
        return found;
    }

    World::SourceDrawn World::chance_of(Vec3 x, Real reach, Vec3 n, int cell) const {
        long tested = 0;
        const SourceDrawn found = state_->common->sources.chance(x, reach, n, cell, &tested);
        state_->common->sources_tested += tested;
        return found;
    }

    void World::sources_near(Vec3 lo, Vec3 hi, Vec3 n, Real span, std::vector<SourceItem>* sources) const {
        state_->common->sources_tested += state_->common->sources.near(lo, hi, n, span, sources);
    }

    const std::vector<int>& World::skies() const {
        return state_->common->sources.skies();
    }

    const SourceIndex& World::source_index() const {
        return state_->common->sources;
    }

    bool World::has_narrow_sources() const {
        return state_->common->sources.has_narrow();
    }

    void World::narrow_toward(Vec3 lo, Vec3 hi, std::vector<SourceItem>* sources) const {
        state_->common->sources_tested += state_->common->sources.narrow_toward(lo, hi, sources);
    }

    World::Counts World::counts() const {
        const Common* const all_open = state_->common->all_open;
        return {state_->common->cuts.count() + (all_open != nullptr ? all_open->cuts.count() : 0),
                state_->common->made.load() + (scaled_ ? scaled_->made : 0), state_->common->regions_tested.load(),
                state_->common->sources_tested.load()};
    }

}  // namespace bolt::gaze
