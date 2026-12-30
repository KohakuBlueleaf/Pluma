// The questions a frame asks its cells, a stated number of each sort kept with the cells' answers
// (docs/implementation/cell_files.md).
#pragma once

#include <array>
#include <atomic>
#include <memory>
#include <mutex>
#include <span>
#include <vector>

#include "bolt/unified/unified_cell.hpp"
#include "kept.hpp"

namespace bolt::written {

    struct RowItem {
        Unknown unknown;
        Colour weight{};
        bool incident = false;
    };

    struct AskedLine {
        int cell = -1;
        Line line;
        Answer answer;
        std::vector<RowItem> row;
        // What the event asks of the charts (Receiver::project).
        std::vector<WideTerm> terms;
    };

    struct AskedDraw {
        int cell = -1;
        Handle handle;
        int slot = 0;
        Vec2 u;
        LineDraw draw;
    };

    // The response of one event; `slot` -1: the kernel of all that no slot goes on with.
    struct AskedResponse {
        int cell = -1;
        Handle handle;
        int slot = -1;
        Toward to;
        bool given = true;
        Colour value{};
        Real density = 0.0;
    };

    struct AskedMany {
        int cell = -1;
        Handle handle;
        std::vector<Vec3> directions;
        std::vector<Colour> values;
    };

    // What one cell lets through of a segment, the segment in the world's coordinates.
    struct AskedSegment {
        int cell = -1;
        Vec3 origin{}, direction{};
        Real length = 0.0;
        Colour share{};
    };

    // Lists that threads fill each by itself, in the order in which they ask.
    template <class T> class ByThread {
    public:
        ByThread() : number_(next()++) {}
        std::vector<T>& mine() {
            thread_local std::uint64_t of = 0;
            thread_local std::vector<T>* list = nullptr;
            if (of != number_) {
                const std::lock_guard<std::mutex> lock(mutex_);
                lists_.push_back(std::make_unique<std::vector<T>>());
                list = lists_.back().get();
                of = number_;
            }
            return *list;
        }
        const std::vector<std::unique_ptr<std::vector<T>>>& lists() const { return lists_; }

    private:
        static std::atomic<std::uint64_t>& next() {
            static std::atomic<std::uint64_t> n{1};
            return n;
        }
        std::uint64_t number_;
        std::mutex mutex_;
        std::vector<std::unique_ptr<std::vector<T>>> lists_;
    };

    // What is asked of the cells it is put before, while it is open.
    class Asked {
    public:
        // A line's sort: what it carries, how it starts, how its answer ends it. A drawn line's: its slot, the last for
        // all that follow.
        static constexpr std::size_t LINE_SORTS = 2 * 3 * 4, SLOTS = 20;

        // Of the events' responses the whole lists of one event in `one_in`.
        Asked(std::size_t most_a_sort, int one_in) : one_in_(static_cast<std::uint64_t>(one_in)), many_(4096) {
            for (auto& kept : lines_) {
                kept = std::make_unique<Kept<AskedLine>>(most_a_sort);
            }
            for (auto& kept : draws_) {
                kept = std::make_unique<Kept<AskedDraw>>(most_a_sort);
            }
        }

        void open(bool open) { open_.store(open, std::memory_order_relaxed); }

        // From now on what cell `number` is asked is seen here. This outlives the cell and its copies.
        void listen(int number, UnifiedCell* cell) {
            RayPart& rays = cell->rays;
            if (!rays.answer) {
                return;
            }
            listen_to_lines(number, &rays);
            if (rays.line) {
                rays.line = [this, number, inner = rays.line](const Handle& h, int i, Vec2 u) {
                    const LineDraw draw = inner(h, i, u);
                    if (open_.load(std::memory_order_relaxed)) {
                        const std::uint64_t n = Number(number).add(h).add(static_cast<std::uint64_t>(i)).add(u).value();
                        auto& kept = *draws_[std::min(static_cast<std::size_t>(std::max(i, 0)), SLOTS - 1)];
                        if (kept.takes(n)) {
                            kept.keep(n, {number, h, i, u, draw});
                        }
                    }
                    return draw;
                };
            }
            if (rays.kernel) {
                rays.kernel = [this, number, inner = rays.kernel](const Handle& h, const Toward& to) {
                    const KernelValue k = inner(h, to);
                    if (keeps_event(number, h)) {
                        responses_.mine().push_back({number, h, -1, to, true, k.value, k.density});
                    }
                    return k;
                };
            }
            if (rays.line_kernel) {
                rays.line_kernel = [this, number, inner = rays.line_kernel](const Handle& h, int i, const Toward& to) {
                    const std::optional<KernelValue> k = inner(h, i, to);
                    if (keeps_event(number, h)) {
                        responses_.mine().push_back(
                            {number, h, i, to, k.has_value(), k ? k->value : Colour{}, k ? k->density : Real(0.0)});
                    }
                    return k;
                };
            }
            if (rays.kernels) {
                rays.kernels = [this, number, inner = rays.kernels](const Handle& h, std::span<const Vec3> directions,
                                                                    std::span<Colour> values) {
                    inner(h, directions, values);
                    if (open_.load(std::memory_order_relaxed) && !directions.empty()) {
                        const std::uint64_t n = Number(number).add(h).add(directions[0]).value();
                        if (many_.takes(n)) {
                            many_.keep(
                                n, {number, h, {directions.begin(), directions.end()}, {values.begin(), values.end()}});
                        }
                    }
                };
            }
            if (rays.transmit) {
                rays.transmit = [this, number, place = cell->placement, inner = rays.transmit](const LineSegment& s) {
                    const Colour share = inner(s);
                    if (open_.load(std::memory_order_relaxed)) {
                        segments_.mine().push_back(
                            {number, place.to_world(s.origin), place.to_world_direction(s.direction), s.length, share});
                    }
                    return share;
                };
            }
        }

        std::vector<AskedLine> lines() { return all_of<AskedLine>(lines_); }
        std::vector<AskedDraw> draws() { return all_of<AskedDraw>(draws_); }
        const std::vector<std::pair<std::uint64_t, AskedMany>>& many() { return many_.all(); }
        const ByThread<AskedResponse>& responses() const { return responses_; }
        const ByThread<AskedSegment>& segments() const { return segments_; }

    private:
        // Writes an answer's row down; it holds no chart, so an event's row is whole.
        struct Written : Receiver {
            void add(const Unknown& u, Colour w) override { row.push_back({u, w, false}); }
            void add_incident(const Unknown& u, Colour w) override { row.push_back({u, w, true}); }
            bool project(int, Vec3, Vec3, Colour, std::span<const WideTerm> given) override {
                terms.assign(given.begin(), given.end());
                return false;
            }
            std::vector<RowItem> row;
            std::vector<WideTerm> terms;
        };

        void listen_to_lines(int number, RayPart* rays) {
            rays->answer = [this, number, inner = rays->answer](const Line& line, Receiver& row) {
                const Answer answer = inner(line, row);
                if (!open_.load(std::memory_order_relaxed)) {
                    return answer;
                }
                const std::uint64_t n =
                    Number(number)
                        .add(line.key)
                        .add(static_cast<std::uint64_t>(line.start) * 2 + static_cast<std::uint64_t>(line.carries))
                        .add(line.handle)
                        .add(line.st)
                        .add(line.origin)
                        .add(line.direction)
                        .value();
                auto& kept =
                    *lines_[(static_cast<std::size_t>(line.carries) * 3 + static_cast<std::size_t>(line.start)) * 4 +
                            static_cast<std::size_t>(answer.kind)];
                if (kept.takes(n)) {
                    Written written;
                    const Answer again = inner(line, written);
                    kept.keep(n, {number, line, again, std::move(written.row), std::move(written.terms)});
                }
                return answer;
            };
        }

        bool keeps_event(int number, const Handle& h) const {
            return open_.load(std::memory_order_relaxed) && Number(number).add(h).value() % one_in_ == 0;
        }

        template <class T, std::size_t N> static std::vector<T> all_of(std::array<std::unique_ptr<Kept<T>>, N>& sorts) {
            std::vector<T> out;
            for (auto& kept : sorts) {
                for (const auto& [number, asked] : kept->all()) {
                    out.push_back(asked);
                }
            }
            return out;
        }

        std::uint64_t one_in_;
        std::atomic<bool> open_{false};
        std::array<std::unique_ptr<Kept<AskedLine>>, LINE_SORTS> lines_;
        std::array<std::unique_ptr<Kept<AskedDraw>>, SLOTS> draws_;
        Kept<AskedMany> many_;
        ByThread<AskedResponse> responses_;
        ByThread<AskedSegment> segments_;
    };

}  // namespace bolt::written
