// The waves of demand where what answers as one is told apart while they go (docs/gaze.md 6, 13): on each cell's
// operator by blocks. A cell whose blocks are divided begins again by itself, from all that has come to it from
// outside; what its rows have passed on is set right by the difference.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <deque>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>

#include "bolt/core/numerics.hpp"
#include "../../in_parallel.hpp"
#include "../operator_levels.hpp"
#include "telling_apart.hpp"

namespace bolt::gaze {

    namespace {

        constexpr Real INF = std::numeric_limits<Real>::infinity();
        // The rounds among its private unknowns that a cell makes at once when it begins again; what is left goes on by
        // waves.
        constexpr int AT_ONCE = 16;
        constexpr std::size_t STRETCH = 256;
        // A cell is divided when a wave brings it less than this share of what it holds: before, it would be divided
        // again.
        constexpr Real AT_REST = 0.1;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }
        bool changes(const Colour& c) {
            return c.x != 0 || c.y != 0 || c.z != 0;
        }
        bool changes(const std::vector<Colour>& part) {
            return std::any_of(part.begin(), part.end(), [](const Colour& c) { return changes(c); });
        }
        bool changes(const std::vector<std::vector<Colour>>& sets) {
            return std::any_of(sets.begin(), sets.end(), [](const std::vector<Colour>& s) { return changes(s); });
        }
        Colour size_of(const Colour& c) {
            return {std::abs(c.x), std::abs(c.y), std::abs(c.z)};
        }
        void add_to(Colour* sum, Colour c) {
            *sum = *sum + c;
        }

        // Calls `each` for every coordinate of a cell's demand, with the same coordinate of the others.
        template <class Each, class First, class... Rest> void over(Each&& each, First& first, Rest&... rest) {
            const auto column = [&](auto& f, auto&... r) {
                for (std::size_t k = 0; k < f.size(); ++k) {
                    each(f[k], r[k]...);
                }
            };
            column(first.in, rest.in...);
            column(first.out, rest.out...);
            column(first.through, rest.through...);
            for (std::size_t s = 0; s < first.sets.size(); ++s) {
                column(first.sets[s], rest.sets[s]...);
            }
        }
        void add_all(CellDemand* sum, const CellDemand& more) {
            over([](Colour& s, const Colour& c) { add_to(&s, c); }, *sum, more);
        }

        CellDemand under_radiance_one(const Asset& a) {
            CellDemand m = no_demand(a);
            for (std::size_t i = 0; i < m.in.size(); ++i) {
                m.in[i] = a.entries.in_measure[i] * Colour{1, 1, 1};
            }
            for (std::size_t j = 0; j < m.out.size(); ++j) {
                m.out[j] = a.entries.out_measure[j] * a.reflected_share[j];
                m.through[j] = a.entries.out_measure[j] * (a.through_share[j] * Colour{1, 1, 1});
            }
            m.sets = a.private_measure;
            return m;
        }

        // Where a link leads in the receiving cell: its in-entries, its out-entries (what they reflect, or let
        // through), or a private set.
        enum Part : int { INTO_IN = -3, INTO_OUT = -2, INTO_THROUGH = -1 };

        // What the rows of one cell pass on to another. The links of a row lie together.
        struct Links {
            struct Link {
                int row = -1, part = INTO_IN, unknown = -1;  // of the cell itself
                Colour weight{};
            };
            std::vector<Link> links;
            // The same on what stands of the receiver, as of its `version`, of the first `taken` links; or, of a
            // receiver not in the solve, by row what of T a unit of its demand brings (`unknown` -1).
            std::vector<Link> standing;
            std::size_t taken = 0;
            int version = -1;

            // Lets go of the links of the rows that `gone` says.
            template <class Gone> void erase(const Gone& gone) {
                std::size_t kept = 0, of_taken = 0;
                for (std::size_t k = 0; k < links.size(); ++k) {
                    if (!gone(links[k].row)) {
                        of_taken += k < taken ? 1 : 0;
                        links[kept++] = links[k];
                    }
                }
                links.resize(kept);
                taken = of_taken;
                std::erase_if(standing, [&](const Link& l) { return gone(l.row); });
            }
        };

        struct Row {
            int entry = -1;  // the first of its block, under which it stands
            int block = -1;  // the node with a square of the in-entries
            bool gone = false, fresh = true;
            Relation relation;
            // Where the region was handed over with it (StandsStill): its relation there, and the entry it stood under.
            const Relation* handed = nullptr;
            int handed_entry = -1;
            // Whether what it passed on is still to be taken back.
            bool goes() const { return gone && entry >= 0; }
        };

        struct Increment {
            int wave = 0;
            CellDemand value;
        };

        struct Cell {
            int number = -1;
            const Asset* asset = nullptr;
            const OperatorLevels* levels = nullptr;
            bool joined = false, opens = false;
            // The share of what it holds that this wave brought, once it was asked for (Waves::brings); whether blocks
            // over the price wait for it to be small. (Only the task that has the cell asks: a cell is in moved_ once,
            // and nothing inside such a task that is shared among threads asks for it.)
            mutable std::optional<Real> brings = 0;
            bool waits = false;
            // What stands of it, and its operator there; how often that changed.
            AtCut at;
            int version = 0;
            int begun = -1;  // the last wave it began in: its blocks are applied then
            // What the measurement puts on its unknowns, and the same on what stands.
            std::vector<std::pair<Unknown, Colour>> direct;
            // While it begins: the demand that came to it from outside, by unknown, and what of it is direct.
            CellDemand fine, fine_own;
            bool has_fine = false;
            CellDemand own;
            CellDemand demand, measure;
            // Where it is driven by unknown: the measure, the direct demand and the demand of its rows (GATHER).
            std::vector<Colour> rows_measure, rows_own, rows_demand;
            std::deque<Increment> past;
            struct Brought {
                int wave = 0;
                Colour to_whole{};
            };
            std::deque<Brought> brought;
            Colour whole{};
            // Of a closed node with lamps: what closing it costs those who see it in part. It is compared with the
            // price beside the demand.
            Real in_part = 0;
            // Whether it saves the reads too little for that: it opens at once.
            bool too_dear = false;
            bool priced = false;
            int came_first = -1;
            std::vector<char> asked, named;  // by face
            std::vector<Row> rows;
            std::vector<Colour> delivered;  // by row: the demand it has passed on
            std::vector<int> row_of;        // by in-entry that stands
            std::map<int, Links> sends;
            struct Reading {
                Cell* sender = nullptr;
                Links* links = nullptr;
            };
            std::vector<Reading> reads;  // each sender once
            struct Held {
                Real compared = 0, held = 0;
            };
            std::vector<Held> parts;
            // Of a wave: by row what it passes on; whether any does; what the private unknowns pass to each other.
            std::vector<Colour> passes;
            bool sends_now = false;
            std::vector<std::vector<Colour>> next;
            CellDemand coming;

            // The operator that the waves go by.
            const Asset& op() const { return at.by_unknown ? *asset : at.small; }
            const std::vector<Colour>& row_measure() const { return at.by_unknown ? rows_measure : measure.in; }
            const std::vector<Colour>& row_own() const { return at.by_unknown ? rows_own : own.in; }
            const std::vector<Colour>& row_demand() const { return at.by_unknown ? rows_demand : demand.in; }
            // By row that stands the mean of what its entries have.
            std::vector<Colour> on_rows(const std::vector<Colour>& w) const {
                std::vector<Colour> to(row_of.size());
                for (std::size_t i = 0; i < w.size(); ++i) {
                    if (changes(w[i])) {
                        Colour share{};
                        const int slot = at.in.find(levels->in, static_cast<int>(i), &share);
                        add_to(&to[static_cast<std::size_t>(slot)], share * w[i]);
                    }
                }
                return to;
            }

            const CellDemand* in(int wave) const {
                return past.empty() || past.front().wave != wave ? nullptr : &past.front().value;
            }
            CellDemand& now(int wave) {
                if (past.empty() || past.front().wave != wave) {
                    past.push_front({wave, no_demand(op())});
                }
                return past.front().value;
            }
            void forget_before(int first) {
                while (!past.empty() && past.back().wave < first) {
                    past.pop_back();
                }
                while (!brought.empty() && brought.back().wave < first) {
                    brought.pop_back();
                }
            }
            std::vector<const CellDemand*> window(int last, int count) const {
                std::vector<const CellDemand*> of;
                for (const Increment& i : past) {
                    if (i.wave <= last && i.wave > last - count) {
                        of.push_back(&i.value);
                    }
                }
                return of;
            }
            // Calls each(node, slot) for the nodes of the in-entries that stand on a face.
            template <class Each> void on_face(int face, Each&& each) const {
                for (const int n : at.cut.in) {
                    const PlaceTree::Node& node = levels->in.nodes[static_cast<std::size_t>(n)];
                    if (node.label == face) {
                        each(n, at.in.of_node[static_cast<std::size_t>(n)], node.squares);
                    }
                }
            }
            Colour demand_on(int face, const CellDemand& w) const {
                Colour sum{};
                if (at.by_unknown) {
                    for (const int i : asset->face_in[static_cast<std::size_t>(face)]) {
                        add_to(&sum, measure.in[static_cast<std::size_t>(i)] * w.in[static_cast<std::size_t>(i)]);
                    }
                    return sum;
                }
                on_face(face, [&](int, int slot, int squares) {
                    for (int k = slot; k < slot + squares; ++k) {
                        add_to(&sum, measure.in[static_cast<std::size_t>(k)] * w.in[static_cast<std::size_t>(k)]);
                    }
                });
                return sum;
            }
            std::vector<Held> parts_with(const CellDemand& w) const {
                std::vector<Held> of;
                for (std::size_t f = 0; f < asked.size(); ++f) {
                    if (!asked[f]) {
                        const Real d = largest(demand_on(static_cast<int>(f), w));
                        of.push_back({d, d});
                    }
                }
                return of;
            }
        };

        struct Bound {
            Real largest = 0, sum = 0, rest = 0;
            bool settled = true;
            void take(const Bound& o) {
                largest = std::max(largest, o.largest);
                sum += o.sum;
                rest = std::max(rest, o.rest);
                settled = settled && o.settled;
            }
        };

        class Waves {
        public:
            Waves(const ApartTransport& transport, const GazeCounts& counts, const StandsStill& stands_still)
                : transport_(transport), counts_(counts), stands_still_(stands_still), price_(counts.price) {}

            Region run(const Measurement& measurement) {
                start(measurement);
                for (;; ++wave_) {
                    const std::size_t cells_before = region_.cells.size();
                    const long again_before = again_, done_before = multiply_adds_;
                    asked_ = 0;
                    told_wave_ = {};
                    const auto tell = [&](bool changed) {
                        DemandWave& t = told_wave_;
                        t.joined = static_cast<int>(region_.cells.size() - cells_before);
                        t.asked = asked_;
                        t.begun_again = again_ - again_before;
                        t.changed = changed;
                        t.price = price_;
                        t.multiply_adds = multiply_adds_ - done_before;
                        region_.by_wave.push_back(t);
                    };
                    if (price_fell_) {
                        moved_ = all();
                        price_fell_ = false;
                    }
                    bool changed = join_cells();
                    apply_blocks();
                    changed = lower_before_looks() || changed;
                    changed = open_nodes() || changed;
                    changed = divide_cells() || changed;
                    changed = ask_faces() || changed;
                    if (changed) {
                        forget();
                    }
                    told_wave_.moved = static_cast<int>(moved_.size());
                    if (!lower_price() && lit_.empty() && !waiting() && ended()) {
                        tell(changed);
                        return finish();
                    }
                    if (wave_ >= counts_.max_waves) {
                        refuse();
                    }
                    hand_over_once(changed);
                    pass_on();
                    tell(changed);
                    if (changed && counts_.keep_waves) {
                        keep_from();
                    }
                }
            }

        private:
            using Cells = std::vector<Cell*>;

            Cells all() {
                Cells cells;
                for (auto& [number, c] : cells_) {
                    cells.push_back(&c);
                }
                return cells;
            }
            Cell& place(int number) {
                Cell& c = cells_.try_emplace(number).first->second;
                c.number = number;
                return c;
            }

            void touch(Cell* c) const {
                if (c->asset == nullptr) {
                    c->asset = &transport_.asset(c->number);
                    c->asked.resize(c->asset->face_in.size());
                    c->named.resize(c->asset->face_in.size());
                }
            }

            // Whether the parts of a block are told apart by the eye.
            bool parts_seen(const Cell& c, const PlaceTree& tree, int node) const {
                const PlaceTree::Node& n = tree.nodes[static_cast<std::size_t>(node)];
                return std::any_of(n.children.begin(), n.children.end(), [&](int child) {
                    const PlaceTree::Node& part = tree.nodes[static_cast<std::size_t>(child)];
                    return transport_.spans(c.number, part.middle, part.side);
                });
            }

            // The cut a cell begins with: whole, but where the measurement names what the eye tells apart.
            CellCut first_cut(const Cell& c) const {
                if (transport_.fixed != nullptr) {
                    return transport_.fixed->at(c.number);
                }
                CellCut cut = whole(*c.levels);
                const auto divide = [&](const PlaceTree& tree, SetKind kind, int set, std::vector<int>* standing) {
                    std::vector<char> named(tree.nodes.size());
                    for (const auto& [u, weight] : c.direct) {
                        if (u.set.kind == kind && u.set.index == set && changes(weight)) {
                            for (int n = tree.place_of[static_cast<std::size_t>(u.index)]; n >= 0;
                                 n = tree.nodes[static_cast<std::size_t>(n)].parent) {
                                named[static_cast<std::size_t>(n)] = 1;
                            }
                        }
                    }
                    divide_where(tree, standing, [&](int n) {
                        return named[static_cast<std::size_t>(n)] != 0 && parts_seen(c, tree, n);
                    });
                };
                if (!c.direct.empty()) {
                    divide(c.levels->in, SetKind::IN, 0, &cut.in);
                    for (std::size_t s = 0; s < cut.sets.size(); ++s) {
                        divide(c.levels->sets[s], SetKind::PRIVATE, static_cast<int>(s), &cut.sets[s]);
                    }
                }
                return cut;
            }
            // Puts the parts of a block in its place where `over` says so, as often as it does. Whether it did.
            template <class Over>
            static bool divide_where(const PlaceTree& tree, std::vector<int>* standing, const Over& over) {
                std::vector<int> open = std::move(*standing), done;
                bool any = false;
                while (!open.empty()) {
                    const int n = open.back();
                    open.pop_back();
                    const PlaceTree::Node& node = tree.nodes[static_cast<std::size_t>(n)];
                    if (!node.children.empty() && over(n)) {
                        open.insert(open.end(), node.children.begin(), node.children.end());
                        any = true;
                    } else {
                        done.push_back(n);
                    }
                }
                std::sort(done.begin(), done.end());
                *standing = std::move(done);
                return any;
            }

            static std::vector<Colour>& part_of(CellDemand* w, int part) {
                return part == INTO_IN        ? w->in
                       : part == INTO_OUT     ? w->out
                       : part == INTO_THROUGH ? w->through
                                              : w->sets[static_cast<std::size_t>(part)];
            }
            // Takes the links not taken yet: `to` leads one to where it goes on. Those of a row that lead to the same
            // are one.
            template <class To> static void take(Links* links, int version, const To& to) {
                if (links->version != version) {
                    links->standing.clear();
                    links->taken = 0;
                    links->version = version;
                }
                std::size_t row_begin = links->standing.size();
                for (; links->taken < links->links.size(); ++links->taken) {
                    Links::Link l = links->links[links->taken];
                    to(&l);
                    std::vector<Links::Link>& of = links->standing;
                    if (row_begin < of.size() && of[row_begin].row != l.row) {
                        row_begin = of.size();
                    }
                    // (A row has few links to one cell.)
                    std::size_t k = row_begin;
                    while (k < of.size() && (of[k].part != l.part || of[k].unknown != l.unknown)) {
                        ++k;
                    }
                    if (k < of.size()) {
                        add_to(&of[k].weight, l.weight);
                    } else {
                        of.push_back(l);
                    }
                }
            }
            // The links to a cell as they lead to what stands of it.
            static void stand(Links* links, const Cell& c) {
                if (c.at.by_unknown) {
                    return;  // they lead there as they are
                }
                take(links, c.version, [&](Links::Link* l) {
                    const bool out = l->part == INTO_OUT || l->part == INTO_THROUGH;
                    const auto set = static_cast<std::size_t>(l->part);
                    Colour share{};
                    l->unknown = l->part == INTO_IN ? c.at.in.find(c.levels->in, l->unknown, &share)
                                 : out              ? c.at.out.find(c.levels->out, l->unknown, &share)
                                                    : c.at.sets[set].find(c.levels->sets[set], l->unknown, &share);
                    l->weight = share * l->weight;
                });
            }
            // The same to a cell that is not in the solve: what of T they bring.
            static void weigh(Links* links, const Cell& c) {
                const Asset& a = *c.asset;
                take(links, c.version, [&](Links::Link* l) {
                    const auto k = static_cast<std::size_t>(l->unknown);
                    const Colour m = l->part == INTO_IN    ? a.entries.in_measure[k] * Colour{1, 1, 1}
                                     : l->part == INTO_OUT ? a.entries.out_measure[k] * a.reflected_share[k]
                                     : l->part == INTO_THROUGH
                                         ? (a.entries.out_measure[k] * a.through_share[k]) * Colour{1, 1, 1}
                                         : a.private_measure[static_cast<std::size_t>(l->part)][k];
                    l->weight = m * l->weight;
                    l->part = 0;
                    l->unknown = -1;
                });
            }
            static void pass(const std::vector<Links::Link>& links, const std::vector<Colour>& from, CellDemand* to) {
                for (const Links::Link& l : links) {
                    const Colour& w = from[static_cast<std::size_t>(l.row)];
                    if (changes(w)) {
                        add_to(&part_of(to, l.part)[static_cast<std::size_t>(l.unknown)], l.weight * w);
                    }
                }
            }
            static CellDemand on_blocks(const OperatorLevels& levels, const CellCut& cut, const CellDemand& w) {
                CellDemand to;
                to.in = mean(levels.in, cut.in, w.in);
                to.out = mean(levels.out, cut.out, w.out);
                to.through = mean(levels.out, cut.out, w.through);
                for (std::size_t s = 0; s < w.sets.size(); ++s) {
                    to.sets.push_back(mean(levels.sets[s], cut.sets[s], w.sets[s]));
                }
                return to;
            }
            // By unknown what has come to a cell from outside until now.
            static void gather_fine(Cell* c) {
                if (c->has_fine) {
                    return;
                }
                c->fine_own = no_demand(*c->asset);
                for (const auto& [u, weight] : c->direct) {
                    const int part = u.set.kind == SetKind::IN ? int(INTO_IN) : u.set.index;
                    add_to(&part_of(&c->fine_own, part)[static_cast<std::size_t>(u.index)], weight);
                }
                c->fine = c->fine_own;
                for (const Cell::Reading& reading : c->reads) {
                    pass(reading.links->links, reading.sender->delivered, &c->fine);
                }
                c->has_fine = true;
            }

            static void drop_fine(Cell* c) {
                c->fine = c->fine_own = {};
                c->has_fine = false;
            }

            // The cell begins with the cut: all that has come to it from outside, taken at once.
            void begin(Cell* c, CellCut cut) {
                c->at = at_cut(*c->asset, *c->levels, std::move(cut));
                ++c->version;
                const Asset& small = c->op();
                c->measure = under_radiance_one(small);
                gather_fine(c);
                c->own = c->at.by_unknown ? c->fine_own : on_blocks(*c->levels, c->at.cut, c->fine_own);
                c->demand = c->at.by_unknown ? c->fine : on_blocks(*c->levels, c->at.cut, c->fine);
                // (By unknown it does not begin again: its rounds go by waves.)
                const int at_once = c->at.by_unknown ? 1 : AT_ONCE;
                c->next.clear();
                CellDemand wave = c->demand;
                for (int round = 1;; ++round) {
                    CellDemand to = no_demand(small);
                    add_multiply_adds(add_transposed(small, wave, &to));
                    for (std::size_t i = 0; i < to.in.size(); ++i) {
                        add_to(&c->demand.in[i], to.in[i]);
                    }
                    if (!changes(to.sets)) {
                        break;
                    }
                    if (round == at_once) {
                        c->next = std::move(to.sets);
                        break;
                    }
                    for (std::size_t s = 0; s < to.sets.size(); ++s) {
                        for (std::size_t k = 0; k < to.sets[s].size(); ++k) {
                            add_to(&c->demand.sets[s][k], to.sets[s][k]);
                        }
                    }
                    wave = no_demand(small);
                    wave.sets = std::move(to.sets);
                }
                c->past.clear();
                c->past.push_front({wave_, c->demand});
                c->begun = wave_;
                if (transport_.fixed != nullptr) {
                    drop_fine(c);  // (it begins once)
                }
                stand_rows(c);
            }
            // The rows of the blocks that still stand stay; the others go.
            static void stand_rows(Cell* c) {
                std::size_t count = 0;
                for (const int n : c->at.cut.in) {
                    count += static_cast<std::size_t>(c->levels->in.nodes[static_cast<std::size_t>(n)].squares);
                }
                c->row_of.assign(count, -1);
                if (c->at.by_unknown) {
                    c->rows_measure.assign(count, {});
                    for (std::size_t i = 0; i < c->measure.in.size(); ++i) {
                        Colour share{};
                        const int slot = c->at.in.find(c->levels->in, static_cast<int>(i), &share);
                        add_to(&c->rows_measure[static_cast<std::size_t>(slot)], c->measure.in[i]);
                    }
                    c->rows_own = c->on_rows(c->own.in);
                    c->rows_demand = c->on_rows(c->demand.in);
                }
                std::map<int, int> slot_of;
                for (const int n : c->at.cut.in) {
                    const PlaceTree::Node& node = c->levels->in.nodes[static_cast<std::size_t>(n)];
                    for (int k = 0; k < node.squares; ++k) {
                        slot_of[node.first + k] = c->at.in.of_node[static_cast<std::size_t>(n)] + k;
                    }
                }
                for (std::size_t r = 0; r < c->rows.size(); ++r) {
                    if (c->rows[r].gone) {
                        continue;
                    }
                    const auto found = slot_of.find(c->rows[r].block);
                    if (found == slot_of.end()) {
                        c->rows[r].gone = true;
                    } else {
                        c->row_of[static_cast<std::size_t>(found->second)] = static_cast<int>(r);
                    }
                }
            }

            void start(const Measurement& measurement) {
                std::map<int, std::vector<const FirstEvent*>> events;
                for (const FirstEvent& event : measurement.events) {
                    if (!(event.weight > 0)) {
                        throw std::invalid_argument("gaze: a first event without the weight of its line");
                    }
                    events[event.cell].push_back(&event);
                }
                std::vector<const std::vector<const FirstEvent*>*> of;
                for (const auto& [cell, some] : events) {
                    region_.seen.insert(region_.seen.end(), cell);
                    of.push_back(&some);
                    moved_.push_back(&place(cell));
                    join(moved_.back());
                }
                std::vector<Colour> reads(of.size());
                in_parallel(of.size(), [&](std::size_t n) {
                    Cell& c = *moved_[n];
                    touch(&c);
                    c.levels = &levels_of(*c.asset);
                    for (const FirstEvent* event : *of[n]) {
                        for (const auto& [u, weight] : event->row) {
                            c.direct.push_back({u, weight});
                            const auto k = static_cast<std::size_t>(u.index);
                            const bool in = u.set.kind == SetKind::IN;
                            if (in && changes(weight)) {
                                const CellEntries& e = c.asset->entries;
                                c.named[static_cast<std::size_t>(
                                    e.pieces[static_cast<std::size_t>(e.in_ref[k].piece)].face)] = 1;
                            }
                            add_to(&reads[n],
                                   (in ? c.asset->entries.in_measure[k] * Colour{1, 1, 1}
                                       : c.asset->private_measure[static_cast<std::size_t>(u.set.index)][k]) *
                                       weight);
                        }
                    }
                    begin(&c, first_cut(c));
                });
                Colour sum{};
                for (const Colour& r : reads) {
                    add_to(&sum, r);
                }
                region_.reads = largest(sum);
                // (What is too dear opens in the first wave, before anyone looks out.)
                if (transport_.lamp_nodes) {
                    from_start_ = transport_.saving_nothing();
                    for (Cell* c : priced(transport_.lamp_nodes())) {
                        if (c->too_dear) {
                            open_later(c);
                        } else {
                            lit_.push_back(c);
                        }
                    }
                }
            }

            void join(Cell* c) {
                c->joined = true;
                region_.cells.push_back(c->number);
                region_.joined.emplace(c->number, wave_);
            }

            // The cells whose demand is over the price join with all of it; a node is to be opened.
            bool join_cells() {
                Cells joining;
                for (Cell* c : moved_) {
                    if (!c->joined && !c->opens && largest(c->whole) + c->in_part > price_) {
                        if (transport_.fixed == nullptr && transport_.is_node(c->number)) {
                            open_later(c);
                            continue;
                        }
                        join(c);
                        joining.push_back(c);
                    }
                }
                in_parallel(joining.size(), [&](std::size_t k) {
                    Cell& c = *joining[k];
                    c.levels = &levels_of(*c.asset);
                    c.brought.clear();
                    begin(&c, first_cut(c));
                });
                return !joining.empty();
            }

            // The transposes of the cells in the solve on what this wave brought.
            void apply_blocks() {
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Cell& c = *moved_[k];
                    if (!c.joined) {
                        return;
                    }
                    if (c.begun != wave_) {
                        apply(&c);
                    }
                    if (c.at.by_unknown) {
                        c.rows_demand = c.on_rows(c.demand.in);
                    }
                });
            }
            void apply(Cell* c) {
                const CellDemand* came = c->in(wave_);
                if (!came || !(changes(came->out) || changes(came->through) || changes(came->sets))) {
                    return;
                }
                CellDemand to = no_demand(c->op());
                add_multiply_adds(add_transposed(c->op(), *came, &to));
                CellDemand& now = c->now(wave_);
                for (std::size_t i = 0; i < to.in.size(); ++i) {
                    add_to(&now.in[i], to.in[i]);
                    add_to(&c->demand.in[i], to.in[i]);
                }
                if (changes(to.sets)) {
                    c->next = std::move(to.sets);
                }
            }

            // Closed nodes with lamps take their place among the cells, each with its cost; those that cost something,
            // or save nothing, are returned. All closed ones share what may be held, and one may take of that the share
            // of the reads' work that it saves.
            Cells priced(const std::vector<int>& nodes) {
                Cells fresh;
                for (const int n : nodes) {
                    const auto found = cells_.find(n);
                    if (found == cells_.end() || (!found->second.joined && !found->second.priced)) {
                        fresh.push_back(&place(n));
                    }
                }
                in_parallel(fresh.size(), [&](std::size_t k) {
                    const LampNodes::Closed closed = transport_.closed(fresh[k]->number);
                    fresh[k]->in_part = closed.seen_in_part;
                    fresh[k]->too_dear = !(closed.saves > 0) || closed.seen_in_part > closed.saves * most_held();
                    fresh[k]->priced = true;
                    fresh[k]->parts = {{fresh[k]->in_part, fresh[k]->in_part}};
                });
                std::erase_if(fresh, [](const Cell* c) { return !(c->in_part > 0) && !c->too_dear; });
                return fresh;
            }

            // What a closed node with lamps costs those who see it does not wait for anyone to look at it: of the nodes
            // inside those to be opened, that is told at once, and where it is over the price they open with them.
            void open_lamps_inside() {
                for (std::size_t first = 0; transport_.lamp_nodes_in && first < opening_.size();) {
                    std::vector<int> inside;
                    for (; first < opening_.size(); ++first) {
                        const std::vector<int>& of = transport_.lamp_nodes_in(opening_[first]->number);
                        inside.insert(inside.end(), of.begin(), of.end());
                    }
                    for (Cell* c : priced(inside)) {
                        if (c->too_dear || c->in_part > price_) {
                            open_later(c);
                        } else {
                            lit_.push_back(c);
                        }
                    }
                }
            }

            void open_later(Cell* c) {
                c->opens = true;
                opening_.push_back(c);
                (largest(c->whole) > price_ ? region_.opened_by_demand : region_.opened_by_lamps).push_back(c->number);
            }

            // The nodes over the price: the rows that saw one go, and their looks go on from it.
            bool open_nodes() {
                if (opening_.empty() && from_start_.empty()) {
                    return false;
                }
                open_lamps_inside();
                std::vector<int> nodes = std::move(from_start_);
                from_start_.clear();
                std::set<Cell*> senders;
                for (Cell* c : opening_) {
                    nodes.push_back(c->number);
                    for (const Cell::Reading& reading : c->reads) {
                        Cell& from = *reading.sender;
                        for (const Links::Link& l : reading.links->links) {
                            Row& row = from.rows[static_cast<std::size_t>(l.row)];
                            if (!row.gone) {
                                row.gone = true;
                                before_[{from.number, row.entry}] =
                                    row.handed != nullptr ? *row.handed : std::move(row.relation);
                            }
                        }
                        senders.insert(&from);
                    }
                }
                for (Cell* from : senders) {
                    for (int& r : from->row_of) {
                        r = r >= 0 && from->rows[static_cast<std::size_t>(r)].gone ? -1 : r;
                    }
                    if (std::find(moved_.begin(), moved_.end(), from) == moved_.end()) {
                        moved_.push_back(from);
                    }
                }
                std::sort(moved_.begin(), moved_.end(),
                          [](const Cell* a, const Cell* b) { return a->number < b->number; });
                transport_.open(nodes);
                region_.opened_since = region_.opened_since || told_;
                opening_.clear();
                return true;
            }

            // The share of what the cell holds that came in this wave.
            Real brought_now(const Cell& c) const {
                const CellDemand* const came = c.in(wave_);
                if (came == nullptr) {
                    return 0;
                }
                Colour now{}, held{};
                over(
                    [&](const Colour& measure, const Colour& x, const Colour& all) {
                        add_to(&now, measure * x);
                        add_to(&held, measure * all);
                    },
                    c.measure, *came, c.demand);
                return largest(held) > 0 ? largest(now) / largest(held) : Real(0);
            }
            Real brings(const Cell& c) const {
                if (!c.brings) {
                    c.brings = brought_now(c);
                }
                return *c.brings;
            }
            // Whether that is more than a block of the cell may hold: of one at rest the price less the share that
            // came, by what may still come (more than the price where a wave took back). What came is summed over the
            // whole cell, and most blocks hold too little for it to matter.
            bool too_much(const Cell& c, Real held) const {
                return held > (1 - AT_REST) * price_ &&
                       held > (brings(c) <= AT_REST ? (1 - brings(c)) * price_ : price_);
            }

            // The blocks whose demand is over the price are divided, once their cell has nearly come to rest, and it
            // begins again.
            bool divide_cells() {
                if (transport_.fixed != nullptr) {
                    return false;
                }
                std::atomic<bool> any{false};
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Cell& c = *moved_[k];
                    if (!c.joined) {
                        return;
                    }
                    c.brings.reset();
                    c.waits = false;
                    // What the blocks hold: of the in-entries, the out-entries and a private set. (By face whether it
                    // is asked, found out once.)
                    std::vector<signed char> asked;
                    const auto in_holds = [&](const PlaceTree::Node& n, int slot) {
                        signed char& here = asked[static_cast<std::size_t>(n.label)];
                        if (here < 0) {
                            here = c.asked[static_cast<std::size_t>(n.label)] != 0 || asks(c, n.label) ? 1 : 0;
                        }
                        const auto i = static_cast<std::size_t>(slot);
                        return here != 0 ? largest(c.row_measure()[i] * (c.row_demand()[i] - c.row_own()[i])) : Real(0);
                    };
                    const auto out_holds = [&](const PlaceTree::Node&, int slot) {
                        const auto j = static_cast<std::size_t>(slot);
                        return largest(c.measure.out[j] * c.demand.out[j] + c.measure.through[j] * c.demand.through[j]);
                    };
                    const auto set_holds = [&](std::size_t s) {
                        return [&, s](const PlaceTree::Node&, int slot) {
                            const auto i = static_cast<std::size_t>(slot);
                            return largest(c.measure.sets[s][i] * (c.demand.sets[s][i] - c.own.sets[s][i]));
                        };
                    };
                    // (Its parts may have too much in turn, which is known when it has begun again.)
                    for (;;) {
                        asked.assign(c.asked.size(), -1);
                        bool now = any_over(c, c.levels->in, c.at.in.of_node, c.at.cut.in, in_holds);
                        if (!c.at.by_unknown) {
                            now = now || any_over(c, c.levels->out, c.at.out.of_node, c.at.cut.out, out_holds);
                            for (std::size_t s = 0; s < c.at.cut.sets.size(); ++s) {
                                now = now || any_over(c, c.levels->sets[s], c.at.sets[s].of_node, c.at.cut.sets[s],
                                                      set_holds(s));
                            }
                        }
                        if (!now || brings(c) > AT_REST) {
                            c.waits = now;
                            drop_fine(&c);
                            return;
                        }
                        CellCut cut = c.at.cut;
                        divide_where_over(c, c.levels->in, c.at.in.of_node, &cut.in, in_holds);
                        ++again_;
                        any = true;
                        if (c.at.by_unknown) {
                            // (Its operator stays, and so do the waves; other rows stand.)
                            c.at = by_unknown(*c.levels, std::move(cut));
                            stand_rows(&c);
                            continue;
                        }
                        divide_where_over(c, c.levels->out, c.at.out.of_node, &cut.out, out_holds);
                        for (std::size_t s = 0; s < cut.sets.size(); ++s) {
                            divide_where_over(c, c.levels->sets[s], c.at.sets[s].of_node, &cut.sets[s], set_holds(s));
                        }
                        divide_by_outside(&c, &cut);
                        begin(&c, std::move(cut));
                    }
                });
                return any;
            }
            // What came to the cell from outside is known by unknown, and its own rounds only add to it: the parts that
            // are over the price by that alone are divided at the same time, however many levels down, and the cell
            // does not begin again for each.
            void divide_by_outside(Cell* c, CellCut* cut) const {
                gather_fine(c);
                const auto divide = [&](const PlaceTree& tree, std::vector<int>* standing, const auto& brought) {
                    std::vector<Colour> sum(static_cast<std::size_t>(tree.count()));
                    for (std::size_t i = 0; i < tree.place_of.size(); ++i) {
                        const Colour one = brought(i);
                        if (changes(one)) {
                            for (int n = tree.place_of[i]; n >= 0; n = tree.nodes[static_cast<std::size_t>(n)].parent) {
                                const int at = tree.nodes[static_cast<std::size_t>(n)].first + tree.square_of[i];
                                add_to(&sum[static_cast<std::size_t>(at)], one);
                            }
                        }
                    }
                    divide_where(tree, standing, [&](int n) {
                        const PlaceTree::Node& node = tree.nodes[static_cast<std::size_t>(n)];
                        const auto first = sum.begin() + node.first;
                        return std::any_of(first, first + node.squares,
                                           [&](const Colour& d) { return too_much(*c, largest(d)); });
                    });
                };
                const Asset& a = *c->asset;
                divide(c->levels->out, &cut->out, [&](std::size_t j) {
                    return a.entries.out_measure[j] *
                           (a.reflected_share[j] * c->fine.out[j] + a.through_share[j] * c->fine.through[j]);
                });
                for (std::size_t s = 0; s < cut->sets.size(); ++s) {
                    divide(c->levels->sets[s], &cut->sets[s], [&](std::size_t k) {
                        return a.private_measure[s][k] * (c->fine.sets[s][k] + Real(-1) * c->fine_own.sets[s][k]);
                    });
                }
            }
            bool asks(const Cell& c, int face) const { return too_much(c, largest(c.demand_on(face, c.demand))); }
            // Whether the node of a cut has more than the price in one direction square; `first`:
            // AtCut::Places::of_node.
            template <class Held>
            bool over_price(const Cell& c, const PlaceTree& tree, const std::vector<int>& first, int n,
                            const Held& held) const {
                const int slot = first[static_cast<std::size_t>(n)];
                const PlaceTree::Node& node = tree.nodes[static_cast<std::size_t>(n)];
                for (int k = 0; slot >= 0 && k < node.squares; ++k) {
                    if (too_much(c, held(node, slot + k))) {
                        return true;
                    }
                }
                return false;
            }
            template <class Held>
            bool any_over(const Cell& c, const PlaceTree& tree, const std::vector<int>& first,
                          const std::vector<int>& standing, const Held& held) const {
                return std::any_of(standing.begin(), standing.end(), [&](int n) {
                    return !tree.nodes[static_cast<std::size_t>(n)].children.empty() &&
                           over_price(c, tree, first, n, held);
                });
            }
            // One division of these.
            template <class Held>
            void divide_where_over(const Cell& c, const PlaceTree& tree, const std::vector<int>& first,
                                   std::vector<int>* standing, const Held& held) const {
                divide_where(tree, standing, [&](int n) { return over_price(c, tree, first, n, held); });
            }

            // The faces over the price are asked, and what stands on them with demand and has no row looks out.
            bool ask_faces() {
                struct Asking {
                    int node = -1, square = 0, slot = 0;
                };
                std::vector<std::vector<Looking>> tasks(moved_.size());
                std::vector<std::vector<std::vector<Asking>>> asking(moved_.size());
                std::atomic<bool> any{false};
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Cell& c = *moved_[k];
                    if (!c.joined) {
                        return;
                    }
                    any = any || std::any_of(c.rows.begin(), c.rows.end(), [](const Row& r) { return r.goes(); });
                    // By face, square and level, in this order: the levels of a square look together.
                    std::map<std::array<int, 3>, std::pair<Looking, std::vector<Asking>>> task;
                    for (std::size_t f = 0; f < c.asked.size(); ++f) {
                        const int face = static_cast<int>(f);
                        const bool before = c.asked[f] != 0;
                        c.asked[f] = c.asked[f] || asks(c, face);
                        asked_ += !before && c.asked[f] ? 1 : 0;
                        if (!c.asked[f]) {
                            continue;
                        }
                        c.on_face(face, [&](int n, int slot, int squares) {
                            const PlaceTree::Node& node = c.levels->in.nodes[static_cast<std::size_t>(n)];
                            for (int q = 0; q < squares; ++q) {
                                const auto i = static_cast<std::size_t>(slot + q);
                                if (c.row_of[i] >= 0 || !(largest(c.row_demand()[i]) > 0)) {
                                    continue;
                                }
                                const auto [found, fresh] = task.try_emplace({face, q, node.level});
                                auto& [looking, whose] = found->second;
                                if (fresh) {
                                    looking = {{c.number, face}, {}, {}, node.level};
                                }
                                const int entry =
                                    c.asset->entries.in_group[static_cast<std::size_t>(node.places.front())].first + q;
                                looking.in.push_back({c.number, entry});
                                looking.demand.push_back(largest(c.row_measure()[i] * c.row_demand()[i]));
                                whose.push_back({n, q, slot + q});
                            }
                        });
                    }
                    for (auto& [at, both] : task) {
                        tasks[k].push_back(std::move(both.first));
                        asking[k].push_back(std::move(both.second));
                    }
                });
                std::vector<Looking> looks;
                for (std::vector<Looking>& t : tasks) {
                    std::move(t.begin(), t.end(), std::back_inserter(looks));
                }
                std::vector<std::vector<Relation>> found = transport_.look_out(looks, &before_);
                before_.clear();
                std::vector<std::size_t> first(moved_.size() + 1, 0);
                for (std::size_t k = 0; k < moved_.size(); ++k) {
                    first[k + 1] = first[k] + asking[k].size();
                }
                // Their rows, and the links of these by receiving cell.
                std::vector<std::vector<std::pair<int, Links*>>> met(moved_.size());
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Cell& c = *moved_[k];
                    const auto to = [&](int cell) {
                        const auto [at, fresh] = c.sends.try_emplace(cell);
                        if (fresh) {
                            met[k].push_back({cell, &at->second});
                        }
                        return &at->second.links;
                    };
                    for (std::size_t t = 0; t < asking[k].size(); ++t) {
                        for (std::size_t n = 0; n < asking[k][t].size(); ++n) {
                            const Asking& a = asking[k][t][n];
                            const int number = static_cast<int>(c.rows.size());
                            Relation& relation = found[first[k] + t][n];
                            const bool field = relation.by == Through::FIELD;
                            int cell = -1;
                            std::vector<Links::Link>* links = nullptr;
                            const std::vector<Real>* nu = nullptr;
                            for (const Seen& s : relation.seen) {
                                if (s.out.cell != cell) {
                                    cell = s.out.cell;
                                    links = to(cell);
                                    nu = &transport_.asset(cell).entries.out_measure;
                                }
                                const Real w = s.measure / (*nu)[static_cast<std::size_t>(s.out.entry)];
                                links->push_back({number, INTO_OUT, s.out.entry, {w, w, w}});
                                if (field) {
                                    links->push_back({number, INTO_THROUGH, s.out.entry, {w, w, w}});
                                }
                            }
                            for (const LineEnd& end : relation.ends) {
                                links = to(end.cell);
                                for (const auto& [u, weight] : end.row) {
                                    links->push_back(
                                        {number, u.set.kind == SetKind::IN ? INTO_IN : u.set.index, u.index, weight});
                                }
                            }
                            const PlaceTree::Node& node = c.levels->in.nodes[static_cast<std::size_t>(a.node)];
                            c.rows.push_back(
                                {relation.in.entry, node.first + a.square, false, true, std::move(relation)});
                            c.delivered.push_back({});
                            c.row_of[static_cast<std::size_t>(a.slot)] = number;
                            any = true;
                        }
                    }
                });
                std::set<Cell*> got;
                for (std::size_t k = 0; k < moved_.size(); ++k) {
                    for (const auto& [cell, links] : met[k]) {
                        Cell& c = place(cell);
                        c.reads.push_back({moved_[k], links});
                        got.insert(&c);
                    }
                }
                const Cells touched(got.begin(), got.end());
                in_parallel(touched.size(), [&](std::size_t k) { touch(touched[k]); });
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Cell& c = *moved_[k];
                    compare(&c);
                    // What every row passes on in this wave: what came in it (a difference of two sums would be rounded
                    // to their last digit and not shrink with the waves); where the row is new or its cell began again,
                    // what it holds and has not passed on; all of it back where it goes.
                    c.passes.assign(c.rows.size(), {});
                    const CellDemand* came = c.joined ? c.in(wave_) : nullptr;
                    const std::vector<Colour> on_rows =
                        came != nullptr && c.at.by_unknown ? c.on_rows(came->in) : std::vector<Colour>{};
                    c.sends_now = false;
                    for (std::size_t i = 0; i < c.row_of.size(); ++i) {
                        if (c.row_of[i] >= 0) {
                            const auto r = static_cast<std::size_t>(c.row_of[i]);
                            if (c.begun == wave_ || c.rows[r].fresh) {
                                c.passes[r] = c.row_demand()[i] - c.delivered[r];
                            } else if (came != nullptr) {
                                c.passes[r] = c.at.by_unknown ? on_rows[i] : came->in[i];
                            }
                            c.rows[r].fresh = false;
                        }
                    }
                    for (std::size_t r = 0; r < c.rows.size(); ++r) {
                        if (c.rows[r].goes()) {
                            c.passes[r] = Real(-1) * c.delivered[r];
                            ++back_;
                        }
                        c.sends_now = c.sends_now || changes(c.passes[r]);
                    }
                });
                return any;
            }

            // The increments until this wave belong to another transport.
            void forget() {
                fixed_since_ = wave_ + 1;
                proven_ = 0;
                const Cells cells = all();
                in_parallel(cells.size(), [&](std::size_t k) { cells[k]->forget_before(wave_ + 1); });
            }

            bool nothing_passes() const {
                return std::none_of(moved_.begin(), moved_.end(),
                                    [](const Cell* c) { return c->sends_now || changes(c->next); });
            }

            // As in demand.cpp, by the sizes of the increments.
            Real largest_ratio(int window, const Cells& cells) const {
                std::vector<Real> of(cells.size());
                std::atomic<bool> proven{true};
                in_parallel(cells.size(), [&](std::size_t k) {
                    const Cell& c = *cells[k];
                    if (!c.joined) {
                        return;
                    }
                    const std::vector<const CellDemand*> now = c.window(wave_, window),
                                                         earlier = c.window(wave_ - window, window);
                    const auto part = [&](auto&& of_demand) {
                        const std::vector<Colour>& measure = of_demand(c.measure);
                        for (std::size_t first = 0; first < measure.size() && proven; first += STRETCH) {
                            const std::size_t n = std::min(STRETCH, measure.size() - first);
                            std::array<Colour, STRETCH> sum_now{}, sum_earlier{};
                            for (const CellDemand* d : now) {
                                for (std::size_t j = 0; j < n; ++j) {
                                    add_to(&sum_now[j], size_of(of_demand(*d)[first + j]));
                                }
                            }
                            for (const CellDemand* d : earlier) {
                                for (std::size_t j = 0; j < n; ++j) {
                                    add_to(&sum_earlier[j], size_of(of_demand(*d)[first + j]));
                                }
                            }
                            for (std::size_t j = 0; j < n; ++j) {
                                for (int h = 0; h < 3; ++h) {
                                    if (sum_now[j][h] > 0 && measure[first + j][h] > 0) {
                                        of[k] = std::max(
                                            of[k], sum_earlier[j][h] > 0 ? sum_now[j][h] / sum_earlier[j][h] : INF);
                                    }
                                }
                            }
                            if (!(of[k] < 1)) {
                                proven = false;
                            }
                        }
                    };
                    part([](const CellDemand& d) -> const std::vector<Colour>& { return d.in; });
                    part([](const CellDemand& d) -> const std::vector<Colour>& { return d.out; });
                    part([](const CellDemand& d) -> const std::vector<Colour>& { return d.through; });
                    for (std::size_t s = 0; s < c.measure.sets.size(); ++s) {
                        part([s](const CellDemand& d) -> const std::vector<Colour>& { return d.sets[s]; });
                    }
                });
                return !proven ? INF : of.empty() ? Real(0) : *std::max_element(of.begin(), of.end());
            }

            Bound held_with(int window, Real factor) {
                const Cells cells = all();
                std::vector<Bound> of(cells.size());
                in_parallel(cells.size(), [&](std::size_t k) {
                    const Cell& c = *cells[k];
                    if (c.opens) {
                        return;
                    }
                    if (!c.joined) {
                        Colour rest{};
                        for (const Cell::Brought& b : c.brought) {
                            add_to(&rest, b.wave > wave_ - window ? factor * size_of(b.to_whole) : Colour{});
                        }
                        of[k].rest = largest(rest);
                        of[k].largest = of[k].sum = largest(c.whole + rest) + c.in_part;
                        return;
                    }
                    const bool more = factor > 0 && !c.past.empty();
                    CellDemand rest, with_rest;
                    if (more) {
                        rest = no_demand(c.op());
                        for (const CellDemand* d : c.window(wave_, window)) {
                            over([](Colour& sum, const Colour& x) { add_to(&sum, size_of(x)); }, rest, *d);
                        }
                        with_rest = c.demand;
                        const Real stop = numerics().solve_stop;
                        over(
                            [&](Colour& r, Colour& w, const Colour& now, const Colour& m) {
                                r = factor * r;
                                add_to(&w, r);
                                for (int h = 0; h < 3; ++h) {
                                    of[k].settled = of[k].settled && (r[h] <= stop * now[h] || !(m[h] > 0));
                                }
                            },
                            rest, with_rest, c.demand, c.measure);
                        for (std::size_t f = 0; f < c.asked.size(); ++f) {
                            of[k].rest = std::max(of[k].rest, largest(c.demand_on(static_cast<int>(f), rest)));
                        }
                    }
                    for (const Cell::Held& p : more ? c.parts_with(with_rest) : c.parts) {
                        of[k].largest = std::max(of[k].largest, p.compared);
                        of[k].sum += p.held;
                    }
                });
                Bound sum;
                for (const Bound& b : of) {
                    sum.take(b);
                }
                return sum;
            }

            bool ended() {
                std::vector<Bound> bounds;
                if (nothing_passes()) {
                    region_.ratios.push_back(0);
                    bounds.push_back(held_with(0, 0));
                    told_wave_.ratio = 0;
                    told_wave_.held = bounds.back().sum;
                } else {
                    Cells recent = all();
                    std::erase_if(recent, [](const Cell* c) { return c->past.empty(); });
                    Real shown = INF;
                    for (int window = std::max(1, proven_);
                         2 * window <= wave_ - fixed_since_ + 1 && (proven_ == 0 || window <= 2 * proven_);
                         window *= 2) {
                        const Real ratio = largest_ratio(window, recent);
                        if (ratio < 1) {
                            proven_ = proven_ == 0 ? window : proven_;
                            shown = window == proven_ ? ratio : shown;
                            bounds.push_back(held_with(window, ratio / (1 - ratio)));
                            if (window == proven_) {
                                told_wave_.window = window;
                                told_wave_.ratio = ratio;
                                told_wave_.held = bounds.back().sum;
                            }
                        }
                    }
                    region_.ratios.push_back(shown);
                }
                for (const Bound& b : bounds) {
                    if (b.largest <= price_ && (price_ > 0 || b.settled) && (b.sum <= most_held() || !(price_ > 0))) {
                        region_.rest = b.rest;
                        region_.held = b.sum;
                        return true;
                    }
                }
                return false;
            }

            bool waiting() const {
                return std::any_of(moved_.begin(), moved_.end(), [](const Cell* c) { return c->waits; });
            }
            Real most_held() const { return counts_.held_most * region_.reads; }

            bool lower_price() {
                const auto stays = [&] {
                    Real sum = 0;
                    for (const auto& [number, c] : cells_) {
                        for (const Cell::Held& p : c.parts) {
                            sum += p.compared <= price_ ? p.held : Real(0);
                        }
                    }
                    return sum;
                };
                while (price_ > 0 && stays() > most_held()) {
                    price_ /= 2;
                    price_fell_ = true;
                }
                return price_fell_;
            }

            // The price only falls, and what is held is known before anyone looks out. So it falls first: what is over
            // it then would be over it in the next wave, and is opened, joined or asked in this one, before a look has
            // come to it as it was. Whether a cell joined.
            bool lower_before_looks() {
                bool joined = false;
                for (;;) {
                    in_parallel(moved_.size(), [&](std::size_t k) { compare(moved_[k]); });
                    if (!lower_price()) {
                        return joined;
                    }
                    price_fell_ = false;
                    moved_ = all();
                    joined = join_cells() || joined;
                }
            }
            // What the price is compared with.
            static void compare(Cell* c) {
                const Real all = largest(c->whole) + c->in_part;
                c->parts = c->joined  ? c->parts_with(c->demand)
                           : c->opens ? std::vector<Cell::Held>{}
                                      : std::vector<Cell::Held>{{all, all}};
            }

            void pass_on() {
                const Cells cells = all();
                const int next = wave_ + 1;
                std::vector<char> gets(cells.size());
                in_parallel(cells.size(), [&](std::size_t k) {
                    Cell& c = *cells[k];
                    if (c.opens) {
                        return;
                    }
                    gets[k] =
                        changes(c.next) || std::any_of(c.reads.begin(), c.reads.end(),
                                                       [](const Cell::Reading& r) { return r.sender->sends_now; });
                    if (!gets[k]) {
                        return;
                    }
                    Colour brought{};
                    long done = 0;
                    if (c.joined) {
                        c.coming = no_demand(c.op());
                        if (!c.next.empty()) {
                            c.coming.sets = std::move(c.next);
                            c.next.clear();
                        }
                    }
                    for (const Cell::Reading& reading : c.reads) {
                        if (!reading.sender->sends_now) {
                            continue;
                        }
                        if (c.joined) {
                            stand(reading.links, c);
                            const auto& links = c.at.by_unknown ? reading.links->links : reading.links->standing;
                            pass(links, reading.sender->passes, &c.coming);
                            done += static_cast<long>(links.size());
                        } else {
                            weigh(reading.links, c);
                            done += static_cast<long>(reading.links->standing.size());
                            for (const Links::Link& l : reading.links->standing) {
                                add_to(&brought, l.weight * reading.sender->passes[static_cast<std::size_t>(l.row)]);
                            }
                        }
                    }
                    add_multiply_adds(done);
                    if (!c.joined) {
                        c.came_first = c.came_first < 0 ? next : c.came_first;
                        c.brought.push_front({next, brought});
                        add_to(&c.whole, brought);
                    }
                });
                // What was passed on is delivered; the rows that go are done.
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Cell& c = *moved_[k];
                    c.sends_now = false;
                    bool gone = false;
                    for (std::size_t r = 0; c.joined && r < c.rows.size(); ++r) {
                        add_to(&c.delivered[r], c.passes[r]);
                        if (c.rows[r].gone) {
                            c.delivered[r] = {};
                            gone = gone || c.rows[r].entry >= 0;
                        }
                    }
                    for (std::size_t i = 0; c.joined && i < c.row_of.size(); ++i) {
                        if (c.row_of[i] >= 0) {
                            c.delivered[static_cast<std::size_t>(c.row_of[i])] = c.row_demand()[i];
                        }
                    }
                    if (gone) {
                        for (auto& [cell, links] : c.sends) {
                            links.erase([&](int row) { return c.rows[static_cast<std::size_t>(row)].gone; });
                        }
                        for (Row& r : c.rows) {
                            if (r.gone) {
                                r.entry = -1;
                                r.relation = {};
                            }
                        }
                    }
                });
                moved_.clear();
                const int oldest = proven_ > 0 ? next - 4 * proven_ + 1 : fixed_since_;
                // (Nodes with lamps that are new are compared with the price in the next wave.)
                const std::set<const Cell*> lit(lit_.begin(), lit_.end());
                lit_.clear();
                for (std::size_t k = 0; k < cells.size(); ++k) {
                    if (gets[k] || cells[k]->waits || lit.count(cells[k]) > 0) {
                        moved_.push_back(cells[k]);
                    }
                }
                in_parallel(cells.size(), [&](std::size_t k) {
                    Cell& c = *cells[k];
                    c.forget_before(oldest);
                    if (gets[k] && c.joined) {
                        add_all(&c.demand, c.coming);
                        c.past.push_front({next, std::move(c.coming)});
                    }
                });
            }

            [[noreturn]] void refuse() const {
                std::string last;
                const std::size_t shown = std::min<std::size_t>(region_.ratios.size(), 8);
                for (std::size_t k = region_.ratios.size() - shown; k < region_.ratios.size(); ++k) {
                    last += " " + std::to_string(region_.ratios[k]);
                }
                throw std::runtime_error("gaze: the waves of demand did not end within " +
                                         std::to_string(counts_.max_waves) + "; the last ratios:" + last + "; " +
                                         held_open_by());
            }

            // Which of the conditions of the end does not hold, and the first cell it names.
            std::string held_open_by() const {
                const auto number = [](Real x) {
                    std::array<char, 32> text{};
                    std::snprintf(text.data(), text.size(), "%.9g", static_cast<double>(x));
                    return std::string(text.data());
                };
                const auto named = [&](const Cell& c) {
                    return " cell " + std::to_string(c.number) + " (joined " + std::to_string(int(c.joined)) +
                           ", waits " + std::to_string(int(c.waits)) + ", by unknown " +
                           std::to_string(int(c.at.by_unknown)) + ", brings " + number(brings(c)) + ", moved " +
                           std::to_string(int(std::find(moved_.begin(), moved_.end(), &c) != moved_.end())) + ")";
                };
                std::string said = "the price " + number(price_);
                if (price_fell_) {
                    said += "; the price fell in the last wave";
                }
                if (!lit_.empty()) {
                    said += "; " + std::to_string(lit_.size()) + " nodes with lamps are to be compared, first" +
                            named(*lit_.front());
                }
                const auto waits = std::find_if(moved_.begin(), moved_.end(), [](const Cell* c) { return c->waits; });
                if (waits != moved_.end()) {
                    said += "; blocks over the price wait in" + named(**waits);
                }
                Real sum = 0;
                bool found = false;
                for (const auto& [n, c] : cells_) {
                    for (std::size_t k = 0, part = 0; !c.opens && part < c.parts.size(); ++k) {
                        if (c.joined && c.asked[k] != 0) {
                            continue;
                        }
                        const Cell::Held& p = c.parts[part++];
                        sum += p.held;
                        if (!found && !(p.compared <= price_)) {
                            found = true;
                            said += "; over the price is face " + std::to_string(c.joined ? static_cast<int>(k) : -1) +
                                    " with " + number(p.compared) + " of" + named(c);
                        }
                    }
                }
                return said + "; held " + number(sum) + " of at most " + number(most_held());
            }

            Region finish() {
                region_.waves = wave_;
                region_.fixed_since = fixed_since_;
                region_.price = price_;
                region_.multiply_adds = multiply_adds_;
                region_.taken_back = back_;
                region_.begun_again = again_;
                for (const auto& [number, c] : cells_) {
                    if (c.joined || changes(c.whole)) {
                        region_.reached.push_back(number);
                    }
                }
                put(&region_, true);
                const Cells cells = all();
                in_parallel(cells.size(), [&](std::size_t k) { *cells[k] = {}; });
                return std::move(region_);
            }

            // Demand by unknown, even inside every block.
            static CellDemand by_unknowns(const Cell& c, const CellDemand& w) {
                if (c.at.by_unknown) {
                    return w;
                }
                CellDemand to;
                to.in = even(c.levels->in, c.at.cut.in, w.in);
                to.out = even(c.levels->out, c.at.cut.out, w.out);
                to.through = even(c.levels->out, c.at.cut.out, w.through);
                for (std::size_t s = 0; s < w.sets.size(); ++s) {
                    to.sets.push_back(even(c.levels->sets[s], c.at.cut.sets[s], w.sets[s]));
                }
                return to;
            }
            // Region::from, as of the next wave.
            void keep_from() {
                auto from = std::make_shared<WavesFrom>();
                from->wave = wave_ + 1;
                from->price = price_;
                for (const auto& [number, c] : cells_) {
                    WavesFrom::OfCell& of = from->cells[number];
                    of.joined = c.joined;
                    of.opens = c.opens;
                    of.whole = c.whole;
                    of.in_part = c.in_part;
                    if (!c.brought.empty() && c.brought.front().wave == wave_ + 1) {
                        of.brought = c.brought.front().to_whole;
                    }
                    if (c.joined) {
                        const CellDemand* const came = c.in(wave_ + 1);
                        of.coming = came != nullptr ? by_unknowns(c, *came) : no_demand(*c.asset);
                        of.demand = by_unknowns(c, c.demand);
                    }
                }
                region_.from = std::move(from);
            }

            // The region as it stands, once counts.still_waves waves in a row have changed nothing of it.
            void hand_over_once(bool changed) {
                still_ = changed || price_fell_ ? 0 : still_ + 1;
                if (!stands_still_ || told_ || still_ < counts_.still_waves) {
                    return;
                }
                Region region;
                region.cells = region_.cells;
                region.joined = region_.joined;
                region.waves = wave_;
                put(&region, false);
                region.stopped.clear();
                told_ = true;
                stands_still_(std::move(region));
            }

            // What the cells have found, put into a region; `last`: the waves have ended. The rows handed over before
            // are not put there again.
            void put(Region* region, bool last) {
                const Cells cells = all();
                struct Told {
                    std::vector<Face> asked;
                    std::vector<std::pair<Face, Real>> stopped;
                    std::map<Port, Relation> relations;
                    std::vector<Port> gone;
                    std::vector<int> first_of_group;
                    CellDemand demand;
                    std::shared_ptr<const AtCut> cut;
                    std::size_t merged = 0, named = 0;
                };
                std::vector<Told> told(cells.size());
                in_parallel(cells.size(), [&](std::size_t k) {
                    Cell& c = *cells[k];
                    if (!c.joined) {
                        return;
                    }
                    Told& t = told[k];
                    std::vector<char> merged(c.asked.size());
                    const CellEntries& e = c.asset->entries;
                    t.first_of_group.assign(e.in_ref.size(), -1);
                    for (const int n : c.at.cut.in) {
                        const PlaceTree::Node& node = c.levels->in.nodes[static_cast<std::size_t>(n)];
                        for (const int p : node.places) {
                            for (int q = 0; node.places.size() > 1 && q < node.squares; ++q) {
                                t.first_of_group[static_cast<std::size_t>(
                                    e.in_group[static_cast<std::size_t>(p)].first + q)] =
                                    e.in_group[static_cast<std::size_t>(node.places.front())].first + q;
                            }
                        }
                        merged[static_cast<std::size_t>(node.label)] |= node.places.size() > 1 ? 1 : 0;
                    }
                    for (std::size_t f = 0; f < c.asked.size(); ++f) {
                        const Face face{c.number, static_cast<int>(f)};
                        const Real d = c.asked[f] ? Real(0) : largest(c.demand_on(face.face, c.demand));
                        if (c.asked[f]) {
                            t.asked.push_back(face);
                            t.merged += merged[f] != 0 ? 1 : 0;
                            t.named += c.named[f] != 0 ? 1 : 0;
                        } else if (d > 0) {
                            t.stopped.push_back({face, d});
                        }
                    }
                    for (Row& r : c.rows) {
                        if (r.handed != nullptr) {
                            if (r.gone) {
                                t.gone.push_back({c.number, r.handed_entry});
                            }
                        } else if (!r.gone) {
                            const auto at = t.relations.emplace(Port{c.number, r.entry}, std::move(r.relation)).first;
                            // (It stays there when the region is moved.)
                            r.handed = &at->second;
                            r.handed_entry = r.entry;
                        }
                    }
                    t.demand = last && c.at.by_unknown ? std::move(c.demand) : by_unknowns(c, c.demand);
                    if (last) {
                        t.cut = std::make_shared<const AtCut>(std::move(c.at));
                    } else {
                        // (Which blocks stand is all that the sources ask.)
                        auto cut = std::make_shared<AtCut>();
                        cut->cut = c.at.cut;
                        cut->by_unknown = true;
                        t.cut = std::move(cut);
                    }
                });
                for (std::size_t k = 0; k < cells.size(); ++k) {
                    Told& t = told[k];
                    const int cell = cells[k]->number;
                    region->asked.insert(t.asked.begin(), t.asked.end());
                    region->stopped.insert(t.stopped.begin(), t.stopped.end());
                    region->merged_faces += t.merged;
                    region->named_faces += t.named;
                    region->gone_since.insert(region->gone_since.end(), t.gone.begin(), t.gone.end());
                    while (!t.relations.empty()) {
                        region->relations.insert(region->relations.end(), t.relations.extract(t.relations.begin()));
                    }
                    if (cells[k]->joined) {
                        region->demand.emplace_hint(region->demand.end(), cell, std::move(t.demand));
                        region->first_of_group.emplace_hint(region->first_of_group.end(), cell,
                                                            std::move(t.first_of_group));
                        region->cuts.emplace_hint(region->cuts.end(), cell, std::move(t.cut));
                    }
                }
            }

            void add_multiply_adds(long done) { multiply_adds_ += done; }

            const ApartTransport& transport_;
            const GazeCounts& counts_;
            const StandsStill& stands_still_;
            Real price_;
            bool price_fell_ = false;
            std::map<int, Cell> cells_;
            Cells moved_, opening_, lit_;
            std::vector<int> from_start_;  // nodes that the first wave opens
            std::map<Port, Relation> before_;
            Region region_;
            int wave_ = 0, fixed_since_ = 0, proven_ = 0, still_ = 0;
            bool told_ = false;
            std::atomic<long> multiply_adds_{0}, back_{0}, again_{0};
            // Of this wave (Region::by_wave).
            std::atomic<int> asked_{0};
            DemandWave told_wave_;
        };

    }  // namespace

    Region waves_apart(const ApartTransport& transport, const Measurement& measurement, const GazeCounts& counts,
                       const StandsStill& stands_still) {
        if (!(counts.price >= 0) || !(counts.held_most >= 0) || counts.max_waves < 1) {
            throw std::invalid_argument(
                "gaze: the price and what may be held are 0 or more, and the most waves a count of 1 or more");
        }
        return Waves(transport, counts, stands_still).run(measurement);
    }

}  // namespace bolt::gaze
