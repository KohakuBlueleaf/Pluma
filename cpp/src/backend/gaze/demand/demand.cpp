#include "bolt/backend/gaze/demand.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <deque>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>

#include "bolt/core/numerics.hpp"
#include "demand_links.hpp"
#include "../in_parallel.hpp"

namespace bolt::gaze {

    namespace {

        constexpr Real INF = std::numeric_limits<Real>::infinity();

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        bool any(const Colour& c) {
            return largest(c) > 0;
        }
        bool any(const std::vector<Colour>& part) {
            return std::any_of(part.begin(), part.end(), [](const Colour& c) { return any(c); });
        }
        bool any(const std::vector<std::vector<Colour>>& sets) {
            return std::any_of(sets.begin(), sets.end(), [](const std::vector<Colour>& s) { return any(s); });
        }

        bool same(const Colour& a, const Colour& b) {
            return a.x == b.x && a.y == b.y && a.z == b.z;
        }
        template <class Part> bool same(const std::vector<Part>& a, const std::vector<Part>& b) {
            return std::equal(a.begin(), a.end(), b.begin(), b.end(),
                              [](const Part& x, const Part& y) { return same(x, y); });
        }

        void add_to(Colour* sum, Colour c) {
            *sum = *sum + c;
        }

        // Calls `each` for every coordinate of a cell's demand, in one fixed order, with the same
        // coordinate of the others.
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

        // What radiance 1 arriving by every in-entry puts on each unknown: nu, nu r and nu phi on y and z, m on
        // the private ones (docs/gaze.md 2). Demand on an unknown where it is 0 never comes to an in-entry.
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

        // What came to a cell in one wave. On a coordinate that passes its demand on it is what it passes
        // on in the wave, what was held until then included.
        struct Increment {
            int wave = 0;
            CellDemand value;
        };

        // What the waves hold of a cell that was touched.
        struct Touched {
            int cell = -1;
            const Asset* asset = nullptr;
            bool joined = false;
            // The weight of its first events, at most 1: what its price is taken of (docs/gaze.md 4).
            Real seen = 1;
            std::vector<char> asked;  // by face
            // By in-entry: its relation, or -1.
            std::vector<int> relation;
            CellDemand demand, measure;
            // The increments of a cell in the solve, the newest first; a wave that brought nothing has none.
            std::deque<Increment> past;
            // Of a cell that is not: only what each wave brought to its T, for it passes nothing on, and the bound
            // of what is still to come needs no more (docs/gaze.md 6). `came_first`: the wave it was touched in.
            struct Brought {
                int wave = 0;
                Colour to_whole{};
            };
            std::deque<Brought> brought;
            Colour whole{};  // T
            int came_first = -1;
            // Increments that are no longer read, to be filled again.
            std::vector<CellDemand> spare;
            // By receiving cell what its asked entries pass on, and by sending cell what comes to it.
            std::map<int, DemandLinks> sends;
            struct Reading {
                const Touched* sender = nullptr;
                const DemandLinks* links = nullptr;
            };
            std::map<int, Reading> reads;
            // Of a wave: the readings it gets, not yet among `reads`.
            std::vector<Reading> linked;
            // The faces not asked, or the whole of a cell not in the solve: what a price is compared with, and
            // the demand held.
            struct Part {
                Real compared = 0, held = 0;
            };
            std::vector<Part> parts;
            // The last wave its entries passed something on in, and what the cell gets for the next one.
            int sending = -1;
            CellDemand coming;
            // What its private unknowns pass to the private ones for the next wave, where that is not nothing.
            std::vector<std::vector<Colour>> next;

            // Its increment of the wave, made where there is none.
            CellDemand& at(int wave) {
                if (past.empty() || past.front().wave != wave) {
                    past.push_front({wave, blank()});
                }
                return past.front().value;
            }
            CellDemand blank() {
                if (spare.empty()) {
                    return no_demand(*asset);
                }
                CellDemand d = std::move(spare.back());
                spare.pop_back();
                over([](Colour& c) { c = {}; }, d);
                return d;
            }
            // Leaves out the increments of the waves before `first`.
            void forget_before(int first) {
                while (!past.empty() && past.back().wave < first) {
                    spare.push_back(std::move(past.back().value));
                    past.pop_back();
                }
                while (!brought.empty() && brought.back().wave < first) {
                    brought.pop_back();
                }
            }
            const CellDemand* in(int wave) const {
                return past.empty() || past.front().wave != wave ? nullptr : &past.front().value;
            }
            // The increments of the `count` waves that end with `last`.
            std::vector<const CellDemand*> window(int last, int count) const {
                std::vector<const CellDemand*> of;
                for (const Increment& i : past) {
                    if (i.wave <= last && i.wave > last - count) {
                        of.push_back(&i.value);
                    }
                }
                return of;
            }

            // The demand of a face's in-entries times their measure, a channel each: D(face) before its
            // largest channel is taken.
            Colour on_face(std::size_t face, const CellDemand& w) const {
                Colour sum{};
                for (const int i : asset->face_in[face]) {
                    const auto k = static_cast<std::size_t>(i);
                    add_to(&sum, measure.in[k] * w.in[k]);
                }
                return sum;
            }
            // Of a cell in the solve.
            std::vector<Part> parts_with(const CellDemand& w) const {
                std::vector<Part> of;
                for (std::size_t f = 0; f < asked.size(); ++f) {
                    if (!asked[f]) {
                        const Real d = largest(on_face(f, w));
                        of.push_back({d / seen, d});
                    }
                }
                return of;
            }
        };

        // What is held on faces not asked and on cells not in the solve: the largest that a price is
        // compared with, their sum H, and, of the demand still to come, the largest D of a face or T.
        // `settled`: at every coordinate whose demand can come to an in-entry that is under `solve_stop` of it.
        struct Held {
            Real largest = 0, sum = 0, rest = 0;
            bool settled = true;

            void take(const Held& o) {
                largest = std::max(largest, o.largest);
                sum += o.sum;
                rest = std::max(rest, o.rest);
                settled = settled && o.settled;
            }
        };

        // The coordinates that a comparison of windows sums at a time.
        constexpr std::size_t STRETCH = 256;

        // The waves of docs/gaze.md 6. Cells are taken in the order of their numbers everywhere.
        class Waves {
        public:
            Waves(const Transport& transport, const GazeCounts& counts, const StandsStill& stands_still)
                : transport_(transport), counts_(counts), stands_still_(stands_still), price_(counts.price) {}

            Region run(const Measurement& measurement) {
                start(measurement);
                for (;; ++wave_) {
                    if (price_fell_) {
                        moved_ = all();
                        price_fell_ = false;
                    }
                    const bool joined = join_cells();
                    apply_blocks();
                    const bool asked = ask_faces();
                    if (joined || asked) {
                        forget();
                    }
                    if (!lower_price() && ended()) {
                        return finish();
                    }
                    if (wave_ >= counts_.max_waves) {
                        refuse();
                    }
                    hand_over_once();
                    pass_on();
                }
            }

        private:
            using Cells = std::vector<Touched*>;

            Cells all() {
                Cells cells;
                for (auto& [number, t] : cells_) {
                    cells.push_back(&t);
                }
                return cells;
            }

            // The place of a cell, whose asset is still to be read where it is new.
            Touched& place(int cell) {
                Touched& t = cells_.try_emplace(cell).first->second;
                t.cell = cell;
                return t;
            }

            // Cells apart from each other may be touched at the same time.
            void touch(Touched* t) const {
                if (t->asset != nullptr) {
                    return;
                }
                t->asset = &transport_.asset(t->cell);
                t->asked.resize(t->asset->face_in.size());
                t->relation.assign(static_cast<std::size_t>(t->asset->entries.in_count()), -1);
                t->demand = no_demand(*t->asset);
                t->measure = under_radiance_one(*t->asset);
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
                    Touched& t = *moved_[n];
                    touch(&t);
                    CellDemand& now = t.at(0);
                    Real seen = 0;
                    for (const FirstEvent* event : *of[n]) {
                        seen += event->weight;
                        for (const auto& [u, weight] : event->row) {
                            const auto k = static_cast<std::size_t>(u.index), s = static_cast<std::size_t>(u.set.index);
                            const bool in = u.set.kind == SetKind::IN;
                            add_to(in ? &now.in.at(k) : &now.sets.at(s).at(k), weight);
                            add_to(&reads[n], (in ? t.measure.in[k] : t.measure.sets[s][k]) * weight);
                        }
                    }
                    t.seen = std::min(Real(1), seen);
                });
                Colour sum{};
                for (const Colour& r : reads) {
                    add_to(&sum, r);
                }
                region_.reads = largest(sum);
                add_to_demand();
            }

            void join(Touched* t) {
                t->joined = true;
                region_.cells.push_back(t->cell);
                region_.joined.emplace(t->cell, wave_);
            }

            void add_to_demand() {
                in_parallel(moved_.size(), [&](std::size_t k) {
                    if (const CellDemand* now = moved_[k]->in(wave_)) {
                        over([](Colour& sum, const Colour& c) { add_to(&sum, c); }, moved_[k]->demand, *now);
                    }
                });
            }

            // The cells that join, by the demand they hold, all of which they pass on in this wave. Whether
            // one of them held any from before: a cell whose demand all came in this wave might as well have
            // been in the solve from the start, and the transport is the one the earlier waves had.
            bool join_cells() {
                bool released = false;
                for (Touched* t : moved_) {
                    if (!t->joined && largest(t->whole) > price_) {
                        join(t);
                        t->past.push_front({wave_, t->demand});
                        t->brought.clear();
                        released = released || t->came_first != wave_;
                    }
                }
                return released;
            }

            // The transposes of the cells in the solve: the demand of their in-entries in this wave, and of
            // their private unknowns in the next.
            void apply_blocks() {
                std::vector<long> done(moved_.size());
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Touched& t = *moved_[k];
                    const CellDemand* came = t.in(wave_);
                    if (!t.joined || !came || !(any(came->out) || any(came->through) || any(came->sets))) {
                        return;
                    }
                    CellDemand to = t.blank();
                    done[k] = add_transposed(*t.asset, *came, &to);
                    CellDemand& now = t.at(wave_);
                    for (std::size_t i = 0; i < to.in.size(); ++i) {
                        add_to(&now.in[i], to.in[i]);
                        add_to(&t.demand.in[i], to.in[i]);
                    }
                    if (any(to.sets)) {
                        t.next.swap(to.sets);
                        to.sets.resize(t.next.size());
                        for (std::size_t s = 0; s < to.sets.size(); ++s) {
                            to.sets[s].resize(t.next[s].size());
                        }
                    }
                    t.spare.push_back(std::move(to));
                });
                for (const long d : done) {
                    region_.multiply_adds += d;
                }
            }

            // The faces over the price are asked, and their entries that hold demand look out; an entry
            // passes on in this wave all it held. Whether one of them held any from before (join_cells).
            bool ask_faces() {
                std::vector<std::vector<std::pair<int, int>>> of(moved_.size());  // (face, in-entry)
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Touched& t = *moved_[k];
                    for (std::size_t f = 0; t.joined && f < t.asked.size(); ++f) {
                        t.asked[f] = t.asked[f] || largest(t.on_face(f, t.demand)) > t.seen * price_;
                        if (!t.asked[f]) {
                            continue;
                        }
                        for (const int i : t.asset->face_in[f]) {
                            const auto at = static_cast<std::size_t>(i);
                            if (t.relation[at] < 0 && any(t.demand.in[at])) {
                                of[k].push_back({static_cast<int>(f), i});
                            }
                        }
                    }
                });
                std::vector<std::size_t> first(moved_.size() + 1, relations_.size());
                for (std::size_t k = 0; k < moved_.size(); ++k) {
                    first[k + 1] = first[k] + of[k].size();
                }
                // A task is the entries of one face and one direction square: all that share a raster.
                std::vector<std::vector<Looking>> tasks(moved_.size());
                std::vector<std::vector<std::vector<std::size_t>>> places(moved_.size());  // of their relations
                std::atomic<bool> released{false};
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Touched& t = *moved_[k];
                    std::map<std::pair<int, int>, std::size_t> task;
                    std::size_t next = first[k];
                    for (const auto& [face, i] : of[k]) {
                        const auto at = static_cast<std::size_t>(i);
                        t.relation[at] = static_cast<int>(next);
                        Colour& now = t.at(wave_).in[at];
                        if (!same(now, t.demand.in[at])) {
                            released = true;
                        }
                        now = t.demand.in[at];
                        const int square = t.asset->entries.in_ref[at].square;
                        const auto [found, fresh] = task.try_emplace({face, square}, tasks[k].size());
                        if (fresh) {
                            tasks[k].push_back({{t.cell, face}, {}, {}});
                            places[k].emplace_back();
                        }
                        Looking& l = tasks[k][found->second];
                        l.in.push_back({t.cell, i});
                        l.demand.push_back(t.asset->entries.in_measure[at] * largest(t.demand.in[at]));
                        places[k][found->second].push_back(next++);
                    }
                });
                std::vector<Looking> looks;
                std::vector<const std::vector<std::size_t>*> place;
                for (std::size_t k = 0; k < moved_.size(); ++k) {
                    std::move(tasks[k].begin(), tasks[k].end(), std::back_inserter(looks));
                    for (const std::vector<std::size_t>& p : places[k]) {
                        place.push_back(&p);
                    }
                }
                relations_.resize(first.back());
                std::vector<std::vector<Relation>> found = transport_.look_out(looks);
                in_parallel(looks.size(), [&](std::size_t k) {
                    for (std::size_t n = 0; n < found[k].size(); ++n) {
                        relations_[(*place[k])[n]] = std::move(found[k][n]);
                    }
                });
                link(of);
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Touched& t = *moved_[k];
                    const Real whole = largest(t.whole);
                    t.parts = t.joined ? t.parts_with(t.demand) : std::vector<Touched::Part>{{whole, whole}};
                });
                return released;
            }

            // The links of the entries `of` each cell moved in this wave (face, in-entry), which have their relations
            // now.
            void link(const std::vector<std::vector<std::pair<int, int>>>& of) {
                std::vector<std::vector<std::pair<int, const DemandLinks*>>> first(moved_.size());  // a cell's first
                in_parallel(moved_.size(), [&](std::size_t k) {
                    Touched& t = *moved_[k];
                    const auto to = [&](int cell) {
                        const auto [found, fresh] = t.sends.try_emplace(cell);
                        if (fresh) {
                            first[k].push_back({cell, &found->second});
                        }
                        return &found->second;
                    };
                    for (const auto& [face, i] : of[k]) {
                        const Relation& relation =
                            relations_[static_cast<std::size_t>(t.relation[static_cast<std::size_t>(i)])];
                        int cell = -1;
                        const std::vector<Real>* nu = nullptr;
                        DemandLinks* links = nullptr;
                        for (const Seen& seen : relation.seen) {
                            if (seen.out.cell != cell) {
                                cell = seen.out.cell;
                                nu = &transport_.asset(cell).entries.out_measure;
                                links = to(cell);
                            }
                            (relation.by == Through::FIELD ? links->field : links->seen)
                                .push_back({i, seen.out.entry,
                                            seen.measure / nu->at(static_cast<std::size_t>(seen.out.entry))});
                        }
                        for (const LineEnd& end : relation.ends) {
                            links = to(end.cell);
                            for (const auto& [unknown, weight] : end.row) {
                                links->read.push_back({i, unknown.set.kind == SetKind::IN ? -1 : unknown.set.index,
                                                       unknown.index, weight});
                            }
                        }
                    }
                });
                Cells got;
                for (std::size_t k = 0; k < moved_.size(); ++k) {
                    for (const auto& [cell, links] : first[k]) {
                        Touched& t = place(cell);
                        if (t.linked.empty()) {
                            got.push_back(&t);
                        }
                        t.linked.push_back({moved_[k], links});
                    }
                }
                in_parallel(got.size(), [&](std::size_t k) {
                    touch(got[k]);
                    for (const Touched::Reading& r : got[k]->linked) {
                        got[k]->reads.emplace(r.sender->cell, r);
                    }
                    got[k]->linked.clear();
                });
            }

            // The increments before this wave belong to another transport.
            void forget() {
                fixed_since_ = wave_;
                proven_ = 0;
                const Cells cells = all();
                in_parallel(cells.size(), [&](std::size_t k) { cells[k]->forget_before(wave_); });
            }

            static bool passes_from_entries(const Touched& t, const CellDemand& now) {
                for (std::size_t i = 0; i < t.relation.size(); ++i) {
                    if (t.relation[i] >= 0 && any(now.in[i])) {
                        return true;
                    }
                }
                return false;
            }

            // Whether nothing of this wave is passed on: no later wave has an increment.
            bool nothing_passes() const {
                return std::none_of(moved_.begin(), moved_.end(), [&](const Touched* t) {
                    bool passes = !t->next.empty();
                    const CellDemand* now = t->in(wave_);
                    passes = passes || (now && passes_from_entries(*t, *now));
                    return passes;
                });
            }

            // The largest ratio, over the coordinates and channels whose demand can come to an in-entry, of the
            // increments of the last `window` waves to those of the window before; infinite where one of them is
            // not below 1, and then no other is looked for.
            Real largest_ratio(int window, const Cells& cells) const {
                std::vector<Real> of(cells.size());
                std::atomic<bool> proven{true};
                in_parallel(cells.size(), [&](std::size_t k) {
                    const Touched& t = *cells[k];
                    const std::vector<const CellDemand*> now = t.window(wave_, window),
                                                         earlier = t.window(wave_ - window, window);
                    const auto part = [&](auto&& of_demand) {
                        const std::vector<Colour>& measure = of_demand(t.measure);
                        for (std::size_t first = 0; first < measure.size() && proven; first += STRETCH) {
                            const std::size_t n = std::min(STRETCH, measure.size() - first);
                            std::array<Colour, STRETCH> sum_now{}, sum_earlier{};
                            for (const CellDemand* d : now) {
                                for (std::size_t j = 0; j < n; ++j) {
                                    add_to(&sum_now[j], of_demand(*d)[first + j]);
                                }
                            }
                            for (const CellDemand* d : earlier) {
                                for (std::size_t j = 0; j < n; ++j) {
                                    add_to(&sum_earlier[j], of_demand(*d)[first + j]);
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
                    for (std::size_t s = 0; s < t.measure.sets.size(); ++s) {
                        part([s](const CellDemand& d) -> const std::vector<Colour>& { return d.sets[s]; });
                    }
                });
                return !proven ? INF : of.empty() ? Real(0) : *std::max_element(of.begin(), of.end());
            }

            // What is held once `factor` times the increments of the last `window` waves, the most that is
            // still to come, is added to the demand.
            Held held_with(int window, Real factor) {
                const Cells cells = all();
                std::vector<Held> of(cells.size());
                in_parallel(cells.size(), [&](std::size_t k) {
                    const Touched& t = *cells[k];
                    if (!t.joined) {
                        Colour rest{};
                        for (const Touched::Brought& b : t.brought) {
                            add_to(&rest, b.wave > wave_ - window ? factor * b.to_whole : Colour{});
                        }
                        of[k].rest = largest(rest);
                        of[k].largest = of[k].sum = largest(t.whole + rest);
                        return;
                    }
                    const bool more = factor > 0 && !t.past.empty();
                    CellDemand rest, with_rest;
                    if (more) {
                        rest = no_demand(*t.asset);
                        for (const CellDemand* d : t.window(wave_, window)) {
                            over([](Colour& sum, const Colour& c) { add_to(&sum, c); }, rest, *d);
                        }
                        with_rest = t.demand;
                        const Real stop = numerics().solve_stop;
                        over(
                            [&](Colour& r, Colour& w, const Colour& now, const Colour& m) {
                                r = factor * r;
                                add_to(&w, r);
                                for (int h = 0; h < 3; ++h) {
                                    of[k].settled = of[k].settled && (r[h] <= stop * now[h] || !(m[h] > 0));
                                }
                            },
                            rest, with_rest, t.demand, t.measure);
                        for (std::size_t f = 0; f < t.asked.size(); ++f) {
                            of[k].rest = std::max(of[k].rest, largest(t.on_face(f, rest)));
                        }
                    }
                    for (const Touched::Part& p : more ? t.parts_with(with_rest) : t.parts) {
                        of[k].largest = std::max(of[k].largest, p.compared);
                        of[k].sum += p.held;
                    }
                });
                Held sum;
                for (const Held& h : of) {
                    sum.take(h);
                }
                return sum;
            }

            // The end of section 6. A window W with W_n <= r W_(n - L), r < 1, leaves at most r / (1 - r) W_n.
            // The windows are tried from the shortest, each twice the last, up to twice the first that proves
            // something: one shorter than a round trip of the demand never does.
            bool ended() {
                std::vector<Held> bounds;
                if (nothing_passes()) {
                    region_.ratios.push_back(0);
                    bounds.push_back(held_with(0, 0));
                } else {
                    Cells recent = all();
                    std::erase_if(recent, [](const Touched* t) { return t->past.empty(); });
                    Real shown = INF;
                    for (int window = std::max(1, proven_);
                         2 * window <= wave_ - fixed_since_ + 1 && (proven_ == 0 || window <= 2 * proven_);
                         window *= 2) {
                        const Real ratio = largest_ratio(window, recent);
                        if (ratio < 1) {
                            proven_ = proven_ == 0 ? window : proven_;
                            shown = window == proven_ ? ratio : shown;
                            bounds.push_back(held_with(window, ratio / (1 - ratio)));
                        }
                    }
                    region_.ratios.push_back(shown);
                }
                return little_held(bounds);
            }

            // Whether one of the bounds of what is held asks nothing at the price and is little enough in all.
            bool little_held(const std::vector<Held>& bounds) {
                for (const Held& h : bounds) {
                    const bool asks_nothing = h.largest <= price_ && (price_ > 0 || h.settled);
                    if (asks_nothing && (h.sum <= most_held() || !(price_ > 0))) {
                        region_.rest = h.rest;
                        region_.held = h.sum;
                        return true;
                    }
                }
                return false;
            }

            Real most_held() const { return counts_.held_most * region_.reads; }

            // Halves the price until what is held on faces and cells that stay under it is little enough: demand
            // only grows, so without another face or cell that sum does not fall. All the halvings that the
            // demand of this wave asks for are taken at once. Whether the price fell.
            bool lower_price() {
                const auto stays = [&] {
                    Real sum = 0;
                    for (const auto& [number, t] : cells_) {
                        for (const Touched::Part& p : t.parts) {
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

            // The increments of the next wave from those of this one, and from nothing else.
            void pass_on() {
                in_parallel(moved_.size(), [&](std::size_t k) {
                    const CellDemand* now = moved_[k]->in(wave_);
                    if (now && passes_from_entries(*moved_[k], *now)) {
                        moved_[k]->sending = wave_;
                    }
                });
                // The senders in the order of their numbers; their increments of this wave are only read here.
                const Cells cells = all();
                const int next = wave_ + 1;
                std::vector<char> gets(cells.size());
                std::vector<long> done(cells.size());
                in_parallel(cells.size(), [&](std::size_t k) {
                    Touched& t = *cells[k];
                    gets[k] = !t.next.empty() || std::any_of(t.reads.begin(), t.reads.end(), [&](const auto& r) {
                        return r.second.sender->sending == wave_;
                    });
                    if (!gets[k]) {
                        return;
                    }
                    if (t.joined) {
                        t.coming = t.blank();
                        if (!t.next.empty()) {
                            t.coming.sets.swap(t.next);
                            t.next.clear();
                        }
                    }
                    Colour brought{};
                    for (const auto& [sender, reading] : t.reads) {
                        if (reading.sender->sending != wave_) {
                            continue;
                        }
                        const std::vector<Colour>& from = reading.sender->in(wave_)->in;
                        done[k] += reading.links->count();
                        if (t.joined) {
                            reading.links->pass(from, &t.coming);
                        } else {
                            add_to(&brought, reading.links->pass(from, t.measure, &t.demand));
                        }
                    }
                    if (!t.joined) {
                        t.came_first = t.came_first < 0 ? next : t.came_first;
                        t.brought.push_front({next, brought});
                        add_to(&t.whole, brought);
                    }
                });
                moved_.clear();
                for (std::size_t k = 0; k < cells.size(); ++k) {
                    region_.multiply_adds += done[k];
                    if (gets[k]) {
                        moved_.push_back(cells[k]);
                    }
                }
                // Two of the longest windows that are still compared are kept.
                const int oldest = proven_ > 0 ? next - 4 * proven_ + 1 : fixed_since_;
                in_parallel(cells.size(), [&](std::size_t k) {
                    Touched& t = *cells[k];
                    t.forget_before(oldest);
                    if (gets[k] && t.joined) {
                        over([](Colour& sum, const Colour& c) { add_to(&sum, c); }, t.demand, t.coming);
                        t.past.push_front({next, std::move(t.coming)});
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
                                         std::to_string(counts_.max_waves) + "; the last ratios:" + last);
            }

            // The region as it stands, once counts.still_waves waves in a row have changed nothing of it.
            void hand_over_once() {
                const std::pair<std::size_t, std::size_t> size{region_.cells.size(), relations_.size()};
                still_ = size == size_before_ && !price_fell_ ? still_ + 1 : 0;
                size_before_ = size;
                if (!stands_still_ || still_ < counts_.still_waves || told_) {
                    return;
                }
                Region region;
                region.cells = region_.cells;
                region.joined = region_.joined;
                region.waves = wave_;
                const Cells cells = all();
                std::vector<Told> told(cells.size());
                in_parallel(cells.size(), [&](std::size_t k) {
                    told[k] = told_of(*cells[k]);
                    told[k].demand = cells[k]->demand;
                });
                for (std::size_t k = 0; k < cells.size(); ++k) {
                    put(cells[k]->cell, std::move(told[k]), &region);
                }
                region.stopped.clear();
                handed_over_ = relations_.size();
                told_ = true;
                stands_still_(std::move(region));
            }

            // What a region says of one cell.
            struct Told {
                std::vector<Face> asked;
                std::vector<std::pair<Face, Real>> stopped;
                std::map<Port, Relation> relations;
                CellDemand demand;
            };

            // All but the demand; of the relations those that were not handed over before, which are moved.
            Told told_of(const Touched& t) {
                Told told;
                for (std::size_t f = 0; t.joined && f < t.asked.size(); ++f) {
                    const Face face{t.cell, static_cast<int>(f)};
                    const Real d = t.asked[f] ? Real(0) : largest(t.on_face(f, t.demand));
                    if (t.asked[f]) {
                        told.asked.push_back(face);
                    } else if (d > 0) {
                        told.stopped.push_back({face, d});
                    }
                }
                for (std::size_t i = 0; i < t.relation.size(); ++i) {
                    if (t.relation[i] >= 0 && static_cast<std::size_t>(t.relation[i]) >= handed_over_) {
                        told.relations.emplace_hint(told.relations.end(), Port{t.cell, static_cast<int>(i)},
                                                    std::move(relations_[static_cast<std::size_t>(t.relation[i])]));
                    }
                }
                return told;
            }

            // Behind what the region says of the cells before it.
            static void put(int cell, Told&& told, Region* region) {
                region->asked.insert(told.asked.begin(), told.asked.end());
                region->stopped.insert(told.stopped.begin(), told.stopped.end());
                while (!told.relations.empty()) {
                    region->relations.insert(region->relations.end(), told.relations.extract(told.relations.begin()));
                }
                region->demand.emplace_hint(region->demand.end(), cell, std::move(told.demand));
            }

            Region finish() {
                region_.waves = wave_;
                region_.fixed_since = fixed_since_;
                region_.price = price_;
                const Cells cells = all();
                std::vector<Told> told(cells.size());
                in_parallel(cells.size(), [&](std::size_t k) {
                    told[k] = told_of(*cells[k]);
                    told[k].demand = std::move(cells[k]->demand);
                });
                for (std::size_t k = 0; k < cells.size(); ++k) {
                    put(cells[k]->cell, std::move(told[k]), &region_);
                }
                // What the waves held is released on all threads.
                in_parallel(cells.size(), [&](std::size_t k) { *cells[k] = {}; });
                return std::move(region_);
            }

            const Transport& transport_;
            const GazeCounts& counts_;
            const StandsStill& stands_still_;
            Real price_;
            bool price_fell_ = false;
            std::map<int, Touched> cells_;
            // The cells to look at in this wave: those that got demand, or all where the price fell.
            Cells moved_;
            // Never moved: it grows while the relations made before are read.
            std::deque<Relation> relations_;
            Region region_;
            // The wave the transport last changed in, and the shortest window that has proven something since.
            int wave_ = 0, fixed_since_ = 0, proven_ = 0;
            // The cells in the solve and the relations after the last wave, the waves in a row that left both as they
            // were, and the relations handed over by then (none where nothing is asked).
            std::pair<std::size_t, std::size_t> size_before_{};
            int still_ = 0;
            std::size_t handed_over_ = 0;
            bool told_ = false;  // of the region that stood still
        };

    }  // namespace

    Region find_region(const Transport& transport, const Measurement& measurement, const GazeCounts& counts) {
        return find_region(transport, measurement, counts, StandsStill{});
    }

    Region find_region(const Transport& transport, const Measurement& measurement, const GazeCounts& counts,
                       const StandsStill& stands_still) {
        if (!(counts.price >= 0) || !(counts.held_most >= 0) || counts.max_waves < 1 || counts.still_waves < 0) {
            throw std::invalid_argument(
                "gaze: the price, what may be held and the still waves are 0 or more, and the most waves a count "
                "of 1 or more");
        }
        return Waves(transport, counts, stands_still).run(measurement);
    }

}  // namespace bolt::gaze
