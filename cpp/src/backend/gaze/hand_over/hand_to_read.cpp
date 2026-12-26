// The light of the cells in the solve in the form the read takes (docs/gaze.md 8).
#include <algorithm>
#include <exception>
#include <memory>
#include <mutex>
#include <span>
#include <stdexcept>
#include <string>

#include "bolt/backend/gaze/gaze.hpp"
#include "bolt/backend/gaze/row.hpp"
#include "bolt/backend/read/inputs.hpp"
#include "../in_parallel.hpp"
#include "../demand/operator_levels.hpp"

namespace bolt::gaze {

    namespace {

        using Sets = std::vector<std::vector<Colour>>;

        // The light of one cell, by its own numbering, complete: what its callbacks are given.
        struct Held {
            // What arrives; what is sent on, reflected, passed and emitted; the private unknowns with the
            // cell's own emission.
            std::vector<Colour> in, out;
            Sets sets;
            // What the lines of sources without extent laid on the private unknowns, after the response and
            // before it.
            Sets laid, incident;
            // The same two of the light that the cell's own sharp surfaces turned onto them.
            Sets turned, turned_incident;
            // 1 where an unknown holds no light. The waves only add, so nothing in the solve can light it.
            std::vector<char> dark_in;
            std::vector<std::vector<char>> dark_sets;
            Sets nothing;
        };

        // The blocks that hold the light a cell's sharp surfaces turn (add_turned) stand in `broad` behind those of
        // the cell's own part, which are all but the KEPT ones and the rows of the read.
        std::size_t own_blocks(const Asset& asset) {
            std::size_t count = 0;
            for (const Block& b : asset.bound.field.blocks) {
                count += b.arrival != Arrival::KEPT && b.from.kind != SetKind::PRODUCT && b.to.kind != SetKind::PRODUCT;
            }
            return count;
        }

        // What `in` on the in-entries has turned onto the private unknowns, after the response and before it.
        void turn(const Asset& asset, const std::vector<Colour>& in, Sets* turned, Sets* incident) {
            const std::vector<Block>& blocks = asset.rings.empty() ? asset.broad.blocks : asset.turned;
            for (std::size_t b = asset.rings.empty() ? own_blocks(asset) : 0; b < blocks.size(); ++b) {
                if (blocks[b].to.kind == SetKind::PRIVATE) {
                    apply_block(blocks[b], in, (*turned)[static_cast<std::size_t>(blocks[b].to.index)]);
                }
            }
            for (std::size_t s = 0; s < asset.turned_incident.size(); ++s) {
                const RowTable& table = asset.turned_incident[s];
                for (std::size_t k = 0; k + 1 < table.start.size(); ++k) {
                    Colour& to = (*incident)[s][k];
                    for (int at = table.start[k]; at < table.start[k + 1]; ++at) {
                        const std::size_t t = static_cast<std::size_t>(at);
                        to = to + table.vals[t] * in[static_cast<std::size_t>(table.cols[t])];
                    }
                }
            }
        }

        char dark(Colour c) {
            return c.x == 0 && c.y == 0 && c.z == 0 ? 1 : 0;
        }

        void add(std::vector<Colour>* to, const std::vector<Colour>& from) {
            for (std::size_t k = 0; k < from.size(); ++k) {
                (*to)[k] = (*to)[k] + from[k];
            }
        }

        void add(Sets* to, const Sets& from) {
            for (std::size_t s = 0; s < from.size(); ++s) {
                add(&(*to)[s], from[s]);
            }
        }

        void mark_dark(Held* h) {
            for (const Colour c : h->in) {
                h->dark_in.push_back(dark(c));
            }
            for (const std::vector<Colour>& set : h->sets) {
                h->dark_sets.emplace_back();
                for (const Colour c : set) {
                    h->dark_sets.back().push_back(dark(c));
                }
            }
        }

        Held held_by(const Asset& asset, const CellLight& light, const CellSource* source) {
            Held h;
            h.in.resize(static_cast<std::size_t>(asset.entries.in_count()));
            h.out.resize(static_cast<std::size_t>(asset.entries.out_count()));
            for (const PrivateSet& set : asset.broad.sets) {
                h.nothing.emplace_back(static_cast<std::size_t>(set.count));
            }
            h.sets = h.laid = h.incident = h.turned = h.turned_incident = h.nothing;
            add(&h.in, light.in);
            add(&h.out, light.out);
            add(&h.out, light.through);
            add(&h.sets, light.sets);
            add(&h.out, asset.emitted_out);
            add(&h.sets, asset.emitted_private);
            for (std::size_t c = 0; c < SOLVED; ++c) {
                add(&h.laid, asset.own_landed[c]);
                add(&h.incident, asset.own_incident[c]);
            }
            if (source != nullptr) {
                add(&h.laid, source->sets);
                add(&h.incident, source->incident);
            }
            turn(asset, h.in, &h.turned, &h.turned_incident);
            mark_dark(&h);
            return h;
        }

        template <class T> std::vector<std::span<const T>> spans(const std::vector<std::vector<T>>& sets) {
            return {sets.begin(), sets.end()};
        }

        // The cell's callbacks of one time, each given what it takes.
        void run_callbacks(const UnifiedCell& cell, CallbackWhen when, const Held& h,
                           std::map<std::string, std::vector<Colour>>* products) {
            for (const auto& [name, item] : cell.callbacks.items) {
                if (item.when != when) {
                    continue;
                }
                CellVectors v;
                v.products = products;
                for (const CallbackTakes t : item.takes) {
                    switch (t) {
                        case CallbackTakes::OUT_FIELD:
                            v.out_field = h.out;
                            break;
                        case CallbackTakes::IN_FIELD:
                            v.in_field = h.in;
                            break;
                        case CallbackTakes::PRIVATE_SOLUTIONS:
                            v.private_solutions = spans(h.sets);
                            break;
                        case CallbackTakes::RIGHT_HAND_SIDES:
                            v.right_hand_sides = spans(h.laid);
                            break;
                        // The light that lines of the cell's own response landed: the full solve has it in its
                        // relation, the gaze in the cell's asset.
                        case CallbackTakes::RELATION_LANDED:
                            v.relation_landed = spans(h.turned);
                            break;
                        case CallbackTakes::RELATION_INCIDENT:
                            v.relation_incident = spans(h.turned_incident);
                            break;
                        case CallbackTakes::INCIDENT:
                            v.incident = spans(h.incident);
                            break;
                        case CallbackTakes::DARK:
                            v.dark_in = h.dark_in;
                            v.dark_private = spans(h.dark_sets);
                            break;
                    }
                }
                item.run(v);
                for (const std::string& product : item.products) {
                    if (!products->count(product)) {
                        throw std::runtime_error("gaze: callback '" + name + "' did not make its product '" + product +
                                                 "'");
                    }
                }
            }
        }

        // Of a cell in the solve, the light radiance 1 brings to the unknowns that nothing asked for and nothing lit:
        // on the in-entries, the private unknowns and the out-entries (what they send on). An unknown that was asked
        // and is dark is known to be dark. False: there is none.
        struct Open {
            std::vector<Colour> in, out;
            Sets sets;
        };
        bool open_of(const Asset& asset, const Held& h, const CellDemand* demand, Open* open) {
            bool any = false;
            const auto take = [&any](const std::vector<Colour>* asked, const std::vector<Colour>& light,
                                     const auto& at_one, std::vector<Colour>* to) {
                to->assign(light.size(), Colour{});
                for (std::size_t k = 0; k < light.size(); ++k) {
                    if ((asked == nullptr || dark((*asked)[k])) && dark(light[k])) {
                        (*to)[k] = at_one(k);
                        any = any || !dark((*to)[k]);
                    }
                }
            };
            const Colour one{1, 1, 1};
            take(
                demand ? &demand->in : nullptr, h.in, [&](std::size_t i) { return asset.entries.in_measure[i] * one; },
                &open->in);
            open->sets.resize(h.sets.size());
            for (std::size_t s = 0; s < h.sets.size(); ++s) {
                take(
                    demand ? &demand->sets[s] : nullptr, h.sets[s],
                    [&](std::size_t k) { return asset.private_measure[s][k]; }, &open->sets[s]);
            }
            std::vector<Colour> asked_out(h.out.size());
            if (demand != nullptr) {
                add(&asked_out, demand->out);
                add(&asked_out, demand->through);
            }
            take(
                &asked_out, h.out,
                [&](std::size_t j) {
                    return asset.entries.out_measure[j] * (asset.reflected_share[j] + asset.through_share[j] * one);
                },
                &open->out);
            return any;
        }

        // The same of every element of the products the cell can say on its unknowns: what the element would hold.
        void open_products(const Asset& asset, const Open& open, const std::map<std::string, std::vector<Colour>>& made,
                           std::map<std::string, std::vector<Colour>>* products) {
            int index = 0;
            for (const auto& [name, item] : asset.bound.callbacks.items) {
                for (std::size_t p = 0; p < item.products.size(); ++p, ++index) {
                    const auto found = made.find(item.products[p]);
                    RowReceiver trial;
                    if (!item.row || found == made.end() || found->second.empty() ||
                        !item.row(static_cast<int>(p), 0, Colour{1, 1, 1}, trial)) {
                        continue;
                    }
                    std::vector<Colour>& to = (*products)[item.products[p]];
                    to.resize(found->second.size());
                    for (std::size_t e = 0; e < to.size(); ++e) {
                        const Unknown element{{SetKind::PRODUCT, index}, static_cast<int>(e)};
                        const EventRow row = row_on_unknowns(asset.bound, asset, {{element, Colour{1, 1, 1}}});
                        for (const auto& [u, weight] : row.on) {
                            const std::size_t k = static_cast<std::size_t>(u.index);
                            to[e] = to[e] + weight * (u.set.kind == SetKind::IN
                                                          ? open.in[k]
                                                          : open.sets[static_cast<std::size_t>(u.set.index)][k]);
                        }
                    }
                }
            }
        }

        // A cell with no light at all.
        Held nothing_in(const Asset& asset) {
            Held h;
            h.in.resize(static_cast<std::size_t>(asset.entries.in_count()));
            h.out.resize(static_cast<std::size_t>(asset.entries.out_count()));
            for (const PrivateSet& set : asset.broad.sets) {
                h.nothing.emplace_back(static_cast<std::size_t>(set.count));
            }
            h.sets = h.laid = h.incident = h.turned = h.turned_incident = h.nothing;
            return h;
        }

        // What the Flight read takes of a cell (docs/implementation/solve.md 6): the cell's own callback on the light
        // `h` in the place of all light. Which states are open is not said yet. Whether the record is given depends on
        // the cell and not on the light.
        front::Complement::Cell scattered_products(const Asset& asset, const Held& h) {
            front::Complement::Cell out;
            const Abilities& abilities = asset.bound.abilities;
            if (!abilities.has(Ability::FLIGHT_PARTITION)) {
                return out;
            }
            std::map<std::string, std::vector<Colour>> products;
            run_callbacks(asset.bound, CallbackWhen::AFTER_SOLVE, h, &products);
            const auto arriving = products.find("arrival_field"), slopes = products.find("slopes");
            if (arriving == products.end() || slopes == products.end() || arriving->second.empty() ||
                slopes->second.size() != 2 * arriving->second.size()) {
                return out;
            }
            out.given = true;
            out.arriving = std::move(arriving->second);
            out.slopes = std::move(slopes->second);
            if (abilities.directional_landed) {
                // (Asked with no light it says whether the cell has a side of squares at all.)
                const std::vector<Colour> none(h.sets.empty() ? 0 : h.sets.front().size());
                if (!abilities.directional_landed(none).empty()) {
                    out.leaving = std::move(products["leaving_landed"]);
                }
            }
            return out;
        }

        // The rows of the record's states ("arrival_field") on the cell's unknowns, made once for the asset; none where
        // the cell cannot say them.
        const LazyLevels::Rows& record_rows(const Asset& asset, std::size_t states) {
            std::call_once(asset.levels->once_record, [&] {
                LazyLevels::Rows& rows = asset.levels->record;
                int index = 0;
                for (const auto& [name, item] : asset.bound.callbacks.items) {
                    for (std::size_t p = 0; p < item.products.size(); ++p, ++index) {
                        RowReceiver trial;
                        if (item.products[p] != "arrival_field" || !item.row || states == 0 ||
                            !item.row(static_cast<int>(p), 0, Colour{1, 1, 1}, trial)) {
                            continue;
                        }
                        rows.start.push_back(0);
                        for (std::size_t e = 0; e < states; ++e) {
                            const Unknown element{{SetKind::PRODUCT, index}, static_cast<int>(e)};
                            for (const auto& [u, weight] :
                                 row_on_unknowns(asset.bound, asset, {{element, Colour{1, 1, 1}}}).on) {
                                rows.set.push_back(u.set.kind == SetKind::IN ? -1 : u.set.index);
                                rows.index.push_back(u.index);
                                rows.weight.push_back(weight);
                            }
                            rows.start.push_back(rows.index.size());
                        }
                    }
                }
                rows.set.shrink_to_fit();
                rows.index.shrink_to_fit();
                rows.weight.shrink_to_fit();
            });
            return asset.levels->record;
        }

        // By arriving state of the record that `h` gave, whether it is open (front::Complement::Cell::open); empty:
        // none is. `demand`: the cell's; `of_asked`: that on the faces asked alone, for another face that received some
        // holds its direct light only, and what is made for the larger part of its entries and holds no scattered light
        // is not known to have none. Light only shuts a state: what is lit in `h` leaves the sums, whose terms are
        // never negative. So with no light in `h` every state is named that is open with some.
        std::vector<char> open_states(const Asset& asset, const Held& h, const std::vector<Colour>& arriving,
                                      const CellDemand* demand, const CellDemand* of_asked) {
            // What radiance 1 on the unknowns that `wanted` does not cover and that are dark in `held` brings to each
            // state.
            const LazyLevels::Rows& rows = record_rows(asset, arriving.size());
            const auto lacks = [&](const Held& held, const CellDemand* wanted) {
                Open open;
                std::vector<Colour> states(arriving.size());
                if (!open_of(asset, held, wanted, &open)) {
                    return states;
                }
                for (std::size_t e = 0; e + 1 < rows.start.size(); ++e) {
                    for (std::size_t k = rows.start[e]; k < rows.start[e + 1]; ++k) {
                        const std::vector<Colour>& on =
                            rows.set[k] < 0 ? open.in : open.sets[static_cast<std::size_t>(rows.set[k])];
                        states[e] = states[e] + rows.weight[k] * on[static_cast<std::size_t>(rows.index[k])];
                    }
                }
                return states;
            };
            const std::vector<Colour> unasked = lacks(h, demand), stopped = lacks(h, of_asked),
                                      whole = lacks(nothing_in(asset), nullptr);
            const auto sum = [](Colour c) { return c.x + c.y + c.z; };
            std::vector<char> open;
            for (std::size_t j = 0; j < arriving.size(); ++j) {
                const bool mostly = 2 * sum(stopped[j]) > sum(whole[j]);
                open.push_back(!dark(unasked[j]) || (dark(arriving[j]) && mostly) ? 1 : 0);
            }
            if (std::none_of(open.begin(), open.end(), [](char o) { return o != 0; })) {
                open.clear();
            }
            return open;
        }

        // The demand of a cell on its asked faces alone.
        CellDemand on_asked_faces(const Asset& asset, int cell, const Region& region, const CellDemand& demand) {
            CellDemand out = demand;
            for (std::size_t i = 0; i < out.in.size(); ++i) {
                const int piece = asset.entries.in_ref[i].piece;
                const int face = asset.entries.pieces[static_cast<std::size_t>(piece)].face;
                if (region.asked.count({cell, face}) == 0) {
                    out.in[i] = {};
                }
            }
            return out;
        }

        // The record of a cell from the light that `h` holds, with its open states.
        front::Complement::Cell record_of(const Asset& asset, int cell, const Region& region, const Held& h) {
            front::Complement::Cell out = scattered_products(asset, h);
            if (!out.given) {
                return out;
            }
            const auto found = region.demand.find(cell);
            if (found == region.demand.end()) {
                out.open = open_states(asset, h, out.arriving, nullptr, nullptr);
            } else {
                const CellDemand of_asked = on_asked_faces(asset, cell, region, found->second);
                out.open = open_states(asset, h, out.arriving, &found->second, &of_asked);
            }
            return out;
        }

        // The scattered light of a cell. Of the lines of sources without extent it holds what a read cannot find again;
        // D and T the read measures itself.
        Held scattered_light(const Asset& asset, const Arrived& arrived) {
            Held h = nothing_in(asset);
            h.in = arrived.in[SCATTERED];
            h.in.resize(static_cast<std::size_t>(asset.entries.in_count()));
            h.sets = arrived.leaving;
            for (std::size_t s = 0; s < arrived.incident[SCATTERED].size(); ++s) {
                add(&h.incident[s], arrived.incident[SCATTERED][s]);
            }
            for (std::size_t s = 0; s < arrived.landed[SCATTERED].size(); ++s) {
                add(&h.laid[s], arrived.landed[SCATTERED][s]);
            }
            turn(asset, h.in, &h.turned, &h.turned_incident);
            mark_dark(&h);
            return h;
        }

        // The light of one cell as the frame holds it: an unknown of a block asks its block.
        class LitCell : public CellSolution {
        public:
            LitCell(const Asset& asset, const Light& light, int cell) : asset_(asset) {
                const auto found = light.cells.find(cell);
                light_ = found == light.cells.end() ? nullptr : &found->second;
                const auto blocks = light.blocks.find(cell);
                if (blocks != light.blocks.end()) {
                    at_ = blocks->second.get();
                    levels_ = &levels_of(asset);
                }
            }
            Colour in(int i) const override {
                return light_ == nullptr ? Colour{}
                       : at_ == nullptr  ? light_->in[static_cast<std::size_t>(i)]
                                         : of_block(levels_->in, at_->in, light_->in, i);
            }
            Colour out(int j) const override {
                const auto k = static_cast<std::size_t>(j);
                Colour sum{};
                if (light_ != nullptr && at_ == nullptr) {
                    sum = light_->out[k] + light_->through[k];
                } else if (light_ != nullptr) {
                    sum = of_block(levels_->out, at_->out, light_->out, j) +
                          of_block(levels_->out, at_->out, light_->through, j);
                }
                return asset_.emitted_out.empty() ? sum : sum + asset_.emitted_out[k];
            }
            Colour held(int set, int unknown) const override {
                const auto s = static_cast<std::size_t>(set), k = static_cast<std::size_t>(unknown);
                Colour sum{};
                if (light_ != nullptr) {
                    sum = at_ == nullptr ? light_->sets[s][k]
                                         : of_block(levels_->sets[s], at_->sets[s], light_->sets[s], unknown);
                }
                return s < asset_.emitted_private.size() && !asset_.emitted_private[s].empty()
                           ? sum + asset_.emitted_private[s][k]
                           : sum;
            }

        private:
            static Colour of_block(const PlaceTree& tree, const AtCut::Places& at, const std::vector<Colour>& x,
                                   int k) {
                Colour share{};
                const int slot = at.find(tree, k, &share);
                return share * x[static_cast<std::size_t>(slot)];
            }

            const Asset& asset_;
            const CellLight* light_ = nullptr;
            const AtCut* at_ = nullptr;
            const OperatorLevels* levels_ = nullptr;
        };

        // What radiance 1 on the unknowns nothing asked for brings to those of a cell.
        class OpenCell : public CellSolution {
        public:
            explicit OpenCell(Open&& open) : open_(std::move(open)) {}
            Colour in(int i) const override { return open_.in[static_cast<std::size_t>(i)]; }
            Colour out(int j) const override { return open_.out[static_cast<std::size_t>(j)]; }
            Colour held(int set, int unknown) const override {
                return open_.sets[static_cast<std::size_t>(set)][static_cast<std::size_t>(unknown)];
            }

        private:
            Open open_;
        };

    }  // namespace

    Handed hand_to_read(World& world, const Frame& frame) {
        Handed out = hand_cells(world, frame.region);
        hand_light(world, frame, nullptr, &out);
        return out;
    }

    Handed hand_cells(World& world, const Region& region) {
        const std::size_t count = static_cast<std::size_t>(world.carrier().count());
        const std::vector<int>& cells = region.cells;
        Handed out;
        out.known.assign(count, ReadInputs::NOT_KNOWN);
        out.scene.cell_entries.resize(count);
        EntryNumbering& num = out.scene.numbering;
        num.in_first.assign(count, 0);
        num.out_first.assign(count, 0);
        num.private_first.resize(count);
        std::vector<const Asset*> assets;
        // The unknowns in the scene's numbering: of every cell its in-entries, then its out-entries.
        for (const int c : cells) {
            const Asset& asset = world.asset(c);
            assets.push_back(&asset);
            out.known[static_cast<std::size_t>(c)] = ReadInputs::KNOWN;
            num.in_first[static_cast<std::size_t>(c)] = num.entry_count;
            num.entry_count += asset.entries.in_count();
            num.out_first[static_cast<std::size_t>(c)] = num.entry_count;
            num.entry_count += asset.entries.out_count();
        }
        out.bound.resize(cells.size());
        in_parallel(cells.size(), [&](std::size_t k) {
            out.bound[k] = assets[k]->bound;
            out.bound[k].placement = world.cell(cells[k]).placement;
            out.scene.cell_entries[static_cast<std::size_t>(cells[k])] = assets[k]->entries;
        });
        for (const int c : world.held()) {
            if (out.known[static_cast<std::size_t>(c)] == ReadInputs::NOT_KNOWN) {
                out.passed.emplace_back(c, world.asset(c).bound);
                out.passed.back().second.placement = world.cell(c).placement;
            }
        }
        num.unknown_count = num.entry_count;
        for (std::size_t k = 0; k < cells.size(); ++k) {
            for (const PrivateSet& set : assets[k]->broad.sets) {
                num.private_first[static_cast<std::size_t>(cells[k])].push_back(num.unknown_count);
                num.unknown_count += set.count;
            }
        }
        return out;
    }

    void hand_light(World& world, const Frame& frame, const std::vector<char>* wanted, Handed* handed,
                    const std::vector<char>* apart) {
        Handed& out = *handed;
        const std::size_t count = static_cast<std::size_t>(world.carrier().count());
        std::vector<int> cells;
        std::vector<const Asset*> assets;
        for (const int c : frame.region.cells) {
            cells.push_back(c);
            assets.push_back(&world.asset(c));
        }
        FieldSolution& solution = out.solution;
        solution.products.resize(count);
        solution.by_cell.resize(count);
        out.unanswered.by_cell.resize(count);
        out.unanswered.products.resize(count);
        out.complement.cells.resize(frame.history ? count : 0);
        std::exception_ptr failure;
#pragma omp parallel for schedule(dynamic, 1)
        for (std::size_t k = 0; k < cells.size(); ++k) {
            try {
                const std::size_t c = static_cast<std::size_t>(cells[k]);
                solution.by_cell[c] = std::make_shared<const LitCell>(*assets[k], frame.light, cells[k]);
                if (wanted != nullptr && (*wanted)[c] == 0) {
                    continue;
                }
                const auto source = frame.sources.laid.find(cells[k]);
                const CellLight light = light_on(*assets[k], frame.light, cells[k]);
                const Held h =
                    held_by(*assets[k], light, source == frame.sources.laid.end() ? nullptr : &source->second);
                // The bound cell; what it does before a solve was done when its asset was made.
                run_callbacks(assets[k]->bound, CallbackWhen::AFTER_SOLVE, h, &solution.products[c]);
                const auto found = frame.region.demand.find(cells[k]);
                const CellDemand* const demand = found == frame.region.demand.end() ? nullptr : &found->second;
                if (frame.history && (apart == nullptr || (*apart)[c] != 0)) {
                    out.complement.cells[c] =
                        record_of(*assets[k], cells[k], frame.region,
                                  scattered_light(*assets[k], arrived_in(*assets[k], frame, cells[k], light)));
                }
                Open open;
                if (!open_of(*assets[k], h, demand, &open)) {
                    continue;
                }
                out.known[c] = ReadInputs::PARTLY_KNOWN;
                open_products(*assets[k], open, solution.products[c], &out.unanswered.products[c]);
                out.unanswered.by_cell[c] = std::make_shared<const OpenCell>(std::move(open));
            } catch (...) {
#pragma omp critical(bolt_gaze_hand_failure)
                if (!failure) {
                    failure = std::current_exception();
                }
            }
        }
        if (failure) {
            std::rethrow_exception(failure);
        }
    }

    front::ScatteredBefore scattered_before(World& world, const Region& region) {
        front::ScatteredBefore out;
        const auto count = static_cast<std::size_t>(world.carrier().count());
        out.given.resize(count);
        out.open.resize(count);
        std::vector<const Asset*> assets;
        for (const int c : region.cells) {
            assets.push_back(&world.asset(c));
        }
        in_parallel(assets.size(), [&](std::size_t k) {
            Held h = nothing_in(*assets[k]);
            mark_dark(&h);
            front::Complement::Cell of = record_of(*assets[k], region.cells[k], region, h);
            const auto c = static_cast<std::size_t>(region.cells[k]);
            out.given[c] = of.given ? 1 : 0;
            out.open[c] = std::move(of.open);
        });
        return out;
    }

}  // namespace bolt::gaze
