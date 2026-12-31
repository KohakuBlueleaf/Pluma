#include "bolt/backend/gaze/drive.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "bolt/core/numerics.hpp"
#include "drive_blocks.hpp"
#include "../demand/entry_groups.hpp"
#include "../in_parallel.hpp"
#include "../demand/waves/wave_links.hpp"
#include "../demand/waves/wave_respond.hpp"
#include "../world/asset/world_rings.hpp"

namespace bolt::gaze {

    namespace {

        constexpr Real INF = std::numeric_limits<Real>::infinity();
        // The windows of section 6 are 1, 2, 4 and 8 waves long and lie end to end; a window of one wave is
        // the increment itself. A longer one is made of the two of half its length.
        constexpr int LENGTHS = 4;
        constexpr int length_of(int k) {
            return 1 << k;
        }
        // Whether a window of the length ends with the wave, whether there is one before it, and which of a
        // cell's two sums it is.
        constexpr bool ends(int k, int wave) {
            return (wave + 1) % length_of(k) == 0;
        }
        constexpr bool has_before(int k, int wave) {
            return wave + 1 >= 2 * length_of(k);
        }
        constexpr std::size_t side_of(int k, int wave) {
            return static_cast<std::size_t>(wave / length_of(k) % 2);
        }

        // What a window brought: the largest ratio to the one before it, and the largest share of the light
        // there is, over the unknowns and channels.
        struct Compared {
            Real ratio = 0, brought = 0;
            long changing = 0;

            // The bound of what is still to come, over the light there is.
            Real rest() const { return ratio < 1 ? ratio / (1 - ratio) * brought : INF; }
            void take(const Compared& other) {
                ratio = std::max(ratio, other.ratio);
                brought = std::max(brought, other.brought);
                changing += other.changing;
            }
        };

        // Of the unknowns that are still open so few must be left that closing the others pays.
        constexpr long OPEN_SHARE = 4;

        // By unknown of a cell: 1 where it is closed, its light known well enough (docs/gaze.md 7).
        struct Closed {
            std::vector<char> in, out, through;
            std::vector<std::vector<char>> sets;
            long open = 0;
        };

        // What one wave brought to a cell's in-entries, and of it what passes on, by its history (docs/gaze.md 11).
        // Not `lit`: there is no direct and no turned light in it, all of it is scattered and stands in the
        // Increment. So the three are only made where light of sources still passes on.
        struct Apart {
            std::array<std::vector<Colour>, SOLVED> in, through;
            bool lit = false;
        };

        // One cell in the solve: what it holds, and by length of a window the sums of this one and the one
        // before.
        struct Working {
            const Asset* asset = nullptr;
            const CellSource* source = nullptr;
            // Those of its merged pieces: the links bring a group's flux to its first entry.
            EntryGroups groups;
            std::array<const CellSource*, SOLVED> source_apart{};
            // Where the waves go by blocks: the two above.
            std::array<CellSource, 1 + SOLVED> by_blocks;
            std::array<std::array<Increment, 2>, LENGTHS> windows;
            // This wave's and the last one's, where the history is kept.
            std::array<Apart, 2> apart;
            // What the sources' light sends on through the cell in the field, where that is not all of it
            // (CellSource::onward): K of it.
            std::vector<Colour> onward;
            CellLight light;
            Closed closed;
            bool touched = false;
        };

        // What one wave did, in a cell or in all.
        struct Found {
            int cells = 0;
            long unknowns = 0, multiply_adds = 0;
            std::array<Compared, LENGTHS> compared;
        };

        void add(const std::vector<Colour>& from, std::vector<Colour>* to) {
            for (std::size_t k = 0; k < from.size(); ++k) {
                (*to)[k] = (*to)[k] + from[k];
            }
        }

        // `to` a CellLight or an Increment.
        template <typename To> void add_all(const Increment& from, To* to) {
            add(from.in, &to->in);
            add(from.out, &to->out);
            add(from.through, &to->through);
            for (std::size_t s = 0; s < from.sets.size(); ++s) {
                add(from.sets[s], &to->sets[s]);
            }
        }

        // Calls f(what the increment, the light and the mask hold of one kind of unknown) for each kind.
        template <typename F> void for_each_kind(Increment* now, const CellLight& light, Closed* closed, F f) {
            f(&now->in, light.in, &closed->in);
            f(&now->out, light.out, &closed->out);
            f(&now->through, light.through, &closed->through);
            for (std::size_t s = 0; s < now->sets.size(); ++s) {
                f(&now->sets[s], light.sets[s], &closed->sets[s]);
            }
        }

        // The largest share that a part is of a whole, over the channels.
        Real largest_share(const Colour& part, const Colour& whole) {
            const auto share = [](Real a, Real b) { return a > 0 ? a / b : Real(0); };
            return std::max({share(part.x, whole.x), share(part.y, whole.y), share(part.z, whole.z)});
        }

        template <typename Light> long lit_unknowns(const Light& light) {
            const auto count = [](const std::vector<Colour>& values) {
                return static_cast<long>(
                    std::count_if(values.begin(), values.end(), [](const Colour& c) { return !is_dark(c); }));
            };
            long lit = count(light.in) + count(light.out) + count(light.through);
            for (const auto& set : light.sets) {
                lit += count(set);
            }
            return lit;
        }

        void compare(const std::vector<Colour>& now, const std::vector<Colour>& before,
                     const std::vector<Colour>& light, Compared* out) {
            const auto one = [out](Real a, Real b, Real u) {
                if (!std::isfinite(u)) {
                    throw std::runtime_error("gaze: the light of a cell is not finite");
                }
                if (a > 0) {
                    out->ratio = std::max(out->ratio, b > 0 ? a / b : INF);
                    out->brought = std::max(out->brought, a / u);
                }
            };
            const Real stop = numerics().solve_stop;
            for (std::size_t k = 0; k < now.size(); ++k) {
                out->changing +=
                    now[k].x > stop * light[k].x || now[k].y > stop * light[k].y || now[k].z > stop * light[k].z ? 1
                                                                                                                 : 0;
                one(now[k].x, before[k].x, light[k].x);
                one(now[k].y, before[k].y, light[k].y);
                one(now[k].z, before[k].z, light[k].z);
            }
        }

        Compared compare_all(const Increment& now, const Increment& before, const CellLight& light) {
            Compared out;
            compare(now.in, before.in, light.in, &out);
            compare(now.out, before.out, light.out, &out);
            compare(now.through, before.through, light.through, &out);
            for (std::size_t s = 0; s < now.sets.size(); ++s) {
                compare(now.sets[s], before.sets[s], light.sets[s], &out);
            }
            return out;
        }

        class Waves {
        public:
            Waves(const AssetOf& asset_of, const Region& region, const Sources& sources, bool history)
                : cells_(region.cells), history_(history), working_(region.cells.size()) {
                std::vector<const Asset*> assets;
                for (std::size_t k = 0; k < cells_.size(); ++k) {
                    working_[k].asset = &asset_of(cells_[k]);
                    assets.push_back(working_[k].asset);
                    const auto laid = sources.laid.find(cells_[k]);
                    working_[k].source = laid == sources.laid.end() ? nullptr : &laid->second;
                    for (std::size_t h = 0; history_ && h < SOLVED; ++h) {
                        const auto apart = sources.apart[h].find(cells_[k]);
                        working_[k].source_apart[h] = apart == sources.apart[h].end() ? nullptr : &apart->second;
                    }
                }
                links_ = links_of(assets, region);
                if (region.cuts.empty()) {
                    for (std::size_t k = 0; k < cells_.size(); ++k) {
                        working_[k].groups = groups_of(region, cells_[k], working_[k].asset->entries);
                    }
                    return;
                }
                standing_ = standing_of(assets, region);
                to_blocks(standing_, &links_);
                in_parallel(cells_.size(), [&](std::size_t k) {
                    Working& w = working_[k];
                    if (standing_[k].at->by_unknown) {
                        w.groups = groups_of(region, cells_[k], w.asset->entries);
                        return;
                    }
                    w.asset = &standing_[k].at->small;
                    std::size_t next = 0;
                    const auto take = [&](const CellSource** source) {
                        if (*source != nullptr) {
                            w.by_blocks[next] = to_blocks(standing_[k], **source);
                            *source = &w.by_blocks[next++];
                        }
                    };
                    take(&w.source);
                    for (const CellSource*& source : w.source_apart) {
                        take(&source);
                    }
                });
            }

            // One wave: every cell whose light, or whose senders' light, changed in the last one.
            Found run(int wave) {
                std::vector<Found> found(cells_.size());
                in_parallel(cells_.size(), [&](std::size_t k) {
                    found[k] = work(k, wave);
                    if (working_[k].touched) {
                        book(&working_[k], wave, &found[k]);
                    }
                });
                Found all;
                for (const Found& f : found) {
                    all.cells += f.cells;
                    all.unknowns += f.unknowns;
                    all.multiply_adds += f.multiply_adds;
                    for (std::size_t w = 0; w < all.compared.size(); ++w) {
                        all.compared[w].take(f.compared[w]);
                    }
                }
                return all;
            }

            // The unknowns that a window with the bound `factor` times what it brought leaves within `share` of
            // the light they have, and those it does not.
            struct Closing {
                long closed = 0, open = 0;
                Real rest = 0;  // the largest bound of those within, over the light there
            };
            // With `close` they are closed: no light that comes to them from now on is taken. What the last wave
            // brought them still goes on to the others.
            Closing within(int k, int wave, Real factor, Real share, bool close) {
                std::vector<Closing> found(cells_.size());
                in_parallel(cells_.size(), [&](std::size_t c) {
                    Working& w = working_[c];
                    if (!w.touched || w.closed.open == 0) {
                        return;
                    }
                    Increment& window = w.windows[static_cast<std::size_t>(k)][side_of(k, wave)];
                    for_each_kind(
                        &window, w.light, &w.closed,
                        [&](std::vector<Colour>* brought, const std::vector<Colour>& light, std::vector<char>* closed) {
                            for (std::size_t u = 0; u < brought->size(); ++u) {
                                if ((*closed)[u]) {
                                    continue;
                                }
                                const Real rest = factor * largest_share((*brought)[u], light[u]);
                                if (rest <= share) {
                                    ++found[c].closed;
                                    found[c].rest = std::max(found[c].rest, rest);
                                    (*closed)[u] = close ? 1 : 0;
                                } else {
                                    ++found[c].open;
                                }
                            }
                        });
                    if (close) {
                        w.closed.open = found[c].open;
                        // The sums of the closed unknowns are compared no more.
                        for (std::size_t length = 1; length < w.windows.size(); ++length) {
                            for (Increment& sum : w.windows[length]) {
                                for_each_kind(&sum, w.light, &w.closed,
                                              [](std::vector<Colour>* values, const std::vector<Colour>&,
                                                 std::vector<char>* closed) { leave_out(*closed, values); });
                            }
                        }
                    }
                });
                Closing all;
                for (const Closing& f : found) {
                    all.closed += f.closed;
                    all.open += f.open;
                    all.rest = std::max(all.rest, f.rest);
                }
                closing_ = closing_ || close;
                return all;
            }

            void take(Light* out) {
                std::vector<long> lit(cells_.size());
                in_parallel(cells_.size(), [&](std::size_t k) {
                    Working& w = working_[k];
                    lit[k] = w.touched ? lit_unknowns(w.light) : 0;
                });
                for (std::size_t k = 0; k < cells_.size(); ++k) {
                    if (!working_[k].touched) {
                        continue;
                    }
                    CellLight& light = working_[k].light;
                    out->unknowns_touched += lit[k];
                    out->cells.emplace(cells_[k], std::move(light));
                    if (!standing_.empty() && !standing_[k].at->by_unknown) {
                        out->blocks.emplace(cells_[k], standing_[k].at);
                    }
                }
            }

        private:
            const Increment& step(std::size_t k, int wave) const { return working_[k].windows[0][side_of(0, wave)]; }

            bool called(std::size_t k, int wave) const {
                if (wave == 0) {
                    return working_[k].source != nullptr;
                }
                return step(k, wave - 1).lit ||
                       std::any_of(links_[k].begin(), links_[k].end(), [&](const SenderLinks& from) {
                           return step(static_cast<std::size_t>(from.sender), wave - 1).lit;
                       });
            }

            void touch(Working* w) {
                if (w->touched) {
                    return;
                }
                for (auto& pair : w->windows) {
                    for (Increment& s : pair) {
                        size_to(*w->asset, &s);
                    }
                }
                w->closed.sets.resize(w->windows[0][0].sets.size());
                w->light.in = w->windows[0][0].in;
                w->light.out = w->windows[0][0].out;
                w->light.through = w->windows[0][0].through;
                w->light.sets = w->windows[0][0].sets;
                for (std::size_t h = 0; history_ && h < SOLVED; ++h) {
                    w->light.apart[h] = w->light.in;
                }
                for_each_kind(&w->windows[0][0], w->light, &w->closed,
                              [&](std::vector<Colour>* values, const std::vector<Colour>&, std::vector<char>* closed) {
                                  closed->assign(values->size(), 0);
                                  w->closed.open += static_cast<long>(values->size());
                              });
                w->touched = true;
            }

            // The light that arrives by the relations from what the senders got in the last wave.
            long receive(std::size_t k, int wave, std::vector<Colour>* in) const {
                long done = 0;
                for (const SenderLinks& from : links_[k]) {
                    const auto s = static_cast<std::size_t>(from.sender);
                    const Increment& sent = step(s, wave - 1);
                    if (!sent.lit) {
                        continue;
                    }
                    const std::vector<Colour>& through =
                        wave == 1 && !working_[s].onward.empty() ? working_[s].onward : sent.through;
                    for (const LookLink& link : from.looks) {
                        const auto j = static_cast<std::size_t>(link.from);
                        const Colour light = link.through ? sent.out[j] + through[j] : sent.out[j];
                        if (!is_dark(light)) {
                            Colour& to = (*in)[static_cast<std::size_t>(link.to)];
                            to = to + link.weight * light;
                            ++done;
                        }
                    }
                    for (const RowLink& link : from.rows) {
                        const auto j = static_cast<std::size_t>(link.from);
                        done +=
                            put(link, link.set < 0 ? sent.in[j] : sent.sets[static_cast<std::size_t>(link.set)][j], in);
                    }
                    if (wave == 1 && working_[s].source) {
                        done += read_laid(from, *working_[s].source, in);
                    }
                }
                return done + working_[k].groups.deal(in);
            }

            // Whether direct or turned light passes on to the cell in this wave.
            bool passes_to(std::size_t k, int wave) const {
                return std::any_of(links_[k].begin(), links_[k].end(), [&](const SenderLinks& from) {
                    return from.passes &&
                           working_[static_cast<std::size_t>(from.sender)].apart[side_of(0, wave - 1)].lit;
                });
            }

            // What `receive` brings, by its history: what is read of a broad response is scattered, what passes keeps
            // its own. The sums are apart from those of `receive`, so that the three hold it to account.
            void receive_apart(std::size_t k, int wave, std::array<std::vector<Colour>, SOLVED>* in) const {
                std::vector<Colour>& scattered = (*in)[SCATTERED];
                for (const SenderLinks& from : links_[k]) {
                    const auto s = static_cast<std::size_t>(from.sender);
                    const Increment& sent = step(s, wave - 1);
                    if (!sent.lit) {
                        continue;
                    }
                    const Apart& apart = working_[s].apart[side_of(0, wave - 1)];
                    for (const LookLink& link : from.looks) {
                        const auto j = static_cast<std::size_t>(link.from), i = static_cast<std::size_t>(link.to);
                        scattered[i] = scattered[i] + link.weight * sent.out[j];
                        if (link.through && !apart.lit) {
                            scattered[i] = scattered[i] + link.weight * sent.through[j];
                        }
                        for (std::size_t h = 0; link.through && apart.lit && h < SOLVED; ++h) {
                            (*in)[h][i] = (*in)[h][i] + link.weight * apart.through[h][j];
                        }
                    }
                    for (const RowLink& link : from.rows) {
                        const auto j = static_cast<std::size_t>(link.from);
                        put(link, link.set < 0 ? sent.in[j] : sent.sets[static_cast<std::size_t>(link.set)][j],
                            &scattered);
                    }
                    if (wave == 1 && working_[s].source) {
                        read_laid(from, *working_[s].source, &scattered);
                    }
                }
                for (std::vector<Colour>& part : *in) {
                    working_[k].groups.deal(&part);
                }
            }

            // One wave of a cell by its history; `now` is what work() made of it.
            long work_apart(std::size_t k, int wave, const Increment& now) {
                Working& w = working_[k];
                if (wave > 0 && !passes_to(k, wave)) {
                    add(now.in, &w.light.apart[SCATTERED]);
                    return 0;
                }
                Apart& apart = w.apart[side_of(0, wave)];
                for (std::size_t h = 0; h < SOLVED; ++h) {
                    apart.in[h].resize(now.in.size());
                    apart.through[h].resize(now.through.size());
                }
                apart.lit = true;
                if (wave > 0) {
                    receive_apart(k, wave, &apart.in);
                }
                for (std::size_t h = 0; wave == 0 && h < SOLVED; ++h) {
                    if (w.source_apart[h]) {
                        add(w.source_apart[h]->in, &apart.in[h]);
                    }
                }
                if (!any_light(apart.in[DIRECT]) && !any_light(apart.in[TURNED])) {
                    clear_apart(&apart);
                    add(now.in, &w.light.apart[SCATTERED]);
                    return 0;
                }
                long done = 0;
                for (std::size_t h = 0; h < SOLVED; ++h) {
                    if (closing_) {
                        leave_out(w.closed.in, &apart.in[h]);
                    }
                    const bool apart_onward =
                        wave == 0 && w.source_apart[h] != nullptr && !w.source_apart[h]->onward.empty();
                    done +=
                        pass_on(*w.asset, apart_onward ? w.source_apart[h]->onward : apart.in[h], &apart.through[h]);
                    if (closing_) {
                        leave_out(w.closed.through, &apart.through[h]);
                    }
                    add(apart.in[h], &w.light.apart[h]);
                }
                return done;
            }

            static void clear_apart(Apart* a) {
                for (std::size_t h = 0; a->lit && h < SOLVED; ++h) {
                    std::fill(a->in[h].begin(), a->in[h].end(), Colour{});
                    std::fill(a->through[h].begin(), a->through[h].end(), Colour{});
                }
                a->lit = false;
            }

            static long put(const RowLink& link, const Colour& light, std::vector<Colour>* in) {
                if (is_dark(light)) {
                    return 0;
                }
                Colour& to = (*in)[static_cast<std::size_t>(link.to)];
                to = to + link.weight * light;
                return 1;
            }

            // What the ends of lines read, once, of the light that sources' own lines brought to a cell and
            // that no unknown holds: at the patch where the row names it, else by the in-entry crossed.
            static long read_laid(const SenderLinks& from, const CellSource& source, std::vector<Colour>* in) {
                long done = 0;
                for (const RowLink& link : from.rows) {
                    done += link.met && !source.met.empty()
                                ? put(link, source.met[static_cast<std::size_t>(link.from)], in)
                                : 0;
                }
                for (const RowLink& link : from.laid) {
                    const auto set = static_cast<std::size_t>(link.set);
                    done += set < source.incident.size() && !source.incident[set].empty()
                                ? put(link, source.incident[set][static_cast<std::size_t>(link.from)], in)
                                : 0;
                }
                return done;
            }

            void lay(const Asset& asset, const CellSource& source, Increment* now) const {
                add(source.in, &now->in);
                add(source.out, &now->out);
                for (std::size_t s = 0; s < source.sets.size(); ++s) {
                    add(source.sets[s], &now->sets[s]);
                }
                sum_rings(asset.rings, &now->sets);
            }

            Found work(std::size_t k, int wave) {
                Working& w = working_[k];
                Increment& now = w.windows[0][side_of(0, wave)];
                clear(&now);
                clear_apart(&w.apart[side_of(0, wave)]);
                Found found;
                if ((w.touched && w.closed.open == 0) || !called(k, wave)) {
                    return found;
                }
                touch(&w);
                if (wave == 0) {
                    lay(*w.asset, *w.source, &now);
                } else {
                    found.multiply_adds += receive(k, wave, &now.in);
                }
                if (wave == 0 && !w.source->onward.empty()) {
                    w.onward.assign(now.through.size(), Colour{});
                    found.multiply_adds += pass_on(*w.asset, w.source->onward, &w.onward);
                }
                if (closing_) {
                    leave_out(w.closed.in, &now.in);
                }
                found.multiply_adds +=
                    respond(*w.asset, w.windows[0][1 - side_of(0, wave)], &now, closing_ ? &w.closed.sets : nullptr);
                if (closing_) {
                    leave_out(w.closed.out, &now.out);
                    leave_out(w.closed.through, &now.through);
                }
                if (history_) {
                    found.multiply_adds += work_apart(k, wave, now);
                }
                found.cells = 1;
                found.unknowns = lit_unknowns(now);
                // Light that only a line's end reads calls those ends in the next wave.
                now.lit = found.unknowns > 0 || (wave == 0 && only_read(*w.source));
                return found;
            }

            // Adds the wave to the light and to the windows, and compares the windows that end with it.
            static void book(Working* w, int wave, Found* found) {
                if (found->unknowns > 0) {
                    add_all(w->windows[0][side_of(0, wave)], &w->light);
                }
                for (int k = 0; k < LENGTHS && ends(k, wave); ++k) {
                    const std::size_t side = side_of(k, wave);
                    const Increment& ended = w->windows[static_cast<std::size_t>(k)][side];
                    if (has_before(k, wave)) {
                        found->compared[static_cast<std::size_t>(k)] =
                            compare_all(ended, w->windows[static_cast<std::size_t>(k)][1 - side], w->light);
                    }
                    if (k + 1 < LENGTHS) {
                        Increment& longer = w->windows[static_cast<std::size_t>(k) + 1][side_of(k + 1, wave)];
                        if (side == 0) {
                            clear(&longer);
                        }
                        if (ended.lit) {
                            add_all(ended, &longer);
                            longer.lit = true;
                        }
                    }
                }
            }

            static bool only_read(const CellSource& source) { return !source.met.empty() || !source.incident.empty(); }

            const std::vector<int> cells_;
            // Whether the light is kept apart by its history.
            const bool history_;
            // Whether any unknown is closed.
            bool closing_ = false;
            std::vector<Working> working_;
            std::vector<std::vector<SenderLinks>> links_;
            // By cell what stands of it; empty: every unknown.
            std::vector<Standing> standing_;
        };

        // Why the waves did not end: the least ratio of any two windows.
        std::string not_ended(Real least) {
            if (!std::isfinite(least)) {
                return "in every window of up to " + std::to_string(length_of(LENGTHS - 1)) +
                       " waves an unknown got light that had none in the window before: light goes round a longer way";
            }
            std::ostringstream text;
            text << "the least ratio of a window to the one before it was " << least;
            return text.str();
        }

    }  // namespace

    Light drive(const AssetOf& asset_of, const Region& region, const Sources& sources, int max_waves, bool history) {
        if (max_waves < 1) {
            throw std::invalid_argument("gaze: a count of waves of 1 or more");
        }
        Waves waves(asset_of, region, sources, history);
        Light light;
        // `closed`: what may be missing in the closed unknowns, over the light they have.
        Real least = INF, closed = 0;
        for (int wave = 0;; ++wave) {
            const Found found = waves.run(wave);
            light.waves = wave;
            light.multiply_adds += found.multiply_adds;
            WaveCount count{found.cells, found.unknowns, found.compared[0].changing, -1, 0, 0, found.multiply_adds, 0};
            Real rest = INF;
            int best = -1;
            for (int k = 0; k < LENGTHS && ends(k, wave) && has_before(k, wave); ++k) {
                const Compared& compared = found.compared[static_cast<std::size_t>(k)];
                least = std::min(least, compared.ratio);
                if (compared.rest() < rest) {
                    rest = compared.rest();
                    count.ratio = compared.ratio;
                    count.window = length_of(k);
                    best = k;
                }
            }
            // Nothing changed, and what only a line's end reads (CellSource::met) has been read.
            if (found.unknowns == 0 && wave > 0) {
                rest = 0;
            }
            // What is left out of the closed unknowns is missing, by the same share at the most, in the light
            // they send the open ones.
            light.rest = (1 + closed) * (1 + rest) - 1;
            count.rest = light.rest;
            light.by_wave.push_back(count);
            if (light.rest <= numerics().solve_stop) {
                break;
            }
            if (best >= 0) {
                const Real factor = count.ratio / (1 - count.ratio), share = (numerics().solve_stop - closed) / 2;
                const auto found_within = waves.within(best, wave, factor, share, false);
                if (OPEN_SHARE * found_within.open <= found_within.open + found_within.closed) {
                    const auto shut = waves.within(best, wave, factor, share, true);
                    closed = (1 + closed) * (1 + shut.rest) - 1;
                    light.by_wave.back().closed = shut.closed;
                }
            }
            if (wave == max_waves) {
                throw std::runtime_error("gaze: the light did not come to rest in " + std::to_string(max_waves) +
                                         " waves: " + not_ended(least));
            }
        }
        waves.take(&light);
        return light;
    }

    CellLight light_on(const Asset& asset, const Light& light, int cell) {
        const auto found = light.cells.find(cell);
        if (found == light.cells.end()) {
            return {};
        }
        const auto blocks = light.blocks.find(cell);
        return blocks == light.blocks.end() ? found->second : to_unknowns(asset, *blocks->second, found->second);
    }

    std::string still_changing(const Light& light) {
        std::ostringstream text;
        text.precision(3);
        for (const WaveCount& count : light.by_wave) {
            text << (text.tellp() > 0 ? " " : "")
                 << 100 * static_cast<Real>(count.changing) / static_cast<Real>(std::max(1L, light.unknowns_touched));
        }
        return text.str();
    }

    Light drive(World& world, const Region& region, const Sources& sources, const GazeCounts& counts) {
        return drive([&](int cell) -> const Asset& { return world.asset(cell); }, region, sources, counts.max_waves,
                     counts.history);
    }

}  // namespace bolt::gaze
