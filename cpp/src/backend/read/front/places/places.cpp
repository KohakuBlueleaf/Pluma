#include "bolt/backend/read/front/places/places.hpp"

#include <omp.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <exception>
#include <functional>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <span>
#include <tuple>
#include <unordered_map>
#include <utility>

#include "../../line_keys.hpp"
#include "bolt/backend/read/front/ask.hpp"
#include "event_ways.hpp"
#include "one_surface.hpp"
#include "place_index.hpp"
#include "place_lattice.hpp"
#include "place_sums.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::front {

    namespace {

        // The pixels of the coarsest level, a row and a column.
        constexpr int COARSEST = 32;
        // The finest level whose places look along all directions; those of finer ones take a part of them.
        constexpr int COARSE = 4;
        // The lines of a place that a thread takes at once.
        constexpr std::size_t PIECE = 32;
        // A place stands for an event with a weight of at least this within half of its radius, which is this many
        // pixels at the least.
        constexpr Real COVERED = 0.5;
        // A fine place that sees at least this share of the weight of its lines go on from an event within this many
        // times its mean distance (a glass or a mirror stands close by) looks along all directions
        // too: what comes by such a thing differs much from one part of the lattice to the next.
        constexpr Real TURNED_SHARE = 0.25;
        constexpr Real TURNED_WITHIN = 2;
        // A place brings the light of the sky where the others near it met it by this share of their directions or
        // more, one in 16: where fewer see it, each place has another share of it and the floor under a slot is
        // clouded.
        constexpr Real SKY_SHARE = Real(1) / 16;

        // `chunk`: how many a thread takes at once; 1 for what costs much, as a place that looks out.
        void in_parallel(std::size_t n, const std::function<void(std::size_t)>& each, int chunk = 8) {
            std::exception_ptr failure;
#pragma omp parallel for schedule(dynamic, chunk)
            for (std::size_t k = 0; k < n; ++k) {
                try {
                    each(k);
                } catch (...) {
#pragma omp critical(bolt_places_failure)
                    if (!failure) {
                        failure = std::current_exception();
                    }
                }
            }
            if (failure) {
                std::rethrow_exception(failure);
            }
        }

        // A frame about n that depends on n alone: the least turn that takes AXIS to it. It has a jump at -AXIS, which
        // no plane along the axes of a scene looks to.
        Frame frame_of(Vec3 n) {
            const Vec3 axis = normalize(Vec3{3, 4, 12}), t1 = normalize(Vec3{4, -3, 0}), t2 = cross(axis, t1);
            const Real along = 1 + dot(axis, n);
            if (!(along > std::numeric_limits<Real>::epsilon())) {
                return {t1, -1.0 * t2, n};
            }
            const auto turned = [&](Vec3 t) { return t - (dot(t, n) / along) * (axis + n); };
            return {turned(t1), turned(t2), n};
        }

        struct Place {
            Vec3 point{}, normal{};
            // The mean distance to what it sees, over the hemisphere by the cosine (`mean_ways`), bounded by that of
            // others; how far it is read at the least; and how far it is read.
            Real distance = 0, least = 0, radius = 0;
            // The first turns of its lines, their weight by the same.
            std::vector<LookTurn> turned;
            Colour mean{}, unknown{};
            // The directions of the lattice it looks along: `first` and every `stride`-th after it.
            int first = 0, stride = 1;
            // Of a fine place that takes all of them after all: those it had looked along, ascending.
            std::vector<int> looked;
            // By those: the light it brings, times how often a line comes that way by the lattice over how often by all
            // lines of the place; and where they came to, until that is known.
            std::vector<Colour> light;
            std::vector<LookEnd> ends;
            std::size_t slot(std::size_t direction) const {
                return (direction - static_cast<std::size_t>(first)) / static_cast<std::size_t>(stride);
            }
            bool fine() const { return stride > 1; }
            // Of its lines to patches those that came to their point: the direction, and its light summed over the
            // solid angle, no cosine in it. And the part of `mean` that they bring.
            std::vector<std::pair<Vec3, Colour>> aimed;
            Colour aimed_mean{};
            int sent = 0;
            // Of `light` the sky's part; empty where the places do not bring it. And whether this one does.
            std::vector<Colour> sky;
            bool brings_sky = false;
            // The same light on arrays, in the order of the directions of `way`, which is the number of its normal.
            LightArrays arrays, sky_arrays;
            int way = -1;
            // Its light over the functions of the cosine that events ask for: sum_j L_j f(cos_j) / (M q_j), q the
            // density.
            std::vector<Colour> by_cosine;
            // And how these change as the normal turns, by channel: sum_j L_j f'(cos_j) w_j / (M q_j).
            std::vector<std::array<Vec3, 3>> by_turn;
        };

        // Adds what has passed since the last call to one of the parts.
        class Laps {
        public:
            void to(Real* part) {
                const double now = omp_get_wtime();
                *part += static_cast<Real>(now - last_);
                last_ = now;
            }

        private:
            double last_ = omp_get_wtime();
        };

        class Looking {
        public:
            Looking(const World& world, const Light& light, const Carrier& cells, const CarryCamera& camera,
                    const PlaceCounts& counts, const LitPatches& patches,
                    const std::vector<const OpenPlaces::At*>& events, std::vector<signed char> kind,
                    std::vector<int> line_of, std::vector<char> coarse)
                : world_(world), light_(light), cells_(cells), counts_(counts), patches_(patches), events_(events),
                  kind_(std::move(kind)),
                  pixel_(2 * std::tan(camera.fov_x_degrees * PI / 360) / static_cast<Real>(camera.width)),
                  low_(low_of(events)), size_(size_of(events)), index_(low_, size_), line_of_(std::move(line_of)),
                  coarse_(std::move(coarse)), stats_(static_cast<std::size_t>(omp_get_max_threads())) {
                const Vec2 shift = line_keys::lattice_point(counts.shift, SHIFT);
                lattice_ = even_lattice(counts.side * counts.side / 2, counts.cosets, shift);
                for (const Vec2 s : lattice_) {
                    shares_.push_back(cosine_share(place_direction(UPRIGHT, s).z));
                }
                // (Drawn apart from the lattice's shift, by the number of it.)
                const auto drawn = [&](std::uint64_t what) {
                    return keyed_uniform(static_cast<std::uint64_t>(counts.shift), 0, what, line_keys::PURPOSE_AIM);
                };
                aim_ = {drawn(1),
                        drawn(2),
                        {drawn(3), drawn(4)},
                        static_cast<int>(drawn(5) * static_cast<Real>(counts.cosets)) % counts.cosets};
                report.patches = static_cast<long>(patches.size());
                report.events = static_cast<long>(events.size());
            }

            // Every event looks along one line for its mean distance.
            void look_near() {
                Laps laps;
                std::vector<EventWay> ways(events_.size());
                in_parallel(
                    events_.size(),
                    [&](std::size_t k) {
                        const OpenPlaces::At& e = *events_[k];
                        const int n = line_of_[k];
                        const Vec3 d = place_direction(frame_of(e.normal), line_keys::lattice_point(n, SHIFT));
                        ReadStats& stats = stats_[static_cast<std::size_t>(omp_get_thread_num())];
                        ways[k] = {e.point, e.normal, cosine_share(dot(d, e.normal)) * world_.nearness(e, d, n, stats),
                                   pixel_ * e.travelled};
                    },
                    64);
                laps.to(&report.seconds.ways);
                distance_ = mean_ways(ways, WAYS, counts_.facing);
                // (By the events of the coarse levels: the least of many uncertain numbers lies too low.)
                std::vector<BoundTree::Item> items;
                for (std::size_t k = 0; k < events_.size(); ++k) {
                    if (coarse_[k] != 0) {
                        items.push_back({events_[k]->point, events_[k]->normal, distance_[k]});
                    }
                }
                bounds_ = std::make_unique<BoundTree>(std::move(items));
                laps.to(&report.seconds.mean);
            }
            // The places of a part of the events, in their order: of each that those before leave open.
            void take(const std::vector<int>& part) {
                Laps laps;
                const std::vector<int> found = open(part);
                laps.to(&report.seconds.open);
                for (const int event : found) {
                    if (covered(event)) {
                        continue;
                    }
                    Place p = started(event);
                    p.radius = std::max(counts_.reach * p.distance, p.least);
                    index_.add(p.point, p.radius, static_cast<int>(places_.size()));
                    places_.push_back(std::move(p));
                    of_event_.push_back(event);
                }
                laps.to(&report.seconds.choose);
            }
            // They look out, all together.
            void look_round() {
                Laps laps;
                std::vector<Place*> places(places_.size()), close;
                std::vector<int> of_close;
                std::vector<std::vector<int>> numbers(places_.size());
                in_parallel(places_.size(), [&](std::size_t k) {
                    places[k] = &places_[k];
                    numbers[k].resize(places_[k].light.size());
                    for (std::size_t slot = 0; slot < numbers[k].size(); ++slot) {
                        numbers[k][slot] = static_cast<int>(direction_of(places_[k], slot));
                    }
                });
                look_along(of_event_, numbers, PIECE, places);
                std::vector<std::vector<int>> rest;
                for (std::size_t k = 0; k < places_.size(); ++k) {
                    if (places_[k].fine() && turned_close(places_[k])) {
                        rest.push_back(all_round(&places_[k], numbers[k]));
                        close.push_back(&places_[k]);
                        of_close.push_back(of_event_[k]);
                    }
                }
                look_along(of_close, rest, PIECE, close);
                laps.to(&report.seconds.look);
                std::vector<Aims> aims(places_.size());
                in_parallel(places_.size(), [&](std::size_t k) { aims[k] = aim(at(of_event_[k]), &places_[k]); }, 1);
                laps.to(&report.seconds.weigh);
                look_at_patches(of_event_, aims, places);
                laps.to(&report.seconds.sent);
                for (const Place& p : places_) {
                    report.lines += static_cast<long>(p.light.size()) + p.sent;
                    report.sent += p.sent;
                    report.reached += static_cast<long>(p.aimed.size());
                }
            }

            // Of the events given those that no place covers.
            std::vector<int> open(const std::vector<int>& events) const {
                std::vector<char> is(events.size());
                in_parallel(events.size(), [&](std::size_t k) { is[k] = covered(events[k]) ? 0 : 1; });
                std::vector<int> out;
                for (std::size_t k = 0; k < events.size(); ++k) {
                    if (is[k] != 0) {
                        out.push_back(events[k]);
                    }
                }
                return out;
            }

            // Which places bring the light of the sky: by what the others near met of it, never by what a place met
            // itself, or the lucky ones would be kept and light be gained. From the rest the sky is taken out.
            void choose_sky(const std::vector<std::vector<int>>& near) {
                std::vector<Real> met(places_.size());
                in_parallel(places_.size(), [&](std::size_t k) {
                    const Place& p = places_[k];
                    for (std::size_t slot = 0; slot < p.sky.size(); ++slot) {
                        met[k] += line_keys::largest(p.sky[slot]) > 0 ? share(p, slot) : Real(0);
                    }
                    met[k] /= static_cast<Real>(p.sky.size());
                });
                in_parallel(places_.size(), [&](std::size_t k) {
                    Place& p = places_[k];
                    Real others = 0;
                    for (const int n : near[k]) {
                        others += met[static_cast<std::size_t>(n)];
                    }
                    p.brings_sky = others > 0 && others >= SKY_SHARE * static_cast<Real>(near[k].size());
                    if (p.brings_sky) {
                        return;
                    }
                    for (std::size_t slot = 0; slot < p.light.size(); ++slot) {
                        p.light[slot] =
                            line_keys::largest(p.sky[slot]) > 0 ? p.light[slot] - p.sky[slot] : p.light[slot];
                        p.sky[slot] = {};
                    }
                    p.mean = mean_of(p);
                });
                report.under_sky =
                    std::count_if(places_.begin(), places_.end(), [](const Place& p) { return p.brings_sky; });
            }
            // For the places that see the sky, once all stand.
            void settle_sky() {
                std::vector<std::vector<int>> near(places_.size());
                in_parallel(places_.size(), [&](std::size_t k) {
                    index_.about(places_[k].point, [&](int n) {
                        const Place& of = places_[static_cast<std::size_t>(n)];
                        if (static_cast<std::size_t>(n) != k && dot(of.normal, places_[k].normal) > counts_.facing &&
                            length(of.point - places_[k].point) < of.radius) {
                            near[k].push_back(n);
                        }
                    });
                });
                // Those that read it, and those that it reads.
                std::vector<std::size_t> own(near.size());
                for (std::size_t k = 0; k < near.size(); ++k) {
                    own[k] = near[k].size();
                }
                for (std::size_t k = 0; k < near.size(); ++k) {
                    for (std::size_t n = 0; n < own[k]; ++n) {
                        near[static_cast<std::size_t>(near[k][n])].push_back(static_cast<int>(k));
                    }
                }
                in_parallel(near.size(), [&](std::size_t k) {
                    std::sort(near[k].begin(), near[k].end());
                    near[k].erase(std::unique(near[k].begin(), near[k].end()), near[k].end());
                });
                // And those near them, that look the same way: more to judge by.
                std::vector<std::vector<int>> wide(places_.size());
                in_parallel(near.size(), [&](std::size_t k) {
                    std::vector<int>& to = wide[k];
                    to = near[k];
                    for (const int n : near[k]) {
                        const std::vector<int>& more = near[static_cast<std::size_t>(n)];
                        std::copy_if(more.begin(), more.end(), std::back_inserter(to), [&](int m) {
                            return static_cast<std::size_t>(m) != k &&
                                   dot(places_[static_cast<std::size_t>(m)].normal, places_[k].normal) > counts_.facing;
                        });
                    }
                    std::sort(to.begin(), to.end());
                    to.erase(std::unique(to.begin(), to.end()), to.end());
                });
                choose_sky(wide);
            }
            // What the places are read by, once they have their light: the directions of every normal there is, and the
            // light of each place on arrays in the order of these.
            void set_out() {
                std::vector<int> by_normal(places_.size());
                std::iota(by_normal.begin(), by_normal.end(), 0);
                const auto normal = [&](int n) {
                    const Vec3 v = places_[static_cast<std::size_t>(n)].normal;
                    return std::array<Real, 3>{v.x, v.y, v.z};
                };
                std::sort(by_normal.begin(), by_normal.end(), [&](int a, int b) { return normal(a) < normal(b); });
                std::vector<Vec3> normals;
                for (std::size_t k = 0; k < by_normal.size(); ++k) {
                    if (k == 0 || normal(by_normal[k]) != normal(by_normal[k - 1])) {
                        normals.push_back(places_[static_cast<std::size_t>(by_normal[k])].normal);
                    }
                    places_[static_cast<std::size_t>(by_normal[k])].way = static_cast<int>(normals.size()) - 1;
                }
                // (The lattice part after part: the light of a fine place then lies in one piece.)
                const std::size_t count = lattice_.size(), parts = static_cast<std::size_t>(counts_.cosets),
                                  each = count / parts;
                ways_.resize(normals.size());
                in_parallel(normals.size(), [&](std::size_t n) {
                    const Frame frame = frame_of(normals[n]);
                    for (std::size_t k = 0; k < count; ++k) {
                        const Vec3 d = place_direction(frame, lattice_[k / each + k % each * parts]);
                        ways_[n].directions.push_back(d);
                        ways_[n].part.push_back(1 / (static_cast<Real>(count) * place_density(dot(d, normals[n]))));
                    }
                });
                in_parallel(places_.size(), [&](std::size_t n) {
                    Place& p = places_[n];
                    p.arrays = LightArrays(p.light.size());
                    for (std::size_t k = 0; k < p.light.size(); ++k) {
                        p.arrays.set(k, p.light[p.fine() ? k : k / each + k % each * parts]);
                    }
                    p.sky_arrays = LightArrays(p.sky.size());
                    for (std::size_t k = 0; k < p.sky.size(); ++k) {
                        p.sky_arrays.set(k, p.sky[p.fine() ? k : k / each + k % each * parts]);
                    }
                });
                desks_.assign(static_cast<std::size_t>(omp_get_max_threads()), Desk(count));
            }

            // Whether an event with the normal n reads the sums of a place with the normal `of` to the first order.
            static bool turned_little(Vec3 of, Vec3 n) {
                const Vec3 turn = n - of;
                // (|n' - n|^2 / 2 is one minus the cosine, without its rounding.)
                return !(dot(turn, turn) / 2 > numerics().place_turn);
            }
            std::size_t function_of(const CosineFunction& f) const {
                return static_cast<std::size_t>(std::find(functions_.begin(), functions_.end(), f) -
                                                functions_.begin());
            }
            // The functions of the cosine that the events' responses are made of, and the sums over them of the places
            // for which they are worth it: a sum over one function costs a place about what one event that reads all
            // its directions costs, so as many events have to read it as it has sums to make.
            void sum_by_cosine(const std::vector<const OpenPlaces::At*>& events) {
                if (!counts_.by_cosine) {
                    return;
                }
                std::vector<std::vector<CosineFunction>> asked(static_cast<std::size_t>(omp_get_max_threads()));
                in_parallel(
                    events.size(),
                    [&](std::size_t k) {
                        const OpenPlaces::At& e = *events[k];
                        const RayPart& rays = cells_.cell(e.cell).rays;
                        CosineResponse of;
                        if (e.answer.flight_diffuse_row || !rays.by_cosine || !rays.by_cosine(e.answer.handle, &of)) {
                            return;
                        }
                        std::vector<CosineFunction>& mine = asked[static_cast<std::size_t>(omp_get_thread_num())];
                        for (std::size_t n = 0; n < of.count; ++n) {
                            if (std::find(mine.begin(), mine.end(), of.functions[n]) == mine.end()) {
                                mine.push_back(of.functions[n]);
                            }
                        }
                    },
                    256);
                for (const std::vector<CosineFunction>& some : asked) {
                    for (const CosineFunction& f : some) {
                        if (std::find(functions_.begin(), functions_.end(), f) == functions_.end()) {
                            functions_.push_back(f);
                        }
                    }
                }
                report.functions = static_cast<long>(functions_.size());
                // f(cos_j) / q_j by direction: the lattice lies alike about every normal.
                std::vector<std::vector<Real>> over(functions_.size(), std::vector<Real>(lattice_.size()));
                std::vector<std::vector<Real>> turning = over;
                for (std::size_t f = 0; f < functions_.size(); ++f) {
                    Real sum = 0;
                    Vec3 turn{};
                    for (std::size_t j = 0; j < lattice_.size(); ++j) {
                        const Vec3 w = place_direction(UPRIGHT, lattice_[j]);
                        const Real cosine = w.z, density = place_density(cosine);
                        over[f][j] = functions_[f].at(cosine, functions_[f].n) / density;
                        sum += over[f][j] / static_cast<Real>(lattice_.size());
                        turning[f][j] = functions_[f].slope(cosine, functions_[f].n) / density;
                        turn = turn + (turning[f][j] / static_cast<Real>(lattice_.size())) * w;
                    }
                    even_.push_back(sum);
                    even_turn_.push_back(turn);
                }
                const std::size_t count = functions_.size();
                std::vector<std::atomic<int>> readers(places_.size());
                std::vector<std::atomic<char>> wanted(places_.size() * count);
                in_parallel(
                    events.size(),
                    [&](std::size_t k) {
                        const OpenPlaces::At& e = *events[k];
                        const UnifiedCell& cell = cells_.cell(e.cell);
                        CosineResponse of;
                        if (e.answer.flight_diffuse_row || !cell.rays.by_cosine ||
                            !cell.rays.by_cosine(e.answer.handle, &of) || of.count == 0) {
                            return;
                        }
                        const Vec3 normal = cell.placement.to_world_direction(of.normal);
                        std::array<std::size_t, CosineResponse::MOST> which{};
                        for (std::size_t n = 0; n < of.count; ++n) {
                            which[n] = function_of(of.functions[n]);
                        }
                        index_.about(e.point, [&](int n) {
                            const auto at = static_cast<std::size_t>(n);
                            if (turned_little(places_[at].normal, normal) && weight(places_[at], e, distance_[k]) > 0) {
                                // (No more is counted than can matter, and nothing written twice: many events read a
                                // place, and the threads would wait for one another.)
                                if (readers[at].load(std::memory_order_relaxed) < static_cast<int>(count)) {
                                    readers[at].fetch_add(1, std::memory_order_relaxed);
                                }
                                for (std::size_t f = 0; f < of.count; ++f) {
                                    std::atomic<char>& one = wanted[at * count + which[f]];
                                    if (one.load(std::memory_order_relaxed) == 0) {
                                        one.store(1, std::memory_order_relaxed);
                                    }
                                }
                            }
                        });
                    },
                    256);
                in_parallel(places_.size(), [&](std::size_t k) {
                    Place& p = places_[k];
                    const auto wants = [&](std::size_t f) { return wanted[k * count + f].load() != 0; };
                    int sums = 0;
                    for (std::size_t f = 0; f < count; ++f) {
                        sums += wants(f) ? 1 : 0;
                    }
                    if (sums == 0 || readers[k].load() < sums) {
                        return;
                    }
                    const Real part = Real(1) / static_cast<Real>(p.light.size());
                    p.by_cosine.assign(functions_.size(), {});
                    p.by_turn.assign(functions_.size(), {});
                    const Frame frame = frame_of(p.normal);
                    std::vector<Vec3> directions;
                    for (std::size_t slot = 0; slot < p.light.size(); ++slot) {
                        directions.push_back(place_direction(
                            frame,
                            lattice_[static_cast<std::size_t>(p.first) + slot * static_cast<std::size_t>(p.stride)]));
                    }
                    for (std::size_t f = 0; f < functions_.size(); ++f) {
                        if (!wants(f)) {
                            continue;
                        }
                        Colour sum{};
                        std::array<Vec3, 3>& turn = p.by_turn[f];
                        const auto turns = [&turn](Colour c, Vec3 w) {
                            turn[0] = turn[0] + c.x * w;
                            turn[1] = turn[1] + c.y * w;
                            turn[2] = turn[2] + c.z * w;
                        };
                        for (std::size_t slot = 0; slot < p.light.size(); ++slot) {
                            const std::size_t j =
                                static_cast<std::size_t>(p.first) + slot * static_cast<std::size_t>(p.stride);
                            sum = sum + (part * over[f][j]) * p.light[slot];
                            turns((part * turning[f][j]) * p.light[slot], directions[slot]);
                        }
                        for (const auto& [d, light] : p.aimed) {
                            const Real cosine = dot(d, p.normal);
                            sum = sum + functions_[f].at(cosine, functions_[f].n) * light;
                            turns(functions_[f].slope(cosine, functions_[f].n) * light, d);
                        }
                        p.by_cosine[f] = sum;
                    }
                });
            }

            // The scattered light of an event, and what of it is not known, for its line's weight.
            // Whether the response, `whole` in all, has no lobe too narrow for the directions of a place: one of them
            // would stand for more of it than one may. (By the response with its cosine and not by its share
            // of the sum: a normal that is turned from the place's is no lobe.)
            bool no_lobe(std::span<const Colour> values, std::span<const Real> part, Colour whole) const {
                Real most = 0;
                for (std::size_t j = 0; j < values.size(); ++j) {
                    most = std::max(most, part[j] * line_keys::largest(values[j]));
                }
                return most <= counts_.direction_share / 100 * line_keys::largest(whole);
            }

            std::pair<Colour, Colour> read(int event, long* links, long* responses, long* by_cosine) const {
                const OpenPlaces::At& e = at(event);
                const Real distance = distance_[static_cast<std::size_t>(event)];
                const UnifiedCell& cell = cells_.cell(e.cell);
                const RayPart& rays = cell.rays;
                CosineResponse of;
                const bool sums = !e.answer.flight_diffuse_row && counts_.by_cosine && rays.by_cosine &&
                                  rays.by_cosine(e.answer.handle, &of);
                if (sums && of.count == 0) {
                    // (A mirror, or glass: toward every direction the response is 0.)
                    ++*by_cosine;
                    if (OpenSky::At* const asks = e.sky(); asks != nullptr) {
                        asks->left = 0;
                    }
                    return {};
                }
                std::vector<std::pair<int, Real>> near;
                Real whole = 0;
                index_.about(e.point, [&](int n) {
                    const Real w = weight(places_[static_cast<std::size_t>(n)], e, distance);
                    if (w > 0) {
                        near.push_back({n, w});
                        whole += w;
                    }
                });
                if (!(whole > 0)) {
                    throw std::logic_error("quill: an event that no place covers");
                }
                *links += static_cast<long>(near.size());
                if (OpenSky::At* const asks = e.sky(); asks != nullptr) {
                    Real served = 0;
                    for (const auto& [n, w] : near) {
                        served += places_[static_cast<std::size_t>(n)].brings_sky ? w : Real(0);
                    }
                    asks->left = served < whole ? 1 - served / whole : Real(0);
                }
                if (e.answer.flight_diffuse_row) {
                    Colour light{}, unknown{};
                    for (const auto& [n, w] : near) {
                        light = light + (w / whole) * places_[static_cast<std::size_t>(n)].mean;
                        unknown = unknown + (w / whole) * places_[static_cast<std::size_t>(n)].unknown;
                    }
                    const Vec3 up = cell.placement.to_local_direction(e.normal);
                    const Colour albedo = PI * rays.kernel(e.answer.handle, Toward{false, up}).value;
                    ++*responses;
                    return {e.weight * (albedo * light), e.weight * (albedo * unknown)};
                }
                Colour light{}, unknown{};
                // Those whose normal is nearly the event's, by the sums they keep and their change to the first order
                // in the turn, if its response is made of them.
                if (sums) {
                    const Vec3 normal = cell.placement.to_world_direction(of.normal);
                    std::array<std::size_t, CosineResponse::MOST> which{};
                    for (std::size_t n = 0; n < of.count; ++n) {
                        which[n] = function_of(of.functions[n]);
                    }
                    std::erase_if(near, [&](const std::pair<int, Real>& one) {
                        const Place& p = places_[static_cast<std::size_t>(one.first)];
                        if (p.by_cosine.empty() || !turned_little(p.normal, normal)) {
                            return false;
                        }
                        const Vec3 turn = normal - p.normal;
                        const Real w = one.second / whole;
                        const Frame frame = frame_of(p.normal);
                        const Vec3 local{dot(turn, frame.t1), dot(turn, frame.t2), dot(turn, frame.m)};
                        for (std::size_t n = 0; n < of.count; ++n) {
                            const std::array<Vec3, 3>& by = p.by_turn[which[n]];
                            const Colour change{dot(by[0], turn), dot(by[1], turn), dot(by[2], turn)};
                            light = light + w * (of.factors[n] * (p.by_cosine[which[n]] + change));
                            unknown = unknown + (w * (even_[which[n]] + dot(even_turn_[which[n]], local))) *
                                                    (of.factors[n] * p.unknown);
                        }
                        return true;
                    });
                    *responses += static_cast<long>(of.count);
                    if (near.empty()) {
                        ++*by_cosine;
                        return {e.weight * light, e.weight * unknown};
                    }
                }
                // The places with one normal look the same way: their light is joined before the response is asked.
                std::sort(near.begin(), near.end(), [&](const auto& a, const auto& b) {
                    return std::pair(places_[static_cast<std::size_t>(a.first)].way, a.first) <
                           std::pair(places_[static_cast<std::size_t>(b.first)].way, b.first);
                });
                Desk& desk = desks_[static_cast<std::size_t>(omp_get_thread_num())];
                // The light of the sky by itself: an event whose response has a lobe too narrow for the directions of a
                // place asks for the sky as it always did, and takes the rest from the places.
                const bool sky = world_.sky_by_places();
                Colour of_sky{};
                bool smooth = true;
                for (std::size_t k = 0; k < near.size();) {
                    const int way = places_[static_cast<std::size_t>(near[k].first)].way;
                    desk.joined.clear();
                    if (sky) {
                        desk.sky.clear();
                    }
                    Colour lacks{};
                    for (; k < near.size() && places_[static_cast<std::size_t>(near[k].first)].way == way; ++k) {
                        const Place& p = places_[static_cast<std::size_t>(near[k].first)];
                        const Real w = near[k].second / whole;
                        lacks = lacks + w * p.unknown;
                        // (A direction of a place that looks along fewer stands for more of the hemisphere.)
                        const std::size_t among = p.arrays.size();
                        const Real more = w * static_cast<Real>(lattice_.size()) / static_cast<Real>(among);
                        add_weighted(p.arrays, more, static_cast<std::size_t>(p.first) * among, &desk.joined);
                        if (sky) {
                            add_weighted(p.sky_arrays, more, static_cast<std::size_t>(p.first) * among, &desk.sky);
                        }
                    }
                    const Way& along = ways_[static_cast<std::size_t>(way)];
                    if (desk.cell != e.cell || desk.way != way) {
                        for (std::size_t j = 0; j < along.directions.size(); ++j) {
                            desk.local[j] = cell.placement.to_local_direction(along.directions[j]);
                        }
                        desk.cell = e.cell;
                        desk.way = way;
                    }
                    kernel_values(rays, e.answer.handle, desk.local, desk.values);
                    const ResponseSums sum = response_sums(along.part, desk.values, desk.joined);
                    light = light + sum.light;
                    if (sky) {
                        of_sky = of_sky + response_sums(along.part, desk.values, desk.sky).light;
                        smooth = smooth && no_lobe(desk.values, along.part, sum.response);
                    }
                    unknown = unknown + sum.response * lacks;
                    *responses += static_cast<long>(along.part.size());
                }
                // The places' lines to patches, each a direction of its own.
                desk.toward.clear();
                desk.brought.clear();
                for (const auto& [n, w] : near) {
                    for (const auto& [d, part] : places_[static_cast<std::size_t>(n)].aimed) {
                        desk.toward.push_back(cell.placement.to_local_direction(d));
                        desk.brought.push_back((w / whole) * part);
                    }
                }
                desk.answers.resize(desk.toward.size());
                kernel_values(rays, e.answer.handle, desk.toward, desk.answers);
                for (std::size_t k = 0; k < desk.toward.size(); ++k) {
                    light = light + desk.answers[k] * desk.brought[k];
                }
                *responses += static_cast<long>(desk.toward.size());
                if (sky && !smooth) {
                    light = light - of_sky;
                    if (OpenSky::At* const asks = e.sky(); asks != nullptr) {
                        asks->left = 1;
                    }
                }
                return {e.weight * light, e.weight * unknown};
            }

            const std::vector<Place>& places() const { return places_; }
            bool covered(int event) const {
                const OpenPlaces::At& e = at(event);
                const Real distance = distance_[static_cast<std::size_t>(event)];
                Real sum = 0;
                index_.about(e.point, [&](int n) { sum += weight(places_[static_cast<std::size_t>(n)], e, distance); });
                return sum >= COVERED;
            }
            int event_of(std::size_t place) const { return of_event_[place]; }
            ReadStats stats() const {
                ReadStats all;
                for (const ReadStats& s : stats_) {
                    all.add(s);
                }
                return all;
            }

            PlaceReport report;

        private:
            // The first shift of the lattice; the others are steps from it.
            static constexpr Vec2 SHIFT{0.25, 0.125};
            // The events whose lines tell one of them how near things are.
            static constexpr int WAYS = 16;
            static constexpr Frame UPRIGHT{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

            const OpenPlaces::At& at(int event) const { return *events_[static_cast<std::size_t>(event)]; }

            static Vec3 low_of(const std::vector<const OpenPlaces::At*>& events) {
                constexpr Real INF = std::numeric_limits<Real>::infinity();
                Vec3 low{INF, INF, INF};
                for (const OpenPlaces::At* e : events) {
                    low = {std::min(low.x, e->point.x), std::min(low.y, e->point.y), std::min(low.z, e->point.z)};
                }
                return low;
            }
            static Real size_of(const std::vector<const OpenPlaces::At*>& events) {
                const Vec3 low = low_of(events);
                Real size = 0;
                for (const OpenPlaces::At* e : events) {
                    const Vec3 r = e->point - low;
                    size = std::max({size, r.x, r.y, r.z});
                }
                return size;
            }

            // How far an event is from a place, in what the place is read far there: by the lesser of the two mean
            // distances, for what is near one of them may hide from it what the other sees. And how far it is off the
            // place's surface.
            Real apart(const Place& p, const OpenPlaces::At& e, Real distance) const {
                const Vec3 way = e.point - p.point;
                const Real radius = std::max(counts_.reach * std::min(p.distance, distance), p.least);
                const Real off = off_surface(way, p.normal, e.normal, counts_.facing);
                return std::sqrt(dot(way, way) / (radius * radius) + off * off);
            }
            // `distance`: the event's own.
            Real weight(const Place& p, const OpenPlaces::At& e, Real distance) const {
                const Real turn = (dot(e.normal, p.normal) - counts_.facing) / (1 - counts_.facing);
                if (!(turn > 0)) {
                    return 0;
                }
                return std::max(Real(0), 1 - apart(p, e, distance)) * std::min(Real(1), turn);
            }

            // What some lines of a place find, by line.
            struct Found {
                std::vector<LineAnswer> answers;
                std::vector<LookEnd> ends;
                std::vector<LookTurn> turned;
            };
            struct Piece {
                std::size_t place = 0, begin = 0, end = 0;
                Found found;
            };
            // The places look along the directions given, in pieces of `size`: a thread takes a piece and not a place,
            // for one place can cost as much as thirty others. `numbers`: what is drawn on a line's way is keyed by.
            // What a place's lines have in common is made by the first that comes; `take` gets the pieces of a place in
            // the order of its lines.
            void look(const std::vector<int>& of_events, const std::vector<std::vector<Vec3>>& directions,
                      const std::vector<std::vector<int>>& numbers, std::size_t size,
                      const std::function<void(std::size_t place, std::size_t begin, const Found&)>& take) const {
                std::vector<Piece> pieces;
                std::size_t most = 0;
                for (const std::vector<Vec3>& some : directions) {
                    most = std::max(most, some.size());
                }
                // (The first pieces of all come first: so few wait for what a place's lines have in common.)
                for (std::size_t begin = 0; begin < most; begin += size) {
                    for (std::size_t k = 0; k < directions.size(); ++k) {
                        if (begin < directions[k].size()) {
                            pieces.push_back({k, begin, std::min(begin + size, directions[k].size()), {}});
                        }
                    }
                }
                std::vector<std::shared_ptr<const World::LookLines>> lines(directions.size());
                const std::unique_ptr<std::once_flag[]> made(new std::once_flag[directions.size()]);
                in_parallel(
                    pieces.size(),
                    [&](std::size_t n) {
                        Piece& piece = pieces[n];
                        const std::size_t k = piece.place;
                        std::call_once(made[k], [&] {
                            lines[k] = world_.look_lines(at(of_events[k]), directions[k], numbers[k]);
                        });
                        ReadStats& stats = stats_[static_cast<std::size_t>(omp_get_thread_num())];
                        thread_local Record record;
                        record.clear();
                        Found& found = piece.found;
                        world_.look_out(*lines[k], piece.begin, piece.end, record, &found.ends, &found.turned, stats);
                        for (std::size_t j = 0; j < piece.end - piece.begin; ++j) {
                            found.answers.push_back(light_.read(record, j, nullptr, stats));
                        }
                    },
                    1);
                std::vector<std::vector<const Piece*>> of_place(directions.size());
                for (const Piece& piece : pieces) {
                    of_place[piece.place].push_back(&piece);
                }
                in_parallel(directions.size(), [&](std::size_t k) {
                    for (const Piece* piece : of_place[k]) {
                        take(k, piece->begin, piece->found);
                    }
                });
            }
            // The direction of the lattice that a place's slot holds, and what it stands for in a mean by the cosine.
            static std::size_t direction_of(const Place& p, std::size_t slot) {
                return static_cast<std::size_t>(p.first) + slot * static_cast<std::size_t>(p.stride);
            }
            Real share(const Place& p, std::size_t slot) const { return shares_[direction_of(p, slot)]; }
            // Its light over the hemisphere by the cosine, by all its lines.
            Colour mean_of(const Place& p) const {
                const Real part = Real(1) / static_cast<Real>(p.light.size());
                Colour mean = p.aimed_mean;
                for (std::size_t slot = 0; slot < p.light.size(); ++slot) {
                    mean = mean + (part * share(p, slot)) * p.light[slot];
                }
                return mean;
            }
            // Along directions of the lattice, given by their numbers.
            void look_along(const std::vector<int>& of_events, const std::vector<std::vector<int>>& numbers,
                            std::size_t size, const std::vector<Place*>& places) const {
                std::vector<std::vector<Vec3>> directions(places.size());
                in_parallel(places.size(), [&](std::size_t k) {
                    const Frame frame = frame_of(at(of_events[k]).normal);
                    for (const int j : numbers[k]) {
                        directions[k].push_back(place_direction(frame, lattice_[static_cast<std::size_t>(j)]));
                    }
                });
                look(of_events, directions, numbers, size, [&](std::size_t k, std::size_t begin, const Found& found) {
                    Place& p = *places[k];
                    const Real part = Real(1) / static_cast<Real>(p.light.size());
                    for (std::size_t n = 0; n < found.answers.size(); ++n) {
                        const std::size_t slot = p.slot(static_cast<std::size_t>(numbers[k][begin + n]));
                        const Real of_all = share(p, slot);
                        p.turned.push_back(found.turned[n]);
                        p.turned.back().goes_on *= of_all;
                        if (!p.sky.empty()) {
                            p.sky[slot] = found.turned[n].sky;
                        }
                        p.light[slot] = found.answers[n].value;
                        p.ends[slot] = found.ends[n];
                        p.unknown = p.unknown + (part * of_all) * found.answers[n].tally.unknown;
                    }
                });
            }

            // The lines of a place to patches: the point and its patch, the direction, what is drawn on the way is
            // keyed by, and how many such lines go to the patch in the mean.
            struct Aims {
                std::vector<Vec3> points, directions;
                std::vector<int> patches, numbers;
                std::vector<Real> expected;
            };
            // Of a line that came to a point of patch k: 1 over the lines of a place that go that way in the mean, to a
            // steradian. Of its `even` directions they are place_density; of those to patches `expected` go to this
            // one, whose even points lie r^2 / (A cos') to a steradian.
            Real one_over(const OpenPlaces::At& e, const LookEnd& end, std::size_t k, Real even, Real expected,
                          Vec3 direction) const {
                const Vec3 way = end.point - e.point;
                const Real lit = patches_.area[k] * std::abs(dot(direction, end.normal));
                return lit / (even * place_density(dot(direction, e.normal)) * lit + expected * dot(way, way));
            }
            // The place weighs all patches, draws those that its other lines go to, as many as it has directions, and
            // takes the light of its directions for what it is beside these lines. The k-th draw has the same numbers
            // at every place, and a fine one takes every fourth: so places near each other ask the same points.
            Aims aim(const OpenPlaces::At& e, Place* p) const {
                thread_local PatchWeights weights;
                weights.weigh(patches_, e.point, e.normal);
                const std::vector<LookEnd> ends = std::move(p->ends);
                p->ends = {};
                Aims out;
                if (weights.none()) {
                    return out;
                }
                const Real count = static_cast<Real>(p->light.size());
                const Frame frame = frame_of(p->normal);
                for (std::size_t slot = 0; slot < ends.size(); ++slot) {
                    const int k = patches_.find(ends[slot].cell, ends[slot].place);
                    if (k < 0) {
                        continue;
                    }
                    const Real expected = count * weights.chance(static_cast<std::size_t>(k));
                    if (expected > 0) {
                        const Vec3 d = place_direction(frame, lattice_[direction_of(*p, slot)]);
                        p->light[slot] = (count * place_density(dot(d, e.normal)) *
                                          one_over(e, ends[slot], static_cast<std::size_t>(k), count, expected, d)) *
                                         p->light[slot];
                    }
                }
                const int all = static_cast<int>(lattice_.size());
                for (int j = p->fine() ? aim_.first : 0; j < all; j += p->stride) {
                    ++p->sent;
                    const std::size_t k = weights.draw((static_cast<Real>(j) + aim_.patch) / static_cast<Real>(all));
                    const Real which = aim_.triangle + static_cast<Real>(j) * Real(0.6180339887498949);
                    const Vec3 point =
                        patches_.point(k, which - std::floor(which), line_keys::lattice_point(j, aim_.point));
                    const Vec3 way = point - e.point;
                    if (!(dot(way, e.normal) > 0)) {
                        continue;
                    }
                    out.points.push_back(point);
                    out.directions.push_back(normalize(way));
                    out.patches.push_back(static_cast<int>(k));
                    out.numbers.push_back(static_cast<int>(lattice_.size()) + j);
                    out.expected.push_back(count * weights.chance(k));
                }
                return out;
            }
            // The lines to the patches. One that does not come to its very point brings nothing.
            void look_at_patches(const std::vector<int>& of_events, const std::vector<Aims>& aims,
                                 const std::vector<Place*>& places) const {
                std::vector<std::vector<Vec3>> directions;
                std::vector<std::vector<int>> numbers;
                for (const Aims& a : aims) {
                    directions.push_back(a.directions);
                    numbers.push_back(a.numbers);
                }
                look(of_events, directions, numbers, PIECE, [&](std::size_t k, std::size_t begin, const Found& found) {
                    const OpenPlaces::At& e = at(of_events[k]);
                    const Aims& a = aims[k];
                    Place& p = *places[k];
                    const Real count = static_cast<Real>(p.light.size());
                    for (std::size_t n = 0; n < found.answers.size(); ++n) {
                        const std::size_t line = begin + n;
                        const LookEnd& end = found.ends[n];
                        const Vec3 off = end.point - a.points[line], way = a.points[line] - e.point;
                        if (patches_.find(end.cell, end.place) != a.patches[line] ||
                            !(length(off) <= numerics().place_reached * length(way))) {
                            continue;
                        }
                        const Vec3 d = a.directions[line];
                        const Colour whole =
                            one_over(e, end, static_cast<std::size_t>(a.patches[line]), count, a.expected[line], d) *
                            found.answers[n].value;
                        p.aimed.push_back({d, whole});
                        p.aimed_mean = p.aimed_mean + (dot(d, e.normal) / PI) * whole;
                    }
                });
                in_parallel(places.size(), [&](std::size_t k) {
                    Place& p = *places[k];
                    p.mean = mean_of(p);
                });
            }

            // Whether many of its lines are turned close by.
            static bool turned_close(const Place& p) {
                Real close = 0;
                for (const LookTurn& turn : p.turned) {
                    close += turn.way <= TURNED_WITHIN * p.distance ? turn.goes_on : Real(0);
                }
                return close >= TURNED_SHARE * static_cast<Real>(p.turned.size());
            }
            // A fine place takes all directions; those it has looked along, `before`, are among them. The others.
            std::vector<int> all_round(Place* p, const std::vector<int>& before) const {
                Place whole = *p;
                whole.first = 0;
                whole.stride = 1;
                whole.light.assign(lattice_.size(), {});
                whole.ends.assign(lattice_.size(), {});
                whole.sky.assign(p->sky.empty() ? 0 : lattice_.size(), {});
                for (std::size_t slot = 0; slot < before.size(); ++slot) {
                    const auto j = static_cast<std::size_t>(before[slot]);
                    whole.light[j] = p->light[slot];
                    whole.ends[j] = p->ends[slot];
                    if (!p->sky.empty()) {
                        whole.sky[j] = p->sky[slot];
                    }
                }
                whole.unknown = (Real(1) / static_cast<Real>(p->stride)) * p->unknown;
                whole.looked = before;
                *p = std::move(whole);
                std::vector<int> out;
                for (int j = 0; j < static_cast<int>(lattice_.size()); ++j) {
                    if (!std::binary_search(before.begin(), before.end(), j)) {
                        out.push_back(j);
                    }
                }
                return out;
            }

            // The place of an event, before it has looked.
            Place started(int event) const {
                const OpenPlaces::At& e = at(event);
                Place p;
                p.point = e.point;
                p.normal = e.normal;
                const int kind = kind_[static_cast<std::size_t>(event)];
                if (kind >= 0) {
                    p.first = kind;
                    p.stride = counts_.cosets;
                }
                p.light.resize(lattice_.size() / static_cast<std::size_t>(p.stride));
                p.ends.resize(p.light.size());
                if (world_.sky_by_places()) {
                    p.sky.resize(p.light.size());
                }
                p.least = counts_.least_pixels * pixel_ * e.travelled;
                p.distance = distance_[static_cast<std::size_t>(event)];
                p.distance = bounds_->bound(p.point, p.normal, counts_.facing, p.distance);
                return p;
            }
            // The directions of a normal, and the share of the hemisphere each stands for over its cosine, times pi.
            struct Way {
                std::vector<Vec3> directions;
                std::vector<Real> part;
            };
            // What a thread reads an event with; the directions in the frame of the cell last asked are kept, for the
            // next event often lies in it.
            struct Desk {
                explicit Desk(std::size_t n) : joined(n), sky(n), values(n), local(n) {}
                LightArrays joined, sky;
                std::vector<Colour> values;
                std::vector<Vec3> local;
                // The same of the places' lines to patches.
                std::vector<Vec3> toward;
                std::vector<Colour> brought, answers;
                int cell = -1, way = -1;
            };

            const World& world_;
            const Light& light_;
            const Carrier& cells_;
            const PlaceCounts counts_;
            // The functions of the cosine, what each gives where light 1 comes from everywhere, and how that changes as
            // the normal turns, in the normal's frame.
            std::vector<CosineFunction> functions_;
            std::vector<Real> even_;
            std::vector<Vec3> even_turn_;
            const LitPatches& patches_;
            const std::vector<const OpenPlaces::At*>& events_;
            // By event: the coset of the directions its place would look along; -1: all of them.
            const std::vector<signed char> kind_;
            const Real pixel_;
            std::vector<Vec2> lattice_;
            std::vector<Real> shares_;  // by point of it (cosine_share)
            // The first of the numbers that draw a patch, a triangle of it and the point there, and the first of the
            // draws that a fine place takes.
            struct {
                Real patch = 0, triangle = 0;
                Vec2 point{};
                int first = 0;
            } aim_;
            std::vector<Place> places_;
            std::vector<int> of_event_;
            const Vec3 low_;
            const Real size_;
            Index index_;
            // By event the number that draws its line, and its mean distance.
            const std::vector<int> line_of_;
            const std::vector<char> coarse_;  // whether it is of a coarse level
            std::vector<Real> distance_;
            // Nothing that is near a place is farther from another than by the way between the two: a place's distance
            // is at most that of any event of the coarse levels that looks the same way, and the way to it.
            std::unique_ptr<const BoundTree> bounds_;
            std::vector<Way> ways_;
            mutable std::vector<Desk> desks_;
            mutable std::vector<ReadStats> stats_;
        };

    }  // namespace

    namespace {

        // What the lines of an event would read for the Ray rule adds nothing: its rows, and what lies beyond a broad
        // event.
        // `all`: and the turned light that they met, for the places bring it.
        void leave_out_rows(const OpenPlaces::At& e, bool all, Record* record) {
            for (std::size_t r = e.first_run; r < e.last_run; ++r) {
                const bool beyond =
                    (record->runs[r].marks & Run::BEYOND) != 0 || (all && (record->runs[r].marks & Run::TURNED) != 0);
                for (std::uint32_t s = record->runs[r].first_step; s < record->steps_end(r); ++s) {
                    if (record->steps[s].kind != Step::Kind::LIGHT || beyond) {
                        record->steps[s] = {Step::Kind::LIGHT, Part::NONE,
                                            static_cast<std::uint32_t>(record->light.size())};
                        record->light.push_back({});
                    }
                }
            }
        }

    }  // namespace

    PlaceReport light_by_places(const World& world, const Light& light, const Carrier& cells, const CarryCamera& camera,
                                const PlaceCounts& counts, const LitPatches& patches, const Scattered& scattered,
                                const std::vector<OpenPlaces>& open, std::vector<Record>* records, ReadStats* stats,
                                std::vector<Real>* made) {
        if (counts.side < 1 || (counts.cosets != 1 && counts.cosets != 2 && counts.cosets != 4) ||
            counts.side * counts.side % (2 * counts.cosets) != 0 || !(counts.reach > 0) || !(counts.least_pixels > 0) ||
            !(counts.facing < 1) || !(counts.direction_share > 0)) {
            throw std::invalid_argument("quill: a place needs lines whose half falls into 1, 2 or 4 equal parts, a "
                                        "reach above 0, a cosine below 1 and a share above 0 for a direction");
        }
        std::vector<const OpenPlaces::At*> events;
        for (const OpenPlaces& of : open) {
            for (const OpenPlaces::At& e : of.events) {
                events.push_back(&e);
            }
        }
        if (events.empty()) {
            return {};
        }
        // By level, and there by which of the pixel's two numbers is odd: its events in the order of the pixels.
        std::vector<int> order(events.size());
        for (std::size_t k = 0; k < order.size(); ++k) {
            order[k] = static_cast<int>(k);
        }
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
            return events[static_cast<std::size_t>(a)]->pixel < events[static_cast<std::size_t>(b)]->pixel;
        });
        std::map<std::pair<int, int>, std::vector<int>> parts;
        std::vector<signed char> kind(events.size(), -1);
        std::vector<char> coarse(events.size(), 0);
        // (The events of later repetitions come after all levels.)
        constexpr int LEVELS = 6;
        std::vector<std::size_t> level_of(events.size());
        for (const int k : order) {
            const OpenPlaces::At& e = *events[static_cast<std::size_t>(k)];
            if (e.turned) {
                continue;  // (No place is made of an event behind a turn.)
            }
            const int i = e.pixel % camera.width, j = e.pixel / camera.width;
            int step = COARSEST, level = 0;
            while (e.first && step > 1 && (i % step != 0 || j % step != 0)) {
                step /= 2;
                ++level;
            }
            // Of a level, which of the two numbers is odd; and within that every other one along both, so that few
            // events of a part would cover each other.
            level_of[static_cast<std::size_t>(k)] = static_cast<std::size_t>(e.first ? level : LEVELS);
            coarse[static_cast<std::size_t>(k)] = e.first && step >= COARSE ? 1 : 0;
            const int a = i / step, b = j / step;
            const int odd = level == 0 ? 0 : 2 - (a % 2 + 2 * (b % 2) - 1);
            const int within = a / 2 % 2 + 2 * (b / 2 % 2);
            kind[static_cast<std::size_t>(k)] =
                (e.first && step >= COARSE) || counts.cosets == 1
                    ? -1
                    : static_cast<signed char>(counts.cosets == 2 ? (a / 2 + b / 2) % 2 : within % counts.cosets);
            parts[e.first ? std::pair(level, 4 * odd + within) : std::pair(std::numeric_limits<int>::max(), 0)]
                .push_back(k);
        }
        // (Pixels beside each other in the order of the quarters of quarters: the lines of near ones are spread
        // evenly.)
        std::vector<int> line_of(events.size());
        for (std::size_t k = 0; k < events.size(); ++k) {
            const auto i = static_cast<unsigned>(events[k]->pixel % camera.width),
                       j = static_cast<unsigned>(events[k]->pixel / camera.width);
            for (unsigned bit = 0; bit < 15; ++bit) {
                line_of[k] |= static_cast<int>((i >> bit & 1U) << 2 * bit | (j >> bit & 1U) << (2 * bit + 1));
            }
        }
        Looking looking(world, light, cells, camera, counts, patches, events, std::move(kind), std::move(line_of),
                        std::move(coarse));
        looking.look_near();
        for (const auto& [part, candidates] : parts) {
            looking.take(candidates);
        }
        looking.report.by_level.resize(LEVELS + 1);
        for (std::size_t k = 0; k < looking.places().size(); ++k) {
            ++looking.report.by_level[level_of[static_cast<std::size_t>(looking.event_of(k))]];
        }
        looking.look_round();
        Laps laps;
        if (world.sky_by_places()) {
            looking.settle_sky();
        }
        looking.sum_by_cosine(events);
        looking.set_out();
        laps.to(&looking.report.seconds.ready);
        long by_cosine = 0;
        long links = 0, responses = 0, by_lines = 0, by_patch = 0, unread = 0;
        // By block, for a record is its events' own.
        std::vector<std::size_t> first(open.size() + 1, 0);
        for (std::size_t b = 0; b < open.size(); ++b) {
            first[b + 1] = first[b] + open[b].events.size();
        }
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : by_cosine, links, responses, by_lines, by_patch, unread)
        for (std::size_t b = 0; b < open.size(); ++b) {
            Record& record = (*records)[b];
            ReadStats asked;
            for (std::size_t k = first[b]; k < first[b + 1]; ++k) {
                const OpenPlaces::At& e = *events[k];
                if (e.turned) {
                    if (!looking.covered(static_cast<int>(k))) {
                        const ScatteredRead* const read =
                            e.scattered < 0 ? nullptr : &record.scattered[static_cast<std::size_t>(e.scattered)];
                        Colour value{};
                        int entries = 0;
                        if (read != nullptr && scattered.at(record, *read, &value, &entries, asked)) {
                            leave_out_rows(e, false, &record);
                            record.light[e.light] = value;
                            ++by_patch;
                        } else if (read != nullptr && !read->in_doubt) {
                            record.unknown[e.unknown] = e.weight;
                            ++unread;
                        } else {
                            // What the lines it sent for the turned light read where they ended stands for it.
                            ++by_lines;
                        }
                        continue;
                    }
                    leave_out_rows(e, world.turned_by_places(), &record);
                }
                const auto [value, unknown] = looking.read(static_cast<int>(k), &links, &responses, &by_cosine);
                record.light[e.light] = value;
                record.unknown[e.unknown] = unknown;
            }
        }
        laps.to(&looking.report.seconds.read);
        PlaceReport out = std::move(looking.report);
        const ReadStats done = looking.stats();
        out.places = static_cast<long>(looking.places().size());
        out.by_lines = by_lines;
        out.by_cosine = by_cosine;
        out.by_patch = by_patch;
        out.unread = unread;
        out.segments = static_cast<long>(done.steps);
        out.links = links;
        out.turned_events =
            std::count_if(events.begin(), events.end(), [](const OpenPlaces::At* e) { return e->turned; });
        out.responses = responses;
        for (const Place& p : looking.places()) {
            out.bytes +=
                sizeof(Place) + p.light.size() * sizeof(Colour) + p.aimed.size() * sizeof(std::pair<Vec3, Colour>);
            out.fine += p.fine() ? 1 : 0;
            out.whole += p.looked.empty() ? 0 : 1;
        }
        stats->add(done);
        for (std::size_t p = 0; made != nullptr && p < looking.places().size(); ++p) {
            const Place& place = looking.places()[p];
            const OpenPlaces::At& e = *events[static_cast<std::size_t>(looking.event_of(p))];
            made->insert(made->end(), {static_cast<Real>(e.pixel), place.point.x, place.point.y, place.point.z,
                                       place.radius, place.fine() ? Real(1) : Real(0)});
        }
        return out;
    }

    std::string PlaceReport::text() const {
        std::string levels, parts = "seconds of the places:";
        for (const auto& [name, part] :
             std::initializer_list<std::pair<const char*, Real>>{{"the events' lines", seconds.ways},
                                                                 {"their means", seconds.mean},
                                                                 {"asking what is open", seconds.open},
                                                                 {"choosing", seconds.choose},
                                                                 {"the looks", seconds.look},
                                                                 {"weighing patches", seconds.weigh},
                                                                 {"the lines to them", seconds.sent},
                                                                 {"making ready", seconds.ready},
                                                                 {"events reading", seconds.read}}) {
            parts += std::string(" ") + name + " " + std::to_string(part) + ",";
        }
        parts.back() = '\n';
        for (const long n : by_level) {
            levels += (levels.empty() ? "" : ", ") + std::to_string(n);
        }
        return "places: " + std::to_string(places) + " for " + std::to_string(events) + " events (by level " + levels +
               "), " + std::to_string(fine) + " of them fine, " + std::to_string(under_sky) + " under the sky, " +
               std::to_string(whole) + " more that all look round for what is turned close by; of " +
               std::to_string(turned_events) + " events behind a turn " + std::to_string(by_patch) + " by patch, " +
               std::to_string(by_lines) + " by their own lines, " + std::to_string(unread) + " unknown; " +
               std::to_string(bytes / 1000000) + " MB\npatches with light: " + std::to_string(patches) + "; of " +
               std::to_string(sent) + " lines to them " + std::to_string(reached) +
               " came to their point\noperations: looks of the places: " + std::to_string(lines) + " lines, " +
               std::to_string(segments) + " segments; read by the events: " + std::to_string(links) + " places, " +
               std::to_string(responses) + " responses; " + std::to_string(by_cosine) + " events by " +
               std::to_string(functions) + " functions of the cosine\n" + parts;
    }

}  // namespace bolt::front
