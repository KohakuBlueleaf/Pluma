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
#include <tuple>
#include <unordered_map>
#include <utility>

#include "../../line_keys.hpp"
#include "bolt/backend/read/front/ask.hpp"
#include "place_index.hpp"
#include "place_sums.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::front {

    namespace {

        // The direction of a sum of directions that light weighs. The light may be as weak as a number can be, whose
        // square is 0: only the ratios of the sum's parts are taken. None where nothing is left of it.
        std::optional<Vec3> direction_of(Vec3 sum) {
            const Real most = std::max({std::abs(sum.x), std::abs(sum.y), std::abs(sum.z)});
            if (!(most > 0)) {
                return std::nullopt;
            }
            return normalize({sum.x / most, sum.y / most, sum.z / most});
        }

        // The pixels of the coarsest level, a row and a column.
        constexpr int COARSEST = 32;
        // The finest level whose places look along all directions; those of finer ones take a part of them. And the
        // directions a candidate looks along before it is chosen.
        constexpr int COARSE = 4, FIRST_LOOK = 32;
        // The directions that a thread takes at once, of the first look and of the rest.
        constexpr std::size_t FIRST_PIECE = 8, PIECE = 32;
        // A place stands for an event with a weight of at least this within half of its radius, which is this many
        // pixels at the least.
        constexpr Real COVERED = 0.5;
        // A place that sees at least this share of the weight of its first lines go on from an event within this many
        // times its mean distance (a glass or a mirror stands close by) looks along all directions, on a fine level
        // too: what comes by such a thing differs much from one part of the lattice to the next.
        constexpr Real TURNED_SHARE = 0.25;
        constexpr Real TURNED_WITHIN = 2;
        // A piece that places are to meet this often in the mean is missed by all of them once in twenty.
        constexpr Real CERTAIN = 3;
        // A place brings the light of the sky where the others near it met it by this share of their directions or
        // more, 16 of 256: where fewer see it, each place has another share of it and the floor under a slot is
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
            // The mean distance to what it sees, by its own lines and bounded by what the others see; how far it is
            // read at the least; and how far it is read.
            Real own = 0, distance = std::numeric_limits<Real>::infinity(), least = 0, radius = 0;
            Real near = 0;  // the sum over its directions of 1 over the way
            // The first turns of its first lines.
            std::vector<LookTurn> turned;
            Colour mean{}, unknown{};
            // The directions of the lattice it looks along: `first` and every `stride`-th after it.
            int first = 0, stride = 1;
            // Of a fine place that takes all of them after its first look: those of that look, ascending.
            std::vector<int> looked;
            // By those: the light it brings, but for what comes by a named piece.
            std::vector<Colour> light;
            // The directions that came by a piece bright enough to be named: the piece, by its number among the bright,
            // the largest channel of what it brought, and what else the direction brings.
            struct Met {
                std::uint32_t direction = 0, piece = 0;
                Real light = 0;
                Colour brought{}, rest{};
            };
            std::size_t slot(std::size_t direction) const {
                return (direction - static_cast<std::size_t>(first)) / static_cast<std::size_t>(stride);
            }
            bool fine() const { return stride > 1; }
            std::vector<Met> met;
            // By named piece: the direction, and its light summed over the solid angle, no cosine in it.
            std::vector<std::pair<Vec3, Colour>> named;
            int too_many = 0, joined = 0, joined_lines = 0;
            // Of `light` the sky's part; empty where the places do not bring it. And whether this one does.
            std::vector<Colour> sky;
            bool brings_sky = false;
            // The same light on arrays, in the order of the directions of `way`, which is the number of its normal.
            LightArrays arrays, sky_arrays;
            int way = -1;
            // Its light over the functions of the cosine that events ask for: sum_j pi L_j f(cos_j) / (M cos_j).
            std::vector<Colour> by_cosine;
            // And how these change as the normal turns, by channel: sum_j pi L_j f'(cos_j) w_j / (M cos_j).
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
                    const PlaceCounts& counts, const NamedPieces& bright,
                    const std::vector<const OpenPlaces::At*>& events, std::vector<signed char> kind)
                : world_(world), light_(light), cells_(cells), counts_(counts), bright_(bright), events_(events),
                  kind_(std::move(kind)),
                  pixel_(2 * std::tan(camera.fov_x_degrees * PI / 360) / static_cast<Real>(camera.width)),
                  low_(low_of(events)), size_(size_of(events)), index_(low_, size_), waiting_index_(low_, size_),
                  stats_(static_cast<std::size_t>(omp_get_max_threads())) {
                const Vec2 shift = line_keys::lattice_point(counts.shift, SHIFT);
                // (Whole steps of the golden ratio for the third number: the first shift has the middle of each
                // stratum.)
                const Vec2 first = line_keys::lattice_point(counts.shift, {Real(0.5), Real(0.5)});
                const Real third = Real(0.5) + static_cast<Real>(counts.shift) * Real(0.6180339887498949);
                turn_ = {third - std::floor(third), first.x, first.y};
                const int m = counts.side * counts.side, stride = line_keys::rank_stride(counts.side);
                for (int j = 0; j < m; ++j) {
                    const int k =
                        static_cast<int>((static_cast<std::uint64_t>(j) * static_cast<std::uint64_t>(stride)) %
                                         static_cast<std::uint64_t>(m));
                    lattice_.push_back({line_keys::shifted(j, m, shift.x), line_keys::shifted(k, m, shift.y)});
                }
                for (std::size_t k = 0; k < bright.pieces.size(); ++k) {
                    piece_[{bright.pieces[k].cell, bright.pieces[k].piece}] = k;
                }
                report.events = static_cast<long>(events.size());
            }

            // The parts of the events, one after another. What a place of one covers is no place of the next, so each
            // waits for the one before; but parts none of whose events a candidate of the others can reach go together.
            void take(const std::vector<int>& part) {
                for (bool again = true; again;) {
                    Laps laps;
                    std::vector<Real> stands;
                    const std::vector<int> found = open(part, &stands);
                    std::vector<Real> furthest(found.size());
                    std::vector<char> reached(found.size());
                    in_parallel(found.size(), [&](std::size_t k) {
                        const OpenPlaces::At& e = at(found[k]);
                        // No place that stands here can see its surroundings nearer than those that stand allow it.
                        const Real distance =
                            bounds_.bound(e.point, e.normal, counts_.facing, std::numeric_limits<Real>::infinity());
                        furthest[k] = std::max(counts_.reach * distance, counts_.least_pixels * pixel_ * e.travelled);
                        waiting_index_.about(e.point, [&](int n) {
                            const OpenPlaces::At& other = at(waiting_[static_cast<std::size_t>(n)]);
                            if (dot(other.normal, e.normal) > counts_.facing &&
                                length(other.point - e.point) < waiting_reach_[static_cast<std::size_t>(n)]) {
                                reached[k] = 1;
                            }
                        });
                    });
                    laps.to(&report.seconds.open);
                    // (Then they are asked again, for some are covered when those stand.)
                    again = std::find(reached.begin(), reached.end(), char(1)) != reached.end();
                    if (again) {
                        flush();
                        continue;
                    }
                    for (std::size_t k = 0; k < found.size(); ++k) {
                        waiting_index_.add(at(found[k]).point, furthest[k], static_cast<int>(waiting_.size()));
                        waiting_.push_back(found[k]);
                        waiting_reach_.push_back(furthest[k]);
                        waiting_stands_.push_back(stands[k]);
                    }
                }
            }
            void flush() {
                choose(waiting_, waiting_stands_);
                waiting_.clear();
                waiting_stands_.clear();
                waiting_reach_.clear();
                waiting_index_.clear();
            }
            // The places of the open events given, in their order; `stands`: how far the places that stand cover each.
            void choose(const std::vector<int>& looking, const std::vector<Real>& stands) {
                if (looking.empty()) {
                    return;
                }
                Laps laps;
                ++report.turns;
                std::vector<Place> made = probe(looking);
                laps.to(&report.seconds.first);
                // The choice, by what the first directions say.
                std::vector<std::size_t> chosen;
                Index here(low_, size_);
                for (std::size_t k = 0; k < looking.size(); ++k) {
                    const OpenPlaces::At& e = at(looking[k]);
                    Real sum = 0;
                    here.about(e.point, [&](int n) { sum += weight(made[static_cast<std::size_t>(n)], e); });
                    if (sum + stands[k] >= COVERED) {
                        ++report.lost;
                        report.lines += static_cast<long>(numbers_of(made[k], true).size());
                        continue;
                    }
                    here.add(made[k].point, made[k].radius, static_cast<int>(k));
                    chosen.push_back(k);
                }
                laps.to(&report.seconds.choose);
                std::vector<int> of_events;
                std::vector<Place*> places;
                for (const std::size_t k : chosen) {
                    of_events.push_back(looking[k]);
                    places.push_back(&made[k]);
                }
                for (Place* p : places) {
                    if (p->fine() && turned_close(*p)) {
                        all_round(p);
                    }
                }
                finish(of_events, places);
                laps.to(&report.seconds.rest);
                // What the new ones see bounds them and the others, and some are read less far from now on. (The index
                // holds a place as far as it was read once, which is no less.)
                std::vector<BoundTree::Item> items;
                for (const std::size_t k : chosen) {
                    items.push_back({made[k].point, made[k].normal, made[k].own});
                    report.lines += static_cast<long>(made[k].light.size());
                }
                const BoundTree fresh(items);
                in_parallel(places_.size(), [&](std::size_t k) { bound(&places_[k], fresh); });
                in_parallel(chosen.size(), [&](std::size_t n) {
                    Place& p = made[chosen[n]];
                    p.distance = p.own;
                    bound(&p, bounds_);
                    bound(&p, fresh);
                });
                for (const std::size_t k : chosen) {
                    // Else the events that are left open would never come to an end.
                    if (!(weight(made[k], at(looking[k])) >= COVERED)) {
                        throw std::logic_error("places: a place does not cover the event it was made of");
                    }
                }
                bounds_.add(std::move(items));
                laps.to(&report.seconds.bound);
                for (const std::size_t k : chosen) {
                    index_.add(made[k].point, made[k].radius, static_cast<int>(places_.size()));
                    places_.push_back(std::move(made[k]));
                    of_event_.push_back(looking[k]);
                }
                laps.to(&report.seconds.index);
            }

            // The index as far as each place is read in the end.
            void settle() {
                index_.clear();
                for (std::size_t k = 0; k < places_.size(); ++k) {
                    index_.add(places_[k].point, places_[k].radius, static_cast<int>(k));
                }
            }

            // Of the events given those that no place covers.
            // `stands`: how far they cover each of these.
            std::vector<int> open(const std::vector<int>& events, std::vector<Real>* stands) const {
                std::vector<Real> sum(events.size());
                in_parallel(events.size(), [&](std::size_t k) { sum[k] = covering(at(events[k])); });
                std::vector<int> out;
                for (std::size_t k = 0; k < events.size(); ++k) {
                    if (!(sum[k] >= COVERED)) {
                        out.push_back(events[k]);
                        stands->push_back(sum[k]);
                    }
                }
                return out;
            }

            // Every place names its pieces, once all places stand: by what it and those near it met.
            // Which places bring the light of the sky: by what the others near met of it, never by what a place met
            // itself, or the lucky ones would be kept and light be gained. From the rest the sky is taken out.
            void choose_sky(const std::vector<std::vector<int>>& near) {
                std::vector<Real> met(places_.size());
                in_parallel(places_.size(), [&](std::size_t k) {
                    const std::vector<Colour>& sky = places_[k].sky;
                    met[k] = static_cast<Real>(std::count_if(sky.begin(), sky.end(),
                                                             [](Colour c) { return line_keys::largest(c) > 0; })) /
                             static_cast<Real>(sky.size());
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
                    const Real part = Real(1) / static_cast<Real>(p.light.size());
                    p.mean = {};
                    for (std::size_t slot = 0; slot < p.light.size(); ++slot) {
                        p.light[slot] =
                            line_keys::largest(p.sky[slot]) > 0 ? p.light[slot] - p.sky[slot] : p.light[slot];
                        p.sky[slot] = {};
                        p.mean = p.mean + part * p.light[slot];
                    }
                });
                report.under_sky =
                    std::count_if(places_.begin(), places_.end(), [](const Place& p) { return p.brings_sky; });
            }
            void name_all() {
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
                // And those near them, that look the same way: more to judge by, and to spread a small piece over.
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
                near.swap(wide);
                if (world_.sky_by_places()) {
                    choose_sky(near);
                }
                // (Each changes its own light alone, and reads of the others what they met.)
                in_parallel(places_.size(), [&](std::size_t k) { name(k, near[k], &places_[k]); }, 1);
                for (const Place& p : places_) {
                    report.named += p.joined;
                    report.unnamed += p.too_many;
                    report.naming += p.joined > 0 ? 1 : 0;
                    report.named_lines += p.joined_lines;
                }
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
                        const Vec3 d = square_direction(frame, lattice_[k / each + k % each * parts]);
                        ways_[n].directions.push_back(d);
                        ways_[n].part.push_back(PI / (static_cast<Real>(count) * dot(d, normals[n])));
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
                // f(cos_j) / cos_j by direction: the lattice lies alike about every normal.
                const Frame upright{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
                std::vector<std::vector<Real>> over(functions_.size(), std::vector<Real>(lattice_.size()));
                std::vector<std::vector<Real>> turning = over;
                for (std::size_t f = 0; f < functions_.size(); ++f) {
                    Real sum = 0;
                    Vec3 turn{};
                    for (std::size_t j = 0; j < lattice_.size(); ++j) {
                        const Vec3 w = square_direction(upright, lattice_[j]);
                        const Real cosine = w.z;
                        over[f][j] = PI * functions_[f].at(cosine, functions_[f].n) / cosine;
                        sum += over[f][j] / static_cast<Real>(lattice_.size());
                        turning[f][j] = PI * functions_[f].slope(cosine, functions_[f].n) / cosine;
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
                            if (turned_little(places_[at].normal, normal) && weight(places_[at], e) > 0) {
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
                        directions.push_back(square_direction(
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
                        for (const auto& [d, light] : p.named) {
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
            // would stand for more of it than one that is named. (By the response with its cosine and not by its share
            // of the sum: a normal that is turned from the place's is no lobe.)
            bool no_lobe(const std::vector<Colour>& values, Colour whole) const {
                Real most = 0;
                for (const Colour& value : values) {
                    most = std::max(most, line_keys::largest(value));
                }
                return PI * most <= counts_.named / 100 * static_cast<Real>(values.size()) * line_keys::largest(whole);
            }

            std::pair<Colour, Colour> read(const OpenPlaces::At& e, long* links, long* responses,
                                           long* by_cosine) const {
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
                    const Real w = weight(places_[static_cast<std::size_t>(n)], e);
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
                        smooth = smooth && no_lobe(desk.values, sum.response);
                    }
                    unknown = unknown + sum.response * lacks;
                    *responses += static_cast<long>(along.part.size());
                }
                for (const auto& [n, w] : near) {
                    const Place& p = places_[static_cast<std::size_t>(n)];
                    for (const auto& [d, part] : p.named) {
                        const Colour response =
                            (w / whole) *
                            rays.kernel(e.answer.handle, Toward{false, cell.placement.to_local_direction(d)}).value;
                        light = light + response * part;
                    }
                    *responses += static_cast<long>(p.named.size());
                }
                if (sky && !smooth) {
                    light = light - of_sky;
                    if (OpenSky::At* const asks = e.sky(); asks != nullptr) {
                        asks->left = 1;
                    }
                }
                return {e.weight * light, e.weight * unknown};
            }

            const std::vector<Place>& places() const { return places_; }
            bool covered(const OpenPlaces::At& e) const { return covering(e) >= COVERED; }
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

            // How far x is from a place, in what it is read far. The least radius holds along the surface alone: a step
            // along the normal counts by what the place sees near it, for behind a board with holes stands a wall that
            // looks the same way.
            Real apart(const Place& p, Vec3 x) const {
                const Vec3 way = x - p.point;
                const Real own = counts_.reach * p.distance;
                if (!(own < p.radius)) {
                    return length(way) / p.radius;
                }
                const Real up = dot(way, p.normal);
                const Vec3 along = way - up * p.normal;
                // (On a line where two surfaces touch the place sees one at no distance: it is read on its surface
                // alone.)
                const Real off = up == 0 ? Real(0) : up / own;
                return std::sqrt(dot(along, along) / (p.radius * p.radius) + off * off);
            }
            Real weight(const Place& p, const OpenPlaces::At& e) const {
                const Real turn = (dot(e.normal, p.normal) - counts_.facing) / (1 - counts_.facing);
                if (!(turn > 0)) {
                    return 0;
                }
                return std::max(Real(0), 1 - apart(p, e.point)) * std::min(Real(1), turn);
            }
            // Nothing that is near a place is farther from another than by the way between the two: the distance of `p`
            // is at most that of any other that looks the same way, and the way to it. (By their own distances, for a
            // bound of a bound is one by the shorter way.)
            template <class Others> void bound(Place* p, const Others& others) const {
                p->distance = others.bound(p->point, p->normal, counts_.facing, std::min(p->own, p->distance));
                p->radius = std::max(counts_.reach * p->distance, p->least);
            }
            Real covering(const OpenPlaces::At& e) const {
                Real sum = 0;
                index_.about(e.point, [&](int n) { sum += weight(places_[static_cast<std::size_t>(n)], e); });
                return sum;
            }

            bool comes_by(const LookEnd& end, std::size_t k) const {
                return end.cell == bright_.pieces[k].cell && end.piece == bright_.pieces[k].piece;
            }
            // The step adds nothing any more.
            static void silence(std::uint32_t step, Record* record) {
                record->steps[step] = {Step::Kind::LIGHT, Part::NONE, static_cast<std::uint32_t>(record->light.size())};
                record->light.push_back({});
            }

            // The pattern of points of a piece: its own, the same from every place.
            Vec3 turn_of(std::size_t k) const {
                const std::uint64_t key = mix64((static_cast<std::uint64_t>(bright_.pieces[k].cell) << 32) ^
                                                static_cast<std::uint64_t>(bright_.pieces[k].piece));
                const auto turned = [key](Real by, std::uint64_t what) {
                    const Real x = by + keyed_uniform(key, 0, 0, what);
                    return x - std::floor(x);
                };
                return {turned(turn_.x, 1), turned(turn_.y, 2), turned(turn_.z, 3)};
            }

            // What a piece must shine with to be named by the place. (By the whole lattice: a fine place looks along a
            // part of it, and an event reads several, that look along the others.)
            Real least_of(const Place& p) const {
                return counts_.named / 100 * static_cast<Real>(lattice_.size()) * line_keys::largest(p.mean);
            }

            // The directions of the place and of those near it together.
            std::size_t looks_of(const Place& p, const std::vector<int>& near) const {
                std::size_t sum = p.light.size();
                for (const int n : near) {
                    sum += places_[static_cast<std::size_t>(n)].light.size();
                }
                return sum;
            }
            // The lines a place has for its named pieces: a fine one as many fewer as it has directions.
            int budget_of(const Place& p) const {
                return p.fine() ? (counts_.named_lines + p.stride - 1) / p.stride : counts_.named_lines;
            }

            // A piece the place may join: what it would bring if nothing hid it, over the place's mean, and its lines.
            struct Candidate {
                std::size_t piece = 0;
                Real share = 0;
                // The part of a place's directions that would meet it.
                Real part = 0;
                int lines = 0;
            };
            // The part of a place's directions that would meet a piece with nothing in the way.
            Real part_of(const Place& p, std::size_t k) const {
                constexpr int PROBES = 4;
                thread_local std::vector<Vec3> probes;
                probes.clear();
                const Real solid_angle = bright_.join(k, p.point, PROBES, turn_of(k), &probes);
                Real cosine = 0;
                for (const Vec3 d : probes) {
                    cosine += std::max(Real(0), dot(d, p.normal)) / PROBES;
                }
                return solid_angle * cosine / PI;
            }
            // Nothing (0 lines) where the piece is behind its own face or under the place's.
            Candidate weigh(const Place& p, std::size_t k, Real radiance) const {
                const int most_lines = budget_of(p);
                Candidate c;
                c.piece = k;
                c.part = part_of(p, k);
                c.share = radiance * c.part / line_keys::largest(p.mean);
                // As many lines that one of them is a step of no more than `named` percent.
                const Real wanted = std::ceil(100 * c.share / counts_.named);
                c.lines = !(c.share > 0)                           ? 0
                          : wanted < static_cast<Real>(most_lines) ? static_cast<int>(wanted)
                                                                   : most_lines;
                return c;
            }

            // The pieces that a line of the place or of one near it met: those joined, with their lines; and in
            // `shared` (ascending) all others, for what is bright is never one place's alone.
            std::vector<Candidate> names_of(const Place& p, const std::vector<int>& near,
                                            std::vector<std::size_t>* shared, int* too_many) const {
                const Real least = least_of(p);
                const int most_lines = budget_of(p);
                if (!(least > 0) || most_lines < 1) {
                    return {};
                }
                struct Seen {
                    Real light = 0;  // the most that another met
                    bool by_others = false;
                };
                std::map<std::size_t, Seen> seen;
                const auto take = [&](const Place& of, bool other) {
                    for (const Place::Met& m : of.met) {
                        if (bright_.pieces[m.piece].brightest > least || m.light > least) {
                            Seen& piece = seen[m.piece];
                            if (other) {
                                piece.light = std::max(piece.light, m.light);
                                piece.by_others = true;
                            }
                        }
                    }
                };
                take(p, false);
                for (const int n : near) {
                    take(places_[static_cast<std::size_t>(n)], true);
                }
                std::vector<Candidate> out;
                int lines = 0;
                for (const auto& [k, met] : seen) {
                    const Candidate c = weigh(p, k, std::max(met.light, bright_.toward(k, p.point)));
                    // (A place in the plane of a face, on the floor where a cell's box stands: the piece has no size
                    // from it, and what its lines bring through it stays theirs.)
                    if (!(c.part > 0)) {
                        continue;
                    }
                    // (Never by what the place itself met: else what it meets would count in full and what it misses
                    // for nothing, and light would be lost. Nor where the piece is bright by the light that a line
                    // chanced to bring alone: whether the others met that is chance as well.)
                    const bool chance = world_.turned_by_places() && !(bright_.pieces[k].brightest > least);
                    if (chance || static_cast<Real>(looks_of(p, near)) * c.part < CERTAIN || c.lines < 1 ||
                        !met.by_others) {
                        shared->push_back(k);
                    } else {
                        out.push_back(c);
                        lines += c.lines;
                    }
                }
                if (lines <= most_lines) {
                    return out;
                }
                // Too few for all: by what they bring, one at the least.
                std::sort(out.begin(), out.end(), [](const Candidate& a, const Candidate& b) {
                    return a.share != b.share ? a.share > b.share : a.piece < b.piece;
                });
                const auto most = static_cast<std::size_t>(most_lines);
                *too_many = static_cast<int>(out.size() - std::min(out.size(), most));
                for (std::size_t n = most; n < out.size(); ++n) {
                    shared->push_back(out[n].piece);
                }
                std::sort(shared->begin(), shared->end());
                out.resize(std::min(out.size(), most));
                Real shares = 0;
                for (const Candidate& c : out) {
                    shares += c.share;
                }
                int left = most_lines;
                for (std::size_t n = 0; n < out.size(); ++n) {
                    const int others = static_cast<int>(out.size() - n) - 1;
                    const int lot = static_cast<int>(std::lround(out[n].share / shares * static_cast<Real>(left)));
                    shares -= out[n].share;
                    out[n].lines = std::clamp(lot, 1, std::min(out[n].lines, left - others));
                    left -= out[n].lines;
                }
                return out;
            }

            // The place names its pieces: they are left out of its directions and joined by lines.
            void name(std::size_t place, const std::vector<int>& near, Place* p) const {
                const OpenPlaces::At& e = at(of_event_[place]);
                std::vector<std::size_t> shared;  // ascending
                const std::vector<Candidate> named = names_of(*p, near, &shared, &p->too_many);
                if (named.empty() && shared.empty()) {
                    return;
                }
                const auto is_shared = [&](std::size_t k) {
                    return std::binary_search(shared.begin(), shared.end(), k);
                };
                for (const Place::Met& m : p->met) {
                    if (is_shared(m.piece) || std::any_of(named.begin(), named.end(),
                                                          [&](const Candidate& c) { return c.piece == m.piece; })) {
                        p->light[p->slot(m.direction)] = m.rest;
                    }
                }
                // Of a shared piece what all of them met over what they would have met with nothing in the way, times
                // its size from here.
                struct Shared {
                    Real expected = 0;
                    Vec3 toward{};
                    Colour brought{}, whole{};
                };
                std::map<std::size_t, Shared> met;
                const auto gather = [&](const Place& of) {
                    const Frame frame = frame_of(of.normal);
                    for (const Place::Met& m : of.met) {
                        if (is_shared(m.piece) && part_of(of, m.piece) > 0) {
                            const Vec3 d = square_direction(frame, lattice_[m.direction]);
                            Shared& to = met[m.piece];
                            to.toward = to.toward + line_keys::largest(m.brought) * d;
                            to.brought = to.brought + m.brought;
                            to.whole = to.whole + (PI / dot(d, of.normal)) * m.brought;
                        }
                    }
                };
                gather(*p);
                for (const int n : near) {
                    gather(places_[static_cast<std::size_t>(n)]);
                }
                Colour of_shared{};
                for (auto& [k, piece] : met) {
                    const auto expects = [&, k = k](const Place& of) {
                        return static_cast<Real>(of.light.size()) * part_of(of, k);
                    };
                    piece.expected = expects(*p);
                    for (const int n : near) {
                        piece.expected += expects(places_[static_cast<std::size_t>(n)]);
                    }
                    const Real each = piece.expected > 0 ? part_of(*p, k) / piece.expected : Real(0);
                    piece.whole = each * piece.whole;
                    of_shared = of_shared + each * piece.brought;
                }
                p->mean = {};
                const Real part = Real(1) / static_cast<Real>(p->light.size());
                for (const Colour& c : p->light) {
                    p->mean = p->mean + part * c;
                }
                p->mean = p->mean + of_shared;
                for (const auto& [k, piece] : met) {
                    const std::optional<Vec3> toward = direction_of(piece.toward);
                    if (toward && line_keys::largest(piece.whole) > 0) {
                        p->named.push_back({*toward, piece.whole});
                    }
                }
                ReadStats& stats = stats_[static_cast<std::size_t>(omp_get_thread_num())];
                for (const Candidate& c : named) {
                    join(e, c.piece, c.lines, p, stats);
                }
            }

            // Adds the light of a named piece to the place, by `count` lines.
            void join(const OpenPlaces::At& e, std::size_t k, int count, Place* p, ReadStats& stats) const {
                thread_local std::vector<Vec3> directions, above;
                directions.clear();
                above.clear();
                const Real solid_angle = bright_.join(k, e.point, count, turn_of(k), &directions);
                std::copy_if(directions.begin(), directions.end(), std::back_inserter(above),
                             [&](Vec3 d) { return dot(d, e.normal) > 0; });
                if (!(solid_angle > 0) || above.empty()) {
                    return;
                }
                thread_local Record record;
                thread_local std::vector<LookEnd> ends;
                record.clear();
                ends.clear();
                thread_local std::vector<Real> near;
                near.clear();
                world_.look_out(*world_.look_lines(e, above, {}), 0, above.size(), record, &ends, &near, nullptr,
                                stats);
                // Of the lines only what they bring from where they come by the piece.
                std::vector<char> kept(record.steps.size(), 0);
                for (const LookEnd& end : ends) {
                    if (comes_by(end, k)) {
                        std::fill(kept.begin() + end.first, kept.begin() + end.last, char(1));
                    }
                }
                for (std::uint32_t s = 0; s < kept.size(); ++s) {
                    if (kept[s] == 0) {
                        silence(s, &record);
                    }
                }
                Colour sum{}, whole{};
                Vec3 toward{};
                for (std::size_t j = 0; j < above.size(); ++j) {
                    const Colour value = light_.read(record, j, nullptr, stats).value;
                    const Colour part = (solid_angle / static_cast<Real>(count)) * value;
                    const Real cosine = dot(above[j], e.normal);
                    whole = whole + part;
                    sum = sum + (cosine / PI) * part;
                    toward = toward + (cosine * line_keys::largest(part)) * above[j];
                }
                const std::optional<Vec3> middle = direction_of(toward);
                if (middle && line_keys::largest(sum) > 0) {
                    p->mean = p->mean + sum;
                    p->named.push_back({*middle, whole});
                }
                p->joined_lines += static_cast<int>(above.size());
                ++p->joined;
            }

            // What some directions of a place find.
            struct Piece {
                std::size_t place = 0, begin = 0, end = 0;
                std::vector<LineAnswer> answers;
                std::vector<Real> near;
                std::vector<LookTurn> turned;
                std::vector<Place::Met> met;
            };
            // The places look along directions of the lattice, given by their numbers, each in pieces of `size`: a
            // thread takes a piece and not a place, for one place can cost as much as thirty others. What a place's
            // lines have in common is made by the first that comes, and its pieces are joined in the order of the
            // directions.
            void look(const std::vector<int>& of_events, const std::vector<std::vector<int>>& numbers, std::size_t size,
                      const std::vector<Place*>& places) const {
                std::vector<Piece> pieces;
                std::size_t most = 0;
                for (const std::vector<int>& some : numbers) {
                    most = std::max(most, some.size());
                }
                // (The first pieces of all come first: so few wait for what a place's lines have in common.)
                for (std::size_t begin = 0; begin < most; begin += size) {
                    for (std::size_t k = 0; k < places.size(); ++k) {
                        if (begin < numbers[k].size()) {
                            pieces.push_back({k, begin, std::min(begin + size, numbers[k].size()), {}, {}, {}, {}});
                        }
                    }
                }
                std::vector<std::shared_ptr<const World::LookLines>> lines(places.size());
                const std::unique_ptr<std::once_flag[]> made(new std::once_flag[places.size()]);
                in_parallel(
                    pieces.size(),
                    [&](std::size_t n) {
                        Piece& piece = pieces[n];
                        const std::size_t k = piece.place;
                        const OpenPlaces::At& e = at(of_events[k]);
                        std::call_once(made[k], [&] {
                            const Frame frame = frame_of(e.normal);
                            std::vector<Vec3> directions;
                            for (const int j : numbers[k]) {
                                directions.push_back(square_direction(frame, lattice_[static_cast<std::size_t>(j)]));
                            }
                            lines[k] = world_.look_lines(e, directions, numbers[k]);
                        });
                        look(*lines[k], numbers[k], &piece);
                    },
                    1);
                std::vector<std::vector<const Piece*>> of_place(places.size());
                for (const Piece& piece : pieces) {
                    of_place[piece.place].push_back(&piece);
                }
                in_parallel(places.size(), [&](std::size_t k) {
                    for (const Piece* piece : of_place[k]) {
                        join_piece(*piece, numbers[k], places[k]);
                    }
                });
            }
            void look(const World::LookLines& lines, const std::vector<int>& numbers, Piece* piece) const {
                ReadStats& stats = stats_[static_cast<std::size_t>(omp_get_thread_num())];
                thread_local Record record;
                record.clear();
                thread_local std::vector<LookEnd> ends;
                ends.clear();
                world_.look_out(lines, piece->begin, piece->end, record, &ends, &piece->near, &piece->turned, stats);
                for (std::size_t n = 0; n < piece->end - piece->begin; ++n) {
                    piece->answers.push_back(light_.read(record, n, nullptr, stats));
                }
                // Those that came by a bright piece, with what else they bring.
                for (const LookEnd& end : ends) {
                    const auto found = piece_.find({end.cell, end.piece});
                    const auto j = static_cast<std::uint32_t>(numbers[piece->begin + end.line]);
                    const Colour whole = piece->answers[end.line].value;
                    if (found == piece_.end() || !(line_keys::largest(whole) > 0)) {
                        continue;
                    }
                    for (std::uint32_t s = end.first; s < end.last; ++s) {
                        silence(s, &record);
                    }
                    const Colour rest = light_.read(record, end.line, nullptr, stats).value;
                    piece->met.push_back(
                        {j, static_cast<std::uint32_t>(found->second), line_keys::largest(whole), whole - rest, rest});
                }
            }
            static void join_piece(const Piece& piece, const std::vector<int>& numbers, Place* p) {
                const Real part = Real(1) / static_cast<Real>(p->light.size());
                for (std::size_t n = 0; n < piece.answers.size(); ++n) {
                    p->near += piece.near[n];
                    p->turned.push_back(piece.turned[n]);
                    if (!p->sky.empty()) {
                        p->sky[p->slot(static_cast<std::size_t>(numbers[piece.begin + n]))] = piece.turned[n].sky;
                    }
                    p->light[p->slot(static_cast<std::size_t>(numbers[piece.begin + n]))] = piece.answers[n].value;
                    p->unknown = p->unknown + part * piece.answers[n].tally.unknown;
                }
                p->met.insert(p->met.end(), piece.met.begin(), piece.met.end());
            }

            // The numbers of a place's directions: those a candidate looks along before it is chosen, evenly taken, or
            // the rest.
            static std::vector<int> numbers_of(const Place& p, bool before) {
                const int every = std::max(1, static_cast<int>(p.light.size()) / FIRST_LOOK);
                std::vector<int> out;
                for (int n = 0; n < static_cast<int>(p.light.size()); ++n) {
                    if ((n % every == 0) == before) {
                        out.push_back(p.first + n * p.stride);
                    }
                }
                return out;
            }

            // Whether many of its first lines are turned close by.
            static bool turned_close(const Place& p) {
                Real close = 0;
                for (const LookTurn& turn : p.turned) {
                    close += turn.way <= TURNED_WITHIN * p.own ? turn.goes_on : Real(0);
                }
                return close >= TURNED_SHARE * static_cast<Real>(p.turned.size());
            }
            // A fine place takes all directions; those it has looked along are among them.
            void all_round(Place* p) const {
                const std::vector<int> before = numbers_of(*p, true);
                Place whole = *p;
                whole.first = 0;
                whole.stride = 1;
                whole.light.assign(lattice_.size(), {});
                for (const int j : before) {
                    whole.light[static_cast<std::size_t>(j)] = p->light[p->slot(static_cast<std::size_t>(j))];
                }
                if (!p->sky.empty()) {
                    whole.sky.assign(lattice_.size(), {});
                    for (const int j : before) {
                        whole.sky[static_cast<std::size_t>(j)] = p->sky[p->slot(static_cast<std::size_t>(j))];
                    }
                }
                whole.unknown = (Real(1) / static_cast<Real>(p->stride)) * p->unknown;
                whole.looked = before;
                *p = std::move(whole);
            }
            // The directions that it has not looked along yet.
            static std::vector<int> rest_of(const Place& p) {
                if (p.looked.empty()) {
                    return numbers_of(p, false);
                }
                std::vector<int> out;
                for (int j = 0; j < static_cast<int>(p.light.size()); ++j) {
                    if (!std::binary_search(p.looked.begin(), p.looked.end(), j)) {
                        out.push_back(j);
                    }
                }
                return out;
            }

            // A candidate, by its first directions.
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
                if (world_.sky_by_places()) {
                    p.sky.resize(p.light.size());
                }
                p.least = counts_.least_pixels * pixel_ * e.travelled;
                return p;
            }
            // The places that may be made of some events, by the first of their directions.
            std::vector<Place> probe(const std::vector<int>& of_events) const {
                std::vector<Place> made(of_events.size());
                std::vector<std::vector<int>> numbers(made.size());
                std::vector<Place*> places(made.size());
                in_parallel(made.size(), [&](std::size_t k) {
                    made[k] = started(of_events[k]);
                    numbers[k] = numbers_of(made[k], true);
                    places[k] = &made[k];
                });
                look(of_events, numbers, FIRST_PIECE, places);
                in_parallel(made.size(), [&](std::size_t k) {
                    made[k].own = static_cast<Real>(numbers[k].size()) / made[k].near;
                    bound(&made[k], bounds_);
                });
                return made;
            }

            // Of the places that are chosen the rest.
            void finish(const std::vector<int>& of_events, const std::vector<Place*>& places) const {
                std::vector<std::vector<int>> numbers(places.size());
                in_parallel(places.size(), [&](std::size_t k) { numbers[k] = rest_of(*places[k]); });
                look(of_events, numbers, PIECE, places);
                in_parallel(places.size(), [&](std::size_t k) {
                    Place& p = *places[k];
                    const Real part = Real(1) / static_cast<Real>(p.light.size());
                    for (const Colour& c : p.light) {
                        p.mean = p.mean + part * c;
                    }
                    // (All that it met stays on its list, also what is not bright for it: a darker place near it shares
                    // such a piece, and counts on the directions of this one.)
                    p.own = static_cast<Real>(p.light.size()) / p.near;
                });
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
            const NamedPieces& bright_;
            const std::vector<const OpenPlaces::At*>& events_;
            // By event: the coset of the directions its place would look along; -1: all of them.
            const std::vector<signed char> kind_;
            const Real pixel_;
            std::vector<Vec2> lattice_;
            Vec3 turn_{};  // of the points on a named piece
            std::vector<Place> places_;
            std::vector<int> of_event_;
            const Vec3 low_;
            const Real size_;
            Index index_;
            Bounds bounds_;
            // The candidates of the parts that go together, how far a place of each could be read at the most, and an
            // index of these.
            std::vector<int> waiting_;
            std::vector<Real> waiting_reach_, waiting_stands_;
            Index waiting_index_;
            std::vector<Way> ways_;
            mutable std::vector<Desk> desks_;
            mutable std::vector<ReadStats> stats_;
            std::map<std::pair<int, int>, std::size_t> piece_;  // the bright pieces, by cell and piece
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
                                const PlaceCounts& counts, const NamedPieces& bright, const Scattered& scattered,
                                const std::vector<OpenPlaces>& open, std::vector<Record>* records, ReadStats* stats,
                                std::vector<Real>* made) {
        if (counts.side < 1 || (counts.cosets != 1 && counts.cosets != 2 && counts.cosets != 4) ||
            counts.side * counts.side % counts.cosets != 0 || !(counts.reach > 0) || !(counts.least_pixels > 0) ||
            !(counts.facing < 1) || !(counts.named >= 0) || counts.named_lines < 0) {
            throw std::invalid_argument("quill: a place needs directions that fall into 1, 2 or 4 "
                                        "equal parts, a reach above 0, a cosine below 1 "
                                        "and a line to a named piece");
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
        Looking looking(world, light, cells, camera, counts, bright, events, std::move(kind));
        for (const auto& [part, candidates] : parts) {
            looking.take(candidates);
        }
        looking.flush();
        looking.report.by_level.resize(LEVELS + 1);
        for (std::size_t k = 0; k < looking.places().size(); ++k) {
            ++looking.report.by_level[level_of[static_cast<std::size_t>(looking.event_of(k))]];
        }
        // A place that is read less far than it was may leave an event of an earlier part open: again, until none is.
        for (std::size_t before = 0; before != looking.places().size();) {
            before = looking.places().size();
            for (const auto& [part, candidates] : parts) {
                looking.take(candidates);
            }
            looking.flush();
            looking.report.again += static_cast<long>(looking.places().size() - before);
            ++looking.report.rounds;
        }
        Laps laps;
        looking.settle();
        laps.to(&looking.report.seconds.index);
        looking.name_all();
        looking.sum_by_cosine(events);
        looking.set_out();
        laps.to(&looking.report.seconds.name);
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
                    if (!looking.covered(e)) {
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
                const auto [value, unknown] = looking.read(e, &links, &responses, &by_cosine);
                record.light[e.light] = value;
                record.unknown[e.unknown] = unknown;
            }
        }
        laps.to(&looking.report.seconds.read);
        PlaceReport out = std::move(looking.report);
        const ReadStats done = looking.stats();
        out.places = static_cast<long>(looking.places().size());
        out.lines += out.named_lines;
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
            out.bytes += sizeof(Place) + p.light.size() * sizeof(Colour) + p.met.size() * sizeof(Place::Met);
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
             std::initializer_list<std::pair<const char*, Real>>{{"asking what is open", seconds.open},
                                                                 {"first looks", seconds.first},
                                                                 {"choosing", seconds.choose},
                                                                 {"the rest of the looks", seconds.rest},
                                                                 {"bounding", seconds.bound},
                                                                 {"index", seconds.index},
                                                                 {"naming", seconds.name},
                                                                 {"events reading", seconds.read}}) {
            parts += std::string(" ") + name + " " + std::to_string(part) + ",";
        }
        parts.back() = '\n';
        for (const long n : by_level) {
            levels += (levels.empty() ? "" : ", ") + std::to_string(n);
        }
        return "places: " + std::to_string(places) + " for " + std::to_string(events) + " events (by level " + levels +
               "), " + std::to_string(lost) + " more looked and were covered by then; " + std::to_string(again) +
               " of the places in " + std::to_string(rounds) + " further rounds; they looked " + std::to_string(turns) +
               " times together; " + std::to_string(fine) + " of them fine, " + std::to_string(under_sky) +
               " under the sky, " + std::to_string(whole) +
               " more that all look round for what is turned close by; of " + std::to_string(turned_events) +
               " events behind a turn " + std::to_string(by_patch) + " by patch, " + std::to_string(by_lines) +
               " by their own lines, " + std::to_string(unread) + " unknown; " + std::to_string(bytes / 1000000) +
               " MB\nnamed pieces: " + std::to_string(named) + " joined by " + std::to_string(naming) + " looks with " +
               std::to_string(named_lines) + " lines, " + std::to_string(unnamed) +
               " too many\noperations: looks of the places: " + std::to_string(lines) + " lines, " +
               std::to_string(segments) + " segments; read by the events: " + std::to_string(links) + " places, " +
               std::to_string(responses) + " responses; " + std::to_string(by_cosine) + " events by " +
               std::to_string(functions) + " functions of the cosine\n" + parts;
    }

}  // namespace bolt::front
