#include "bolt/backend/read/front/places/sky_by_places.hpp"
#include "bolt/backend/fused/fused_read.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <exception>
#include <functional>
#include <initializer_list>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <utility>

#include "asked_cells.hpp"
#include "bolt/backend/gaze/row.hpp"
#include "bolt/backend/read/camera/camera_lines.hpp"
#include "bolt/backend/read/flight_read.hpp"
#include "bolt/backend/read/front/ask.hpp"
#include "bolt/backend/read/front/lamps/lamp_index.hpp"
#include "bolt/backend/read/front/light.hpp"
#include "bolt/backend/read/lights.hpp"
#include "bolt/backend/read/camera/picture.hpp"
#include "bolt/backend/read/ray_read.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::fused {

    namespace {

        // The cell of the empty space, or -1.
        int empty_of(const Carrier& carrier) {
            for (int c = 0; c < carrier.count(); ++c) {
                if (carrier.cell(c).abilities.has(Ability::EMPTY)) {
                    return c;
                }
            }
            return -1;
        }

        // The pixels whose beams are a task of their own.
        constexpr int BLOCK = 64;
        // Which event of a block stands for its others.
        constexpr std::uint64_t PURPOSE_RECEIVER = 0x7265636569766572ULL;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        // Runs each(k) for k below n on all threads, and throws again what the first of them threw.
        void in_parallel(std::size_t n, const std::function<void(std::size_t k)>& each) {
            std::exception_ptr failure;
#pragma omp parallel for schedule(dynamic, 1)
            for (std::size_t k = 0; k < n; ++k) {
                try {
                    each(k);
                } catch (...) {
#pragma omp critical(bolt_fused_failure)
                    if (!failure) {
                        failure = std::current_exception();
                    }
                }
            }
            if (failure) {
                std::rethrow_exception(failure);
            }
        }

        // The beams of view of one frame and what stands where they landed, in blocks of pixels.
        class Beams {
        public:
            Beams(gaze::World& world, const CarryCamera& camera, const ReadOptions& options, int lattice, int reps,
                  bool raster, bool lamps_turn)
                : world_(world), options_(options), lamps_turn_(lamps_turn),
                  picture_(blank_picture(camera.width, camera.height, lattice, reps)),
                  lines_(world.carrier(), camera, lattice, raster ? PencilMode::RASTER : PencilMode::LINES,
                         picture_.map, picture_.map_counts, false),
                  blocks_(static_cast<std::size_t>((camera.width * camera.height + BLOCK - 1) / BLOCK)),
                  landings_(blocks_), records_(blocks_ * passes(options, reps)), first_sky_(records_.size()),
                  other_sky_(records_.size()), places_(blocks_), counts_(blocks_) {
                picture_.stats.primary_walks += picture_.map_counts.traced_points + picture_.map_counts.merged_lines;
                if (options_.strategy == ReadStrategy::FLIGHT) {
                    flight_ = std::make_unique<FlightLines>(lines_, picture_);
                }
            }

            // Flight keeps what it does there.
            void keep(KeptRead* kept) {
                kept_ = kept;
                kept_->heard.resize(blocks_);
            }

            // The one walk from the camera. `lamps`: the index alone.
            void land(const front::LampIndex& lamps) {
                make_first_cells();
                AskedCells cells(world_);
                const LightMaps no_maps(world_.carrier(), {}, true, 0, options_.direct);
                front::WorldInputs in;
                in.maps = &no_maps;
                in.lamps = &lamps;
                in.unfound = world_.has_narrow_sources() || lamps_turn_;
                in.lamps_turn = lamps_turn_;
                in.asks = true;
                in.cells = [&cells](int c) -> const UnifiedCell& { return cells.at(c); };
                const front::World front(world_.carrier(), in, options_);
                const std::vector<int> lines = lines_.make_cuts();
                world_.in_parallel(lines.size(), [&](std::size_t k) { lines_.cut(lines[k], in.cells); });
                world_.in_parallel(blocks_, [&](std::size_t b) {
                    // Again from nothing where an asset was missing.
                    landings_[b].clear();
                    counts_[b] = {};
                    if (flight_) {
                        flight_->land(front, begin(b), end(b), landings_[b], counts_[b].first);
                    } else {
                        land_pixels(front, lines_, begin(b), end(b), picture_, landings_[b], counts_[b]);
                    }
                });
            }

            // What the picture asks (docs/gaze.md 3): the rows that the cells wrote for the beams, in the unit of a
            // beam of `degrees` a side. They are summed as they were written, and each sum is put on the unknowns once.
            gaze::Measurement ask(Real degrees) {
                std::vector<std::map<int, Asked>> parts(blocks_);
                in_parallel(blocks_, [&](std::size_t b) { parts[b] = asked_in(b, degrees); });
                std::map<int, std::vector<const Asked*>> by_cell;
                for (const std::map<int, Asked>& part : parts) {
                    for (const auto& [cell, asked] : part) {
                        by_cell[cell].push_back(&asked);
                    }
                }
                gaze::Measurement out;
                out.beams = lines_.fine.width * lines_.fine.height;
                out.lines = out.beams;
                for (const RayCounts& c : counts_) {
                    out.segments += c.first.steps;
                }
                std::vector<int> cells;
                for (const auto& [cell, some] : by_cell) {
                    cells.push_back(cell);
                }
                out.events.resize(cells.size());
                in_parallel(cells.size(), [&](std::size_t n) {
                    std::map<std::pair<int, int>, Colour> sum;
                    gaze::FirstEvent& event = out.events[n];
                    event.cell = cells[n];
                    for (const Asked* asked : by_cell.at(cells[n])) {
                        event.weight += asked->weight;
                        for (const front::Weight& w : asked->row) {
                            Colour& to = sum[{w.set, w.index}];
                            to = to + w.weight;
                        }
                    }
                    gaze::RowItems items;
                    for (const auto& [place, weight] : sum) {
                        // (A weight of 0 asks nothing.)
                        if (weight.x > 0 || weight.y > 0 || weight.z > 0) {
                            items.push_back({front::Weight{place.first, place.second, {}}.unknown(), weight});
                        }
                    }
                    const gaze::Asset& asset = world_.asset(event.cell);
                    event.row = gaze::row_on_unknowns(asset.bound, asset, items).on;
                });
                return out;
            }

            // Of each block of pixels the first events by one of them, drawn by its weight.
            std::vector<gaze::Receivers> receivers(Real degrees) const {
                std::vector<gaze::Receivers> out(blocks_);
                in_parallel(blocks_, [&](std::size_t b) {
                    const front::Landing& landing = landings_[b];
                    std::size_t e = 0;
                    for (std::size_t line = 0; line < landing.path.lines.size(); ++line) {
                        const Real beam = beam_of(b, line, degrees);
                        for (; e < landing.events_end(line); ++e) {
                            const front::Landed& at = landing.events[e];
                            const Real weight = beam * at.share * largest(at.weight);
                            gaze::Receivers& r = out[b];
                            const bool first = r.cell < 0;
                            r.weight += weight;
                            // (One of all so far, each with the chance of its weight.)
                            if (weight > 0 &&
                                (first ||
                                 keyed_uniform(options_.stream, 0, b, PURPOSE_RECEIVER + e) * r.weight < weight)) {
                                r.cell = at.cell;
                                r.point = at.point;
                                r.normal = at.answer.front_side_only
                                               ? world_.cell(at.cell).placement.to_world_direction(
                                                     at.answer.visibility.geometric_normal)
                                               : Vec3{};
                            }
                        }
                    }
                });
                std::erase_if(out, [](const gaze::Receivers& r) { return r.cell < 0; });
                return out;
            }

            // What the events know of the lamps together: made of the cells and the index before the first is served.
            const front::KnownLamps* learn(const Carrier& carrier, const front::LampIndex& lamps) {
                known_ = known_lamps(carrier, options_, &lamps, picture_, BLOCK, landings_);
                return known_.get();
            }

            // The lamps' light of every record and its continued lines, on the cells as they are handed; all but the
            // connections to the broad part of the sky.
            // `before`: what the region says of the scattered light, for Flight.
            void serve(const Carrier& carrier, const LightMaps& maps, const gaze::Handed& handed,
                       const front::LampIndex& lamps, const Unfound* unfound, const TurnedLamps& turned,
                       const front::ScatteredBefore& before) {
                front::WorldInputs in;
                in.scene = &handed.scene;
                in.maps = &maps;
                in.known = &handed.known;
                in.lamps = &lamps;
                in.unfound = unfound != nullptr;
                in.arrivals = unfound != nullptr ? &unfound->arrivals : nullptr;
                in.beams = turned.beams.empty() ? nullptr : &turned.beams;
                const std::unique_ptr<const front::GroupBeams> by_group =
                    in.beams != nullptr && known_ != nullptr
                        ? std::make_unique<const front::GroupBeams>(turned.beams, *known_)
                        : nullptr;
                in.group_beams = by_group.get();
                in.scattered = &before;
                in.lamps_turn = lamps_turn_;
                in.pairs = &turned.pairs;
                const front::World front(carrier, in, options_);
                std::vector<long> unsolved(blocks_);
                in_parallel(blocks_, [&](std::size_t b) {
                    unsolved[b] = pixels_in_unsolved_medium(landings_[b], handed.known);
                    if (flight_) {
                        counts_[b].first.heard = kept_ != nullptr ? &kept_->heard[b] : nullptr;
                        flight_->serve(front, 0, begin(b), end(b), landings_[b], records_[b], counts_[b].first,
                                       &first_sky_[b], known_.get());
                        if (kept_ == nullptr) {
                            landings_[b] = {};
                        }
                        return;
                    }
                    serve_pixels(front, lines_, begin(b), end(b), picture_, landings_[b], records_[b], counts_[b],
                                 &first_sky_[b], &other_sky_[b], known_.get(),
                                 options_.strategy == ReadStrategy::QUILL ? &places_[b] : nullptr);
                    landings_[b] = {};
                });
                for (const long n : unsolved) {
                    in_unsolved_medium_ += n;
                }
                // Flight calibrates over all lines of a repetition, so each has records of its own; what the first has
                // kept is there for all of them.
                const front::Landing none;
                for (int rep = 1; flight_ && rep < picture_.reps; ++rep) {
                    in_parallel(blocks_, [&](std::size_t b) {
                        const std::size_t at = blocks_ * static_cast<std::size_t>(rep) + b;
                        flight_->serve(front, rep, begin(b), end(b), none, records_[at], counts_[b].repeated,
                                       &other_sky_[at], known_.get());
                    });
                }
                if (flight_) {
                    flight_->take_nodes(carrier, &handed.known);
                }
            }

            // Those connections, once the light says where the sky stands open.
            void take_sky(const Carrier& carrier, const LightMaps& maps, const gaze::Handed& handed,
                          const front::LampIndex& lamps) {
                front::WorldInputs in;
                in.scene = &handed.scene;
                in.maps = &maps;
                in.known = &handed.known;
                in.lamps = &lamps;
                const front::World front(carrier, in, options_);
                // (By block, for its counts are its own.)
                in_parallel(blocks_, [&](std::size_t b) {
                    for (std::size_t at = b; at < records_.size(); at += blocks_) {
                        front.sky(first_sky_[at], records_[at], counts_[b].first);
                        front.sky(other_sky_[at], records_[at], counts_[b].repeated);
                        first_sky_[at] = {};
                        other_sky_[at] = {};
                    }
                });
                if (kept_ != nullptr && lamps.sky != nullptr) {
                    std::set<int> cells;
                    for (const front::Landing& l : landings_) {
                        for (const front::Landed& at : l.events) {
                            cells.insert(at.cell);
                        }
                    }
                    for (const int c : cells) {
                        kept_->sky_seen.push_back(lamps.sky->told(c));
                    }
                    kept_->sky_seen_parts = lamps.sky->parts();
                }
            }
            // Quill's scattered light, once the light is driven: the places look out, and the records get it.
            front::PlaceReport take_places(const Carrier& carrier, const LightMaps& maps, const gaze::Handed& handed,
                                           const front::LampIndex& lamps, const front::PlaceCounts& counts,
                                           const front::LitPatches& patches, const TurnedLamps& turned,
                                           std::vector<Real>* made) {
                front::WorldInputs in;
                in.lamps_turn = lamps_turn_;
                in.pairs = &turned.pairs;
                in.scene = &handed.scene;
                in.maps = &maps;
                in.known = &handed.known;
                in.lamps = &lamps;
                const front::World front(carrier, in, options_);
                const front::Light light(
                    carrier, {&handed.scene, &handed.solution, &handed.known, &handed.unanswered, nullptr}, options_);
                const front::Scattered scattered(carrier, handed.complement);
                ReadStats apart;  // (The read's own counts are those of its lines.)
                const front::PlaceReport report = front::light_by_places(
                    front, light, carrier, lines_.fine, counts, patches, scattered, places_, &records_, &apart, made);
                places_.clear();
                return report;
            }
            // By cell: whether an event behind a turn may read the scattered light by patch there.
            std::vector<char> asked_by_patch() const {
                std::vector<char> out(static_cast<std::size_t>(world_.carrier().count()));
                for (const front::OpenPlaces& of : places_) {
                    for (const front::OpenPlaces::At& e : of.events) {
                        if (e.scattered >= 0) {
                            out[static_cast<std::size_t>(e.cell)] = 1;
                        }
                    }
                }
                return out;
            }
            long skies_left() const {
                long sum = 0;
                for (std::size_t b = 0; b < records_.size(); ++b) {
                    for (const front::OpenSky* const of : {&first_sky_[b], &other_sky_[b]}) {
                        sum += std::count_if(of->events.begin(), of->events.end(), [](const front::OpenSky::At& at) {
                            return at.left > 0 || at.through_lobes >= 0;
                        });
                    }
                }
                return sum;
            }

            // By cell: whether a record reads its light.
            std::vector<char> named() const {
                std::vector<char> out(static_cast<std::size_t>(world_.carrier().count()));
                for (const front::Record& r : records_) {
                    r.name_cells(&out);
                }
                return out;
            }

            // The records read the light, and the back half makes the pixels of their answers.
            LookupPicture read(const Carrier& carrier, const gaze::Handed& handed, const Unfound* unfound) {
                const front::LightInputs in{&handed.scene, &handed.solution, &handed.known, &handed.unanswered,
                                            unfound};
                const bool flight = flight_ != nullptr;
                if (flight) {
                    read_flight(carrier, in, handed.complement);
                } else {
                    const front::Light light(carrier, in, options_);
                    in_parallel(blocks_, [&](std::size_t b) {
                        std::vector<LineAnswer> answers;
                        read_record(light, nullptr, records_[b], answers, counts_[b]);
                        weigh_pixels(answers, begin(b), end(b), picture_);
                        records_[b] = {};
                    });
                }
                for (const RayCounts& c : counts_) {
                    picture_.stats.add(c.first);
                    picture_.repeated_stats.add(c.repeated);
                    picture_.lines += flight ? 0 : c.lines;  // (FlightLines counts its own.)
                    picture_.repeated_lines += c.repeats;
                }
                return std::move(picture_);
            }

            std::size_t landing_bytes() const {
                std::size_t sum = 0;
                for (const front::Landing& l : landings_) {
                    sum += l.bytes();
                }
                return sum;
            }
            std::size_t record_bytes() const {
                std::size_t sum = flight_ ? flight_->bytes() : 0;
                for (const front::Record& r : records_) {
                    sum += r.bytes();
                }
                for (std::size_t b = 0; b < records_.size(); ++b) {
                    sum += first_sky_[b].bytes() + other_sky_[b].bytes();
                }
                return sum;
            }
            // Where the records stand.
            std::vector<Vec3> places() const {
                std::vector<Vec3> out;
                for (const front::Landing& l : landings_) {
                    for (const front::Landed& at : l.events) {
                        out.push_back(at.point);
                    }
                }
                return out;
            }
            long landed() const {
                long sum = 0;
                for (const front::Landing& l : landings_) {
                    sum += static_cast<long>(l.events.size());
                }
                return sum;
            }
            long in_unsolved_medium() const { return in_unsolved_medium_; }

        private:
            // How often the records of all blocks stand beside each other: Ray's hold every repetition of their lines.
            static std::size_t passes(const ReadOptions& options, int reps) {
                return options.strategy == ReadStrategy::FLIGHT ? static_cast<std::size_t>(reps) : 1;
            }

            // D, T and C of every line, and the calibration of C over all lines of a repetition.
            void read_flight(const Carrier& carrier, const front::LightInputs& in, const front::Complement& scattered) {
                const front::Scattered reading(carrier, scattered);
                const front::FlightLight light(carrier, in, reading, options_);
                for (int rep = 0; rep < picture_.reps; ++rep) {
                    in_parallel(blocks_, [&](std::size_t b) {
                        front::Record& record = records_[blocks_ * static_cast<std::size_t>(rep) + b];
                        flight_->read(light, rep, begin(b), end(b), record,
                                      rep == 0 ? counts_[b].first : counts_[b].repeated);
                        if (kept_ == nullptr || rep > 0) {
                            record = {};
                        }
                    });
                    flight_->finish(rep, rep == 0 ? picture_.stats : picture_.repeated_stats,
                                    kept_ != nullptr && rep == 0 ? &kept_->calibration : nullptr);
                }
                if (kept_ != nullptr) {
                    for (RayCounts& c : counts_) {
                        c.first.heard = nullptr;
                    }
                    records_.resize(blocks_);
                    kept_->charts = reading.kept_charts();
                    kept_->landings = std::move(landings_);
                    kept_->records = std::move(records_);
                    kept_->known = std::move(known_);
                }
                flight_.reset();
            }

            // What the beams of a block ask of one cell: the weights of its rows, each unknown once, and theirs in it.
            struct Asked {
                std::vector<front::Weight> row;
                Real weight = 0;
            };
            std::map<int, Asked> asked_in(std::size_t b, Real degrees) const {
                const front::Landing& landing = landings_[b];
                std::map<int, std::vector<front::Weight>> rows;
                std::map<int, Asked> out;
                std::size_t q = 0;
                for (std::size_t line = 0; line < landing.path.lines.size(); ++line) {
                    const Real beam = beam_of(b, line, degrees);
                    for (; q < landing.first_question_after(line); ++q) {
                        const front::Question& asks = landing.questions[q];
                        const Real share = beam * asks.share;
                        out[asks.cell].weight += share * asks.weight;
                        std::vector<front::Weight>& row = rows[asks.cell];
                        for (std::size_t k = asks.first; k < asks.first + static_cast<std::size_t>(asks.count); ++k) {
                            front::Weight w = landing.path.weights[k];
                            w.weight = share * w.weight;
                            row.push_back(w);
                        }
                    }
                }
                for (auto& [cell, row] : rows) {
                    const auto place = [](const front::Weight& w) { return std::pair(w.set, w.index); };
                    std::stable_sort(row.begin(), row.end(), [&](const front::Weight& x, const front::Weight& y) {
                        return place(x) < place(y);
                    });
                    std::vector<front::Weight>& to = out[cell].row;
                    for (const front::Weight& w : row) {
                        if (!to.empty() && place(to.back()) == place(w)) {
                            to.back().weight = to.back().weight + w.weight;
                        } else {
                            to.push_back(w);
                        }
                    }
                }
                return out;
            }
            // The solid angle that a line of the block stands for, over that of a beam.
            Real beam_of(std::size_t b, std::size_t line, Real degrees) const {
                const int per_pixel = picture_.lattice * picture_.lattice;
                const int p = begin(b) + static_cast<int>(line) / per_pixel, k = static_cast<int>(line) % per_pixel;
                const int i = (p % picture_.width) * picture_.lattice + k % picture_.lattice,
                          j = (p / picture_.width) * picture_.lattice + k / picture_.lattice;
                const CarryCamera& camera = lines_.fine;
                const Real side = 2 * std::tan(camera.fov_x_degrees * PI / 360) / static_cast<Real>(camera.width);
                const Real cosine = dot(camera.direction(i, j), normalize(camera.forward));
                const Real width = degrees * PI / 180;
                return side * side * cosine * cosine * cosine / (width * width);
            }

            int begin(std::size_t b) const { return static_cast<int>(b) * BLOCK; }
            int end(std::size_t b) const { return std::min(picture_.width * picture_.height, begin(b) + BLOCK); }

            // The cells that the lines meet first get their assets at once; one met later is made by the line that
            // meets it.
            void make_first_cells() {
                std::vector<std::set<int>> met(blocks_);
                const int lines = lines_.fine.width * lines_.fine.height, share = lines / static_cast<int>(blocks_) + 1;
                in_parallel(blocks_, [&](std::size_t b) {
                    const int first = static_cast<int>(b) * share;
                    for (int q = first; q < std::min(lines, first + share); ++q) {
                        const int c = lines_.uncut_meeting(q).cell;
                        if (c >= 0 && world_.cell(c).geometry.has_region()) {
                            met[b].insert(c);
                        }
                    }
                });
                std::set<int> all;
                for (std::set<int>& m : met) {
                    all.merge(m);
                }
                world_.make_assets({all.begin(), all.end()});
            }

            // A medium's row is the mean of what a line crosses; a cell that is not solved is asked by lines alone when
            // it is known not to be, and there the line is stopped by a draw instead.
            long pixels_in_unsolved_medium(const front::Landing& landing, const std::vector<char>& known) const {
                const int lines = picture_.lattice * picture_.lattice;
                long pixels = 0;
                for (std::size_t l = 0; l < landing.path.lines.size(); l += static_cast<std::size_t>(lines)) {
                    const std::size_t last =
                        std::min(landing.path.lines.size(), l + static_cast<std::size_t>(lines)) - 1;
                    bool found = false;
                    for (auto r = static_cast<std::size_t>(landing.path.lines[l].first_run);
                         r < static_cast<std::size_t>(landing.path.runs_end(last)); ++r) {
                        for (std::uint32_t s = landing.path.runs[r].first_step; s < landing.path.steps_end(r); ++s) {
                            const front::Step& step = landing.path.steps[s];
                            found = found || (step.kind == front::Step::Kind::ROW &&
                                              known[static_cast<std::size_t>(landing.path.rows[step.at].cell)] ==
                                                  ReadInputs::NOT_KNOWN);
                        }
                    }
                    pixels += found ? 1 : 0;
                }
                return pixels;
            }

            gaze::World& world_;
            const ReadOptions options_;
            // Whether the lamps' light by sharp turns comes from their side.
            const bool lamps_turn_;
            LookupPicture picture_;
            CameraLines lines_;
            const std::size_t blocks_;
            std::vector<front::Landing> landings_;
            // One after the other for the repetitions (`passes`), as the connections to the sky that are left.
            std::vector<front::Record> records_;
            // The connections to the sky still to be made, of the first repetitions and of the others.
            std::vector<front::OpenSky> first_sky_, other_sky_;
            // For Quill, the events whose scattered light is still to come.
            std::vector<front::OpenPlaces> places_;
            std::vector<RayCounts> counts_;
            long in_unsolved_medium_ = 0;
            std::unique_ptr<FlightLines> flight_;
            std::unique_ptr<const front::KnownLamps> known_;
            KeptRead* kept_ = nullptr;
        };

        // The lamps that the camera's events take each for itself and from a map: those of the events in no group, for
        // the others know a lamp or ask it by connections.
        std::vector<gaze::OwnLamp> lamps_with_maps(const gaze::World& world, const std::set<int>& taken,
                                                   const front::KnownLamps* known, const std::vector<Vec3>& places,
                                                   const ReadOptions& options) {
            std::vector<gaze::OwnLamp> out = gaze::lamps_for_themselves(
                world, taken, known == nullptr ? places : known->alone(), options.lamp_draws, options.lamp_near);
            out.erase(std::remove_if(out.begin(), out.end(), [](const gaze::OwnLamp& l) { return l.events == 0; }),
                      out.end());
            return out;
        }

    }  // namespace

    namespace {

        // The nodes that are open for the eye: it stands in them, or they span more than a pixel (docs/gaze.md 13).
        std::vector<char> open_for_eye(const gaze::World& world, const std::vector<const UnifiedCell*>& cells, Vec3 eye,
                                       Real pixel, bool standing_in_alone) {
            const ScaleTree& tree = *world.tree();
            std::vector<char> open(cells.size());
            for (std::size_t c = 0; c < cells.size(); ++c) {
                if (!tree.is_node(static_cast<int>(c))) {
                    continue;
                }
                const UnifiedCell& cell = *cells[c];
                const Vec3 own = cell.placement.to_local(eye);
                Real side = 0;
                bool inside = true;
                for (const FaceGeometry& face : cell.geometry.faces) {
                    side = std::max({side, length(face.eu), length(face.ev)});
                    inside = inside && dot(own - face.origin, face.normal()) <= 0;
                }
                const Vec3 to = cell.placement.origin - eye;
                open[c] = inside || (!standing_in_alone && side > pixel * length(to)) ? 1 : 0;
            }
            return open;
        }

        // `pixels`: of the picture. The weights of the events say how they share them.
        std::map<int, LitCell> lit_cells(gaze::World& world, const gaze::Frame& frame, long pixels) {
            std::map<int, LitCell> out;
            for (const int cell : frame.region.cells) {
                LitCell of;
                for (const PrivateSet& set : world.asset(cell).broad.sets) {
                    for (const PrivatePlace& place : set.places) {
                        of.area += place.area;
                    }
                }
                Colour flux{};
                if (const auto laid = frame.sources.laid.find(cell); laid != frame.sources.laid.end()) {
                    for (const std::vector<Colour>* const some : {&laid->second.in, &laid->second.met}) {
                        for (const Colour& c : *some) {
                            flux = flux + c;
                        }
                    }
                }
                if (of.area > 0) {
                    of.irradiance = std::max({flux.x, flux.y, flux.z}) / of.area;
                    out[cell] = of;
                }
            }
            Real all = 0;
            for (const gaze::FirstEvent& event : frame.measurement.events) {
                all += event.weight;
            }
            for (const gaze::FirstEvent& event : frame.measurement.events) {
                if (const auto at = out.find(event.cell); at != out.end()) {
                    at->second.pixels += static_cast<Real>(pixels) * event.weight / all;
                }
            }
            return out;
        }

    }  // namespace

    FusedRead solve_and_read(gaze::World& world, const CarryCamera& camera, const gaze::GazeCounts& given,
                             const ReadCounts& read) {
        gaze::GazeCounts counts = given;
        std::vector<const UnifiedCell*> all;
        if (world.tree() != nullptr) {
            if (read.reps > 1) {
                throw std::invalid_argument("fused: a world with a tree is read once");
            }
            counts.eye = camera.position;
            counts.pixel = 2 * std::tan(camera.fov_x_degrees * PI / 360) / static_cast<Real>(camera.width);
            // For the beams every node is open that is more than a pixel: they walk down the tree by what they see.
            all = world.all_cells();
            world.open(open_for_eye(world, all, counts.eye, counts.pixel, false));
        }
        ReadOptions options = read.options;
        const int empty = empty_of(world.carrier());
        options.sky_by_places = options.sky_by_places && options.strategy == ReadStrategy::QUILL && empty >= 0 &&
                                front::sky_fits_places(world.carrier().cell(empty), read.places);
        const bool flight = options.strategy == ReadStrategy::FLIGHT;
        const bool quill = options.strategy == ReadStrategy::QUILL;
        if ((options.strategy != ReadStrategy::RAY && !flight && !quill) || options.shell > 1) {
            throw std::invalid_argument("fused: the read is Ray, Flight or Quill, without a control of its lines");
        }
        if (counts.turned_later && !(read.turned.least > 0)) {
            throw std::invalid_argument("fused: the lamps' light after turns is left for lines that are not sent");
        }
        if (counts.history != (flight || quill)) {
            throw std::invalid_argument("fused: the light is kept by its history for Flight and Quill, not for Ray");
        }
        using Clock = std::chrono::steady_clock;
        auto start = Clock::now();
        std::clock_t used = std::clock();
        const auto lap = [&start, &used](Real* processors) {
            const auto now = Clock::now();
            const Real seconds = std::chrono::duration<Real>(now - start).count();
            start = now;
            const std::clock_t then = std::exchange(used, std::clock());
            *processors = static_cast<Real>(used - then) / static_cast<Real>(CLOCKS_PER_SEC);
            return seconds;
        };
        FusedRead out;
        // 1. The beams land.
        front::LampIndex lamps;
        lamps.index = options.lamp_draws > 0 ? &world.source_index() : nullptr;
        Beams beams(world, camera, options, read.lattice, read.reps, read.raster, read.turned.least > 0);
        if (read.keep && flight) {
            out.kept = std::make_unique<KeptRead>();
            beams.keep(out.kept.get());
        }
        beams.land(lamps);
        lamps.drawn = world.tree() != nullptr && lamps.index != nullptr &&
                      front::drawable_lamps(world.carrier(), *lamps.index) > options.lamp_draws;
        out.records = beams.landed();
        out.landing_bytes = beams.landing_bytes();
        out.seconds.land = lap(&out.processors.land);
        // 2 to 4. They ask, the region answers, and the sources lay their light on it.
        gaze::Measurement measurement = beams.ask(counts.beam_degrees);
        if (world.tree() != nullptr) {
            measurement.receivers = beams.receivers(counts.beam_degrees);
            measurement.landed_in = &world.carrier();
            measurement.lamps_there = &world.source_index();
            // What they did not come to is closed again.
            std::vector<char> open = open_for_eye(world, all, counts.eye, counts.pixel, true);
            for (const gaze::FirstEvent& event : measurement.events) {
                for (int p = world.tree()->parent[static_cast<std::size_t>(event.cell)]; p >= 0;
                     p = world.tree()->parent[static_cast<std::size_t>(p)]) {
                    open[static_cast<std::size_t>(p)] = 1;
                }
            }
            world.open(open);
        }
        out.seconds.ask = lap(&out.processors.ask);
        gaze::Frame& frame = out.frame;
        frame = gaze::lit_frame(world, std::move(measurement), counts);
        out.seconds.region = frame.seconds.region;
        out.seconds.sources = frame.seconds.sources;
        lap(&out.processors.region);
        // 4. In the same step the records get theirs: what the region knows now is all they need.
        gaze::Handed handed = gaze::hand_cells(world, frame.region);
        std::vector<const UnifiedCell*> cells;
        for (int c = 0; c < world.carrier().count(); ++c) {
            cells.push_back(&world.cell(c));
        }
        for (std::size_t k = 0; k < frame.region.cells.size(); ++k) {
            cells[static_cast<std::size_t>(frame.region.cells[k])] = &handed.bound[k];
        }
        for (const auto& [c, cell] : handed.passed) {
            cells[static_cast<std::size_t>(c)] = &cell;
        }
        if (options.lamp_draws > 0) {
            lamps.index = &world.source_index();  // (of what stands now)
            lamps.seen = gaze::seen_lamps(world, frame.region);
        }
        const Carrier as_met(cells);
        const front::KnownLamps* const known = beams.learn(as_met, lamps);
        out.known = known != nullptr ? known->report() : std::string();
        out.seconds.known = lap(&out.processors.known);
        // The lamps that a record takes for itself, by the records: each repetition takes them again.
        LampMaps lamp_maps(read.maps.side > 0
                               ? lamps_with_maps(world, frame.sources.taken, known, beams.places(), options)
                               : std::vector<gaze::OwnLamp>{},
                           static_cast<Real>(read.reps), gaze::asked_pieces(handed, frame.region), read.maps, &cells);
        const Carrier carrier(cells);
        lamp_maps.make(carrier);
        out.maps = read.maps.side > 0 ? lamp_maps.report(frame.sources.taken.size()) : std::string();
        out.seconds.maps = lap(&out.processors.maps);
        UnfoundDeposits deposits = gaze::unfound_deposits(carrier, handed, frame);
        TurnedLamps light_turned;
        if (read.turned.least > 0) {
            TurnedLampCounts turned = read.turned;
            turned.pixels = static_cast<long>(camera.width) * camera.height;
            turned.event_lines = options.g * options.g * read.lattice * read.lattice * read.reps;
            light_turned = turned_lamps(carrier, handed.scene, world.source_index(),
                                        gaze::lines_to_turn(world, frame.region, counts.line_price),
                                        lit_cells(world, frame, turned.pixels), turned,
                                        {counts.branch_target, options.max_events, options.max_steps,
                                         options.lamps_in_mirrors(), counts.turned_later},
                                        counts.stream);
            deposits.append(std::move(light_turned.rest));
            out.turned = std::move(light_turned.report);
        }
        out.seconds.turned = lap(&out.processors.turned);
        std::unique_ptr<Unfound> unfound = deposits.empty() ? nullptr
                                                            : unfound_places(static_cast<std::size_t>(carrier.count()),
                                                                             deposits, frame.unfound_directions);
        const LightMaps maps(carrier, lamp_maps.given(), read.edge, read.patch_split, options.direct);
        // For Flight and Quill, which cells will have a record of the scattered light and which states of it may be
        // open.
        const front::ScatteredBefore before =
            flight || quill ? gaze::scattered_before(world, frame.region) : front::ScatteredBefore{};
        beams.serve(carrier, maps, handed, lamps, unfound.get(), light_turned, before);
        out.pixels_in_unsolved_medium = beams.in_unsolved_medium();
        out.record_bytes = beams.record_bytes();
        out.seconds.serve = lap(&out.processors.serve);
        if (counts.turned_later) {
            gaze::add_turned(world, frame.region, counts, light_turned.pairs, options.lamps_in_mirrors(),
                             light_turned.landed, &frame.sources);
        }
        // 5. The light is driven.
        frame.light = gaze::drive(world, frame.region, frame.sources, counts);
        out.seconds.light = lap(&out.processors.light);
        // 6 and 7. Of the light only what the records name is made ready.
        const std::vector<char> named = beams.named();
        for (const int c : frame.region.cells) {
            out.cells_named += named[static_cast<std::size_t>(c)] != 0 ? 1 : 0;
        }
        // (A place may see any cell.)
        const std::vector<char> by_patch = quill ? beams.asked_by_patch() : std::vector<char>{};
        gaze::hand_light(world, frame, quill ? nullptr : &named, &handed, quill ? &by_patch : nullptr);
        if (unfound) {
            give_unfound_field(carrier, handed.scene, handed.solution, deposits, unfound.get());
        }
        out.seconds.hand = lap(&out.processors.hand);
        std::unique_ptr<const front::SkySeen> sky;
        const auto ask_sky = [&] {
            // The one thing that asks the world after the light: where to look for the sky is known best from the light
            // that came by the ways that look at it.
            if (const long left = beams.skies_left(); left > 0) {
                out.skies = left;
                sky = gaze::seen_sky(world, carrier, handed, frame.region, counts);
                lamps.sky = sky.get();
                beams.take_sky(carrier, maps, handed, lamps);
            }
            out.seconds.sky = lap(&out.processors.sky);
        };
        const auto ask_places = [&] {
            if (quill) {
                out.places = beams
                                 .take_places(carrier, maps, handed, lamps, read.places,
                                              gaze::lit_patches(world, frame), light_turned, &out.place_list)
                                 .text();
            }
            out.seconds.places = lap(&out.processors.places);
        };
        // (An event that a place covers has the sky from there: then the places go first.)
        if (options.sky_by_places) {
            ask_places();
            ask_sky();
        } else {
            ask_sky();
            ask_places();
        }
        out.picture = beams.read(carrier, handed, unfound.get());
        if (out.kept) {
            out.kept->lamps_seen = lamps.seen;
            out.kept->unfound = std::move(unfound);
            out.kept->scattered = std::move(handed.complement);
            for (std::map<std::string, std::vector<Colour>>& products : handed.solution.products) {
                out.kept->arriving.push_back(std::move(products["arrival_field"]));
                out.kept->leaving.push_back(std::move(products["leaving_landed"]));
            }
        }
        out.seconds.read = lap(&out.processors.read);
        out.operations = operations(frame, out.picture, false, &lamp_maps);
        return out;
    }

    std::string operations(const gaze::Frame& frame, const LookupPicture& picture, bool measured,
                           const LampMaps* maps) {
        const gaze::Measurement& m = frame.measurement;
        const gaze::LookCounts& looks = frame.region.looks;
        const gaze::Sources& sources = frame.sources;
        const auto both = [&](auto of) {
            return static_cast<long long>(of(picture.stats)) + static_cast<long long>(of(picture.repeated_stats));
        };
        const long long steps = both([](const ReadStats& s) { return s.steps; }),
                        landing = both([](const ReadStats& s) { return s.landing_steps; });
        std::string text;
        const auto line = [&text](const char* what, std::initializer_list<std::pair<const char*, long long>> counts) {
            text += "operations: ";
            text += what;
            const char* between = ": ";
            for (const auto& [name, count] : counts) {
                text += between + std::to_string(count) + " " + name;
                between = ", ";
            }
            text += "\n";
        };
        line("the measurement's lines from the camera",
             {{"lines", measured ? m.lines : 0},
              {"segments", measured ? m.segments : 0},
              {"events", measured ? static_cast<long long>(m.events.size()) : 0}});
        line("the read's lines from the camera",
             {{"lines", picture.lines + picture.repeated_lines},
              {"segments", landing},
              {"events", both([](const ReadStats& s) { return s.camera_events; })}});
        line("looks of the faces", {{"entries", looks.looks},
                                    {"directions of faces", looks.directions},
                                    {"points", looks.points},
                                    {"lines", looks.lines},
                                    {"segments", looks.segments}});
        line("sources to the faces", {{"connections", sources.connections},
                                      {"lines to lamps", sources.lamps.lines},
                                      {"of them to near lamps", sources.lamps.near_lines},
                                      {"lines", sources.lines},
                                      {"of them divided for others", sources.divided},
                                      {"segments", sources.segments}});
        line("lamps and sky at the camera's events",
             {{"connections", both([](const ReadStats& s) { return s.connections; })},
              {"blocked", both([](const ReadStats& s) { return s.blocked; })},
              {"of them to the sky", both([](const ReadStats& s) { return s.broad_walks; })},
              {"lamps seen whole", both([](const ReadStats& s) { return s.lamps_whole; })}});
        line("the lamps' maps", {{"maps", maps != nullptr ? static_cast<long long>(maps->count()) : 0},
                                 {"lattice points", maps != nullptr ? maps->lattice_points() : 0},
                                 {"events that look them up", both([](const ReadStats& s) { return s.arrival_map; })}});
        line("continued lines", {{"lines", both([](const ReadStats& s) { return s.lattice_lines; })},
                                 {"segments", steps - landing},
                                 {"places read", both([](const ReadStats& s) { return s.lookup_events; })}});
        if (const long long cut = both([](const ReadStats& s) { return s.cut_pixels; }); cut > 0) {
            line("pixels asked line by line among cells that light passes in part",
                 {{"pixels", cut},
                  {"answers", both([](const ReadStats& s) { return s.cut_answers; })},
                  {"cells asked", both([](const ReadStats& s) { return s.cut_cells; })},
                  {"at most by one", std::max(picture.stats.cut_most, picture.repeated_stats.cut_most)}});
        }
        const long long taken = both([](const ReadStats& s) { return s.flight_hits + s.flight_chain; });
        if (taken > 0) {
            line("the scattered light by patch",
                 {{"events", taken},
                  {"of them behind a turn", both([](const ReadStats& s) { return s.flight_chain; })},
                  {"in doubt before the light", both([](const ReadStats& s) { return s.flight_doubted; })},
                  {"read by the Ray rule for want of it", both([](const ReadStats& s) { return s.flight_refused; })},
                  {"of them for a direction that no patch faces",
                   both([](const ReadStats& s) { return s.projection_unfaced; })}});
        }
        return text;
    }

    std::string FusedRead::report() const {
        char text[1024];
        const auto shown = [](auto v) { return static_cast<double>(v); };
        const Real pixels = static_cast<Real>(picture.width) * static_cast<Real>(picture.height);
        std::snprintf(
            text, sizeof text,
            "fused: %ld records where %ld beams landed; held at most %.3f GB of landings, then %.3f GB of "
            "records\n"
            "fused: %ld of the %zu cells in the solve are read; %ld of %.0f pixels cross the medium of a cell "
            "that is not; %ld events took the sky after the light\n"
            "seconds: frame %.3f: beams land %.3f, they ask %.3f, region %.3f, sources %.3f, lamps known %.3f, lamps' "
            "maps %.3f, their turned light %.3f, records "
            "served "
            "%.3f, light %.3f, handed over %.3f, their sky %.3f, records read %.3f\n",
            records, picture.lines, shown(landing_bytes) / 1e9, shown(record_bytes) / 1e9, cells_named,
            frame.region.cells.size(), pixels_in_unsolved_medium, shown(pixels), skies, shown(seconds.whole()),
            shown(seconds.land), shown(seconds.ask), shown(seconds.region), shown(seconds.sources),
            shown(seconds.known), shown(seconds.maps), shown(seconds.turned), shown(seconds.serve),
            shown(seconds.light), shown(seconds.hand), shown(seconds.sky), shown(seconds.read));
        const std::string by_places =
            places.empty() ? places : places + "seconds: the places " + std::to_string(shown(seconds.places)) + "\n";
        const Seconds& p = processors;
        char used[400];
        std::snprintf(
            used, sizeof used,
            "processors: frame %.2f s: beams land %.2f, they ask %.2f, region and sources %.2f, lamps known "
            "%.2f, lamps' maps %.2f, their turned light %.2f, records served %.2f, light %.2f, handed over %.2f, "
            "their sky %.2f, places %.2f, records read %.2f\n",
            shown(p.whole()), shown(p.land), shown(p.ask), shown(p.region), shown(p.known), shown(p.maps),
            shown(p.turned), shown(p.serve), shown(p.light), shown(p.hand), shown(p.sky), shown(p.places),
            shown(p.read));
        return known + maps + turned + operations + by_places + text + used;
    }

}  // namespace bolt::fused
