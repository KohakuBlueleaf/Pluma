#include "bolt/backend/read/front/ask.hpp"

#include <algorithm>
#include <map>
#include <stdexcept>
#include <utility>

#include "bolt/backend/read/lights.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/query_counts.hpp"
#include "bolt/unified/locate.hpp"

#include "service.hpp"

namespace bolt::front {

    // A camera line on its way to its events.
    class World::Landings : public World::Walk {
    public:
        Landings(const World& world, Landing& landing, ReadStats& stats)
            : Walk(world, landing.path, stats), landing_(landing) {
            question_ = world.asks_scattered_ ? &asked_ : nullptr;
        }

        void land(const FirstMeeting& meeting, std::uint64_t line, int rep);

    private:
        Packet first(const FirstMeeting& meeting);
        void cut(Packet& p) override;
        void wrote(const Packet& p, const Answer& a, std::uint32_t first) override;
        bool event(Packet& p, const Line& line, const Answer& a, std::uint32_t row) override;
        void open_slot(const Packet& p, const Event& e, const GoesOn& g, std::uint64_t key, Real floor) override;
        int looks_through_lobes() const override {
            return w_.lamps_.has_sky() ? static_cast<int>(landing_.events.size()) : -1;
        }
        void brought_sky(std::size_t light, int event) override {
            landing_.lobe_sky.push_back({static_cast<std::uint32_t>(light), static_cast<std::uint32_t>(event)});
        }
        void undecided(int lamp, int turned_by, Way way) override {
            landing_.undecided.push_back({static_cast<std::uint32_t>(out_.light.size()), lamp, turned_by, way});
        }

        Landing& landing_;
        const SkyEvent* sky_ = nullptr;
        const PixelCut* cut_ = nullptr;
        // The question of the cell that answered last.
        CellQuestion asked_;
    };

    World::World(const Carrier& carrier, const WorldInputs& inputs, const ReadOptions& options)
        : carrier_(carrier), in_(inputs), options_(options), lamps_(carrier, *inputs.maps, options_, inputs.lamps),
          turns_(carrier, options.lamps_in_mirrors()),
          event_limit_(options.max_read_events > 0 ? std::min(options.max_read_events, options.max_events)
                                                   : options.max_events),
          flight_(options.strategy == ReadStrategy::FLIGHT),
          asks_scattered_(flight_ || options.strategy == ReadStrategy::QUILL) {
        if (options.push != 1 || options.gather != GatherMode::SPLIT || options.g < 1 || options.g_direct < 1 ||
            options.g_direct_surface < 1 || options.max_events < 1 || options.max_steps < 1) {
            throw std::invalid_argument("front: the lines are continued once, by a lattice of g x g, and every count "
                                        "is 1 or more");
        }
        if (options.shell > 1 && inputs.scene == nullptr) {
            throw std::invalid_argument("front: the control of a line needs the entries of the cells");
        }
        if (options.shell > 1 && flight_) {
            throw std::invalid_argument("front: the lines of Flight have no control");
        }
        for (int c = 0; c < carrier.count(); ++c) {
            const UnifiedCell& cell = carrier.cell(c);
            locators_.push_back(cell.geometry.has_region() && inputs.scene != nullptr
                                    ? std::make_unique<EntryLocator>(
                                          cell.geometry, inputs.scene->cell_entries[static_cast<std::size_t>(c)])
                                    : nullptr);
            if (cell.abilities.has(Ability::EMPTY)) {
                empty_ = c;
            }
            if (asks_scattered_) {
                const std::vector<std::string> names = cell.callbacks.product_names();
                const auto found = std::find(names.begin(), names.end(), ARRIVAL_FIELD);
                arriving_set_.push_back(found == names.end() ? -1 : static_cast<int>(found - names.begin()));
            }
        }
    }

    void World::land(const FirstMeeting& meeting, std::uint64_t line, int rep, Landing& landing,
                     ReadStats& stats) const {
        Landings(*this, landing, stats).land(meeting, line, rep);
    }

    void World::serve(const Landing& landing, std::size_t line, Record& record, ReadStats& stats, OpenSky* later,
                      KeptEvent* keep) const {
        if (flight_) {
            serve_flight(landing, line, record, stats, later, keep, nullptr);
        } else {
            Service(*this, landing, record, stats, later).serve(line);
        }
    }

    bool World::has_scattered(int cell) const {
        const auto c = static_cast<std::size_t>(cell);
        return in_.scattered != nullptr && c < in_.scattered->given.size() && in_.scattered->given[c] != 0;
    }

    void World::sky(const OpenSky& open, Record& record, ReadStats& stats) const {
        std::vector<char> asked(open.events.size());
        for (const OpenSky::At& at : open.events) {
            const Event e{at.cell, at.answer, at.point, at.stream, at.sample, at.key, at.group};
            if (stats.heard != nullptr) {
                stats.heard->event = at.heard;
            }
            const Colour broad = at.left > 0 ? at.left * lamps_.broad_at(e, at.camera, stats) : Colour{};
            record.light[at.light] = at.weight * broad;
            if (at.through_lobes >= 0 && lamps_.asks_sky(e, at.direct + largest(broad))) {
                record.light[static_cast<std::size_t>(at.through_lobes)] =
                    at.weight * lamps_.sky_through_lobes(e, stats);
                asked[static_cast<std::size_t>(&at - open.events.data())] = 1;
            }
        }
        for (const OpenSky::Brought& b : open.brought) {
            if (asked[b.at] != 0) {
                record.light[b.light] = {};
            }
        }
    }

    void World::Service::leave_sky(const Event& e, Colour weight, bool camera, Part part) {
        if (later_ == nullptr || !cell(e.cell).rays.kernel) {
            return;
        }
        step(Step::Kind::LIGHT, out_.light.size(), part);
        later_->events.push_back({static_cast<std::uint32_t>(out_.light.size()), e.cell, e.answer, e.point, weight,
                                  e.stream, e.sample, e.key, camera, e.group});
        if (st_.heard != nullptr) {
            later_->events.back().heard = st_.heard->event;
        }
        out_.light.push_back({});
    }

    void World::Landings::land(const FirstMeeting& meeting, std::uint64_t line, int rep) {
        stream_ = mix64(line ^ mix64(w_.options_.stream));
        sample_ = static_cast<std::uint64_t>(rep);
        cut_ = meeting.cut.get();
        sky_ = meeting.sky.present() && cut_ == nullptr ? &meeting.sky : nullptr;
        const long long walked = st_.walked_from_camera, steps = st_.steps;
        const std::size_t first_run = out_.runs.size();
        landing_.first_event.push_back(static_cast<std::uint32_t>(landing_.events.size()));
        landing_.first_question.push_back(static_cast<std::uint32_t>(landing_.questions.size()));
        stack_.push_back(first(meeting));
        run();
        st_.landing_steps += st_.steps - steps;
        out_.lines.push_back(
            {static_cast<std::int32_t>(first_run), meeting.cell, rep, random_, st_.walked_from_camera != walked});
    }

    void World::Service::serve(std::size_t line) {
        const Record& path = landing_.path;
        const AskedLine& landed = path.lines[line];
        const long long area_draws = st_.area_draws;
        random_ = landed.random;
        lobes_.clear();
        const auto begin = static_cast<std::size_t>(landed.first_run),
                   end = static_cast<std::size_t>(path.runs_end(line));
        const std::size_t first_run = out_.runs.size();
        std::vector<std::int32_t> run_of(end - begin);
        std::size_t next = landing_.first_event[line];
        const std::size_t events_end = landing_.events_end(line);
        for (std::size_t r = begin; r < end; ++r) {
            const Run& run_here = path.runs[r];
            run_ = static_cast<int>(out_.runs.size());
            run_of[r - begin] = run_;
            out_.runs.push_back({run_here.from < 0 ? -1 : run_of[static_cast<std::size_t>(run_here.from) - begin],
                                 run_here.divisor, static_cast<std::uint32_t>(out_.steps.size()), run_ + 1});
            take_over(r);
            if (next < events_end && landing_.events[next].run == static_cast<std::int32_t>(r)) {
                const Landed& at = landing_.events[next++];
                stream_ = at.stream;
                sample_ = at.sample;
                if (st_.heard != nullptr) {
                    st_.heard->event = static_cast<std::uint32_t>(&at - landing_.events.data());
                }
                light_of(at);
                // The continued lines of an event come before the branches that left it.
                run();
            }
        }
        // The runs that branched from one follow it at once.
        for (std::size_t r = out_.runs.size(); r-- > first_run;) {
            if (out_.runs[r].from >= 0) {
                std::int32_t& after = out_.runs[static_cast<std::size_t>(out_.runs[r].from)].after;
                after = std::max(after, out_.runs[r].after);
            }
        }
        out_.lines.push_back({static_cast<std::int32_t>(first_run), landed.cell, landed.repetition,
                              random_ || st_.area_draws != area_draws, landed.walked});
    }

    bool World::Service::keeps_sky(std::uint32_t light) {
        const std::vector<LobeSky>& all = landing_.lobe_sky;
        const auto at = std::lower_bound(all.begin(), all.end(), light,
                                         [](const LobeSky& s, std::uint32_t l) { return s.light < l; });
        if (at == all.end() || at->light != light) {
            return true;
        }
        const auto of =
            std::find_if(lobes_.rbegin(), lobes_.rend(), [&](const Lobes& l) { return l.event == at->event; });
        if (of == lobes_.rend()) {
            return true;
        }
        if (of->later >= 0) {
            later_->brought.push_back(
                {static_cast<std::uint32_t>(out_.light.size()), static_cast<std::uint32_t>(of->later)});
        }
        return !of->asked;
    }

    bool World::Service::from_lamp(std::uint32_t light) const {
        const std::vector<UndecidedLight>& all = landing_.undecided;
        const auto at = std::lower_bound(all.begin(), all.end(), light,
                                         [](const UndecidedLight& u, std::uint32_t k) { return u.light < k; });
        return at != all.end() && at->light == light && w_.in_.pairs != nullptr &&
               w_.in_.pairs->has(at->lamp, at->turned_by, at->way);
    }

    void World::Service::take_over(std::size_t r) {
        const Record& path = landing_.path;
        for (std::uint32_t s = path.runs[r].first_step; s < path.steps_end(r); ++s) {
            const Step& from = path.steps[s];
            switch (from.kind) {
                case Step::Kind::LIGHT:
                    if (!from_lamp(from.at) && keeps_sky(from.at)) {
                        light(path.light[from.at], from.part);
                    }
                    break;
                case Step::Kind::ROW: {
                    const Row& of = path.rows[from.at];
                    if (!known(of.cell)) {
                        break;
                    }
                    const auto at = path.weights.begin() + of.first;
                    const std::size_t first = out_.weights.size();
                    out_.weights.insert(out_.weights.end(), at, at + of.count);
                    row(of.cell, first, static_cast<std::size_t>(of.count), of.kind, of.point);
                    break;
                }
                case Step::Kind::FACE: {
                    const Face& of = path.faces[from.at];
                    if (!known(of.cell)) {
                        unknown(of.weight);
                        break;
                    }
                    step(Step::Kind::FACE, out_.faces.size());
                    out_.faces.push_back(of);
                    break;
                }
                case Step::Kind::UNKNOWN:
                    unknown(path.unknown[from.at]);
                    break;
                case Step::Kind::CROSSING:
                case Step::Kind::SCATTERED:
                    throw std::logic_error("front: a line on its way to its first event reads no light but on its way");
            }
        }
    }

    World::Packet World::Landings::first(const FirstMeeting& meeting) {
        Packet p;
        p.point = meeting.origin;
        p.direction = meeting.direction;
        p.key = mix64(stream_ ^ mix64(sample_ + 1));
        if (meeting.cut) {
            p.to_cut = p.past_cut = true;
            if (meeting.cut->inside >= 0) {
                p.at = Packet::At::INSIDE;
                p.cell = meeting.cut->inside;
            }
            return p;
        }
        if (meeting.cell < 0) {
            p.leaves = true;
        } else if (meeting.entered) {
            entry_hint_ = meeting.visibility_hint;
            p.at = Packet::At::ENTER;
            p.cell = meeting.cell;
            p.face = meeting.face;
            p.st = meeting.st;
            p.point = meeting.point;
            p.travelled = length(meeting.point - meeting.origin);
        } else if (meeting.inside == meeting.cell) {
            p.at = Packet::At::INSIDE;
            p.cell = meeting.cell;
        } else {
            // The camera's map gave no entry: the line is walked from the camera.
            ++st_.walked_from_camera;
            ++st_.primary_walks;
            if (meeting.inside >= 0) {
                p.at = Packet::At::INSIDE;
                p.cell = meeting.inside;
            }
        }
        return p;
    }

    // Every line asks its cells from the front to the back, each with what the last has left; one of them goes on for
    // all, drawn in proportion to what it has left, with the whole of it.
    void World::Landings::cut(Packet& p) {
        const PixelCut& pixel = *cut_;
        const Real share = Real(1) / static_cast<Real>(pixel.ways.size());
        std::vector<Colour> left;
        std::vector<Real> up_to;
        Real sum = 0;
        // By cell what the lines ask of it, and what they carry there.
        struct Asked {
            std::vector<Weight> row;
            Real weight = 0;
        };
        std::map<int, Asked> asked;
        Colour shines{};
        for (const PixelCut::Way& way : pixel.ways) {
            Colour weight{share, share, share};
            for (const PixelCut::Entered& e : way.through) {
                if (!(largest(weight) > 0)) {
                    break;
                }
                const UnifiedCell& c = cell(e.cell);
                Asked& of = asked[e.cell];
                Line line;
                line.carries = Line::Carries::RADIANCE;
                line.start = Line::Start::ENTER;
                line.face = e.face;
                line.st = e.st;
                line.direction = c.placement.to_local_direction(normalize(pixel.toward(way.at)));
                line.weight = weight;
                of.weight += largest(weight);
                RowNotes notes(known(e.cell) ? &of.row : nullptr);
                const Answer a = c.rays.answer(line, notes);
                weight = a.weight;
                shines = shines + a.radiance;
                ++st_.cut_answers;
            }
            left.push_back(weight);
            sum += largest(weight);
            up_to.push_back(sum);
        }
        for (auto& [number, of] : asked) {
            const auto place = [](const Weight& w) { return std::pair(w.set, w.index); };
            std::stable_sort(of.row.begin(), of.row.end(),
                             [&](const Weight& a, const Weight& b) { return place(a) < place(b); });
            const auto first = static_cast<std::uint32_t>(out_.weights.size());
            for (const Weight& w : of.row) {
                if (out_.weights.size() > first && place(out_.weights.back()) == place(w)) {
                    out_.weights.back().weight = out_.weights.back().weight + w.weight;
                } else {
                    out_.weights.push_back(w);
                }
            }
            const std::size_t count = out_.weights.size() - first;
            if (w_.in_.asks && count > 0) {
                landing_.questions.push_back({number, first, static_cast<std::int32_t>(count), p.share, of.weight});
            }
            row(number, first, count, Row::Kind::SEGMENT, {});
            st_.rows_written += count > 0 ? 1 : 0;
        }
        if (largest(shines) > 0) {
            light(shines);
        }
        ++st_.cut_pixels;
        st_.cut_cells += static_cast<long>(asked.size());
        st_.cut_most = std::max(st_.cut_most, static_cast<long>(asked.size()));
        p.weight = {};
        if (!(sum > 0)) {
            return;
        }
        random_ = true;
        const Real at = uniform(p, PURPOSE_PIXEL_REGION) * sum;
        std::size_t k = 0;
        while (k + 1 < up_to.size() && !(at < up_to[k])) {
            ++k;
        }
        while (!(largest(left[k]) > 0)) {
            --k;  // (the last that leaves anything, where rounding runs past the end)
        }
        // (One colour stands for all: each channel by its own share of what is left there.)
        p.weight = (sum / largest(left[k])) * left[k];
        p.direction = normalize(pixel.toward(pixel.ways[k].at));
        passed_.clear();
        for (const PixelCut::Entered& e : pixel.ways[k].through) {
            passed_.push_back(e.cell);
        }
    }

    void World::Landings::wrote(const Packet& p, const Answer&, std::uint32_t first) {
        const std::size_t count = out_.weights.size() - first;
        if (w_.in_.asks && count > 0) {
            landing_.questions.push_back({p.cell, first, static_cast<std::int32_t>(count), p.share, largest(p.weight)});
        }
    }

    // A camera event ends its run: the record of it is all that serves it.
    bool World::Landings::event(Packet& p, const Line& line, const Answer& a, std::uint32_t row_first) {
        const int i = p.cell;
        ++p.events;
        ++st_.camera_events;
        const Event e{i, a, cell(i).placement.to_world(a.point), stream_, sample_, p.key};
        const bool clean = p.events == 1 && p.share == 1 && p.weight.x == 1 && p.weight.y == 1 && p.weight.z == 1 &&
                           out_.steps.size() == out_.runs[static_cast<std::size_t>(run_)].first_step;
        own_light(p, a, Part::VALUE);
        // The weight goes on through the event: of its row the segment's light is read (its first weights), and of the
        // rest what no line finds.
        const std::size_t written = out_.weights.size() - row_first;
        const std::size_t segment = std::min(written, static_cast<std::size_t>(std::max(a.segment_row_items, 0)));
        // (Quill reads it behind a turn alone.)
        const bool scattered = w_.asks_scattered_ && (w_.flight_ || p.events > 1) && written > 0 && segment == 0 &&
                               !a.value && cell(i).rays.kernel && cell(i).rays.line &&
                               cell(i).abilities.has(Ability::FLIGHT_PARTITION) &&
                               (a.flight_diffuse_row || a.flight_directional_row);
        const bool keeps_row = written > segment && (scattered || w_.in_.asks || (w_.in_.unfound && cell(i).rays.line));
        out_.weights.resize(row_first + (keeps_row ? written : segment));
        row(i, row_first, segment, Row::Kind::SEGMENT, a.point);
        Landed at;
        at.run = run_;
        at.cell = i;
        at.answer = a;
        at.point = e.point;
        at.weight = p.weight;
        at.stream = stream_;
        at.sample = sample_;
        at.key = p.key;
        at.events = p.events;
        at.steps = p.steps;
        at.travelled = p.travelled;
        at.share = p.share;
        at.branch_gain = p.branch_gain;
        at.lattice_spent = p.lattice_spent;
        at.beside = p.beside;
        at.after_lobe = p.given && p.way == Way::STRAIGHT;
        if (sky_ != nullptr && p.events == 1 && sky_->same(i, e.point, a.visibility.key)) {
            at.sky = *sky_;
        }
        at.first_weight = static_cast<std::uint32_t>(row_first + segment);
        at.weight_count = keeps_row ? static_cast<std::int32_t>(written - segment) : 0;
        at.clean = clean;
        if (scattered) {
            at.scattered = static_cast<std::int32_t>(out_.scattered.size());
            ScatteredRead read;
            read.cell = i;
            read.chart = asked_.chart;
            read.point = asked_.point;
            read.away = asked_.away;
            read.carried = asked_.carried;
            read.first_term = static_cast<std::uint32_t>(out_.terms.size());
            read.term_count = asked_.chart < 0 ? 0 : static_cast<std::int32_t>(asked_.law.size());
            out_.terms.insert(out_.terms.end(), asked_.law.begin(), asked_.law.begin() + read.term_count);
            read.first = at.first_weight;
            read.count = at.weight_count;
            read.at = a.point;
            read.squares = a.flight_directional_row;
            read.first_event = p.events == 1;
            read.weight = p.weight;
            out_.scattered.push_back(read);
        }
        at.first_slot = static_cast<std::uint32_t>(landing_.slots.size());
        at.floor = branch(p, line, a, e);
        at.slot_count = static_cast<std::int32_t>(landing_.slots.size() - at.first_slot);
        landing_.events.push_back(std::move(at));
        return false;
    }

    void World::Landings::open_slot(const Packet&, const Event&, const GoesOn& g, std::uint64_t key, Real) {
        landing_.slots.push_back({g.index, g.factor, key});
    }

    void World::Service::open_slot(const Packet& p, const Event& e, const GoesOn& g, std::uint64_t key, Real floor) {
        light(g.factor * (p.weight * w_.lamps_.slot_light(e, g, key, floor, st_, brought_by_lobe(p))));
    }

    void World::Service::light_of(const Landed& at) {
        direct_light(at);
        if (cell(at.cell).rays.line) {
            unfound_light(at);
            lattice(at);
        }
    }

    void World::Service::direct_light(const Landed& at) {
        const Event e = event_of(at);
        const Colour lamps =
            w_.lamps_.at_camera_event(e, at.sky.present() ? &at.sky : nullptr, st_, random_, later_ == nullptr, fixed_);
        light(at.weight * lamps, Part::CARRIED);
        leave_sky(e, at.weight, true, Part::CARRIED);
        // (What a lobe here sends to one before it of the sources without extent the event before is not given.)
        light(at.weight * w_.lamps_.through_slots(e, st_), Part::CARRIED);
        const TurnedPairs* brought = w_.in_.lamps_turn && at.after_lobe ? w_.in_.pairs : nullptr;
        if (w_.lamps_.has_sky() && at.answer.handle.lattice > 0 && cell(at.cell).rays.kernel) {
            Lobes lobes{static_cast<std::uint32_t>(&at - landing_.events.data()), -1, false};
            if (later_ != nullptr) {
                // What the sky gives straight comes later, and the choice with it.
                step(Step::Kind::LIGHT, out_.light.size(), Part::CARRIED);
                later_->events.back().through_lobes = static_cast<std::int64_t>(out_.light.size());
                later_->events.back().direct = largest(lamps);
                out_.light.push_back({});
                lobes.later = static_cast<std::int64_t>(later_->events.size()) - 1;
            } else if (w_.lamps_.asks_sky(e, largest(lamps))) {
                light(at.weight * w_.lamps_.sky_through_lobes(e, st_), Part::CARRIED);
                lobes.asked = true;
            }
            lobes_.push_back(lobes);
        }
        for (std::int32_t k = 0; k < at.slot_count; ++k) {
            const OpenSlot& slot = landing_.slots[at.first_slot + static_cast<std::size_t>(k)];
            GoesOn g;
            g.index = slot.index;
            g.factor = slot.factor;
            light(slot.factor * (at.weight * w_.lamps_.slot_light(e, g, slot.key, at.floor, st_, brought)),
                  Part::CARRIED);
        }
    }

    bool World::Service::unfound_light(const Landed& at) {
        // The lines that replace the event's arrival cannot find all of it.
        if (w_.in_.beams != nullptr) {
            under_beams(at);
        }
        if (has_arrivals(at.cell, at.answer.patch)) {
            return arrivals(at);
        }
        if (w_.in_.unfound && at.weight_count > 0 && known(at.cell)) {
            const auto from = landing_.path.weights.begin() + at.first_weight;
            const std::size_t first = out_.weights.size();
            out_.weights.insert(out_.weights.end(), from, from + at.weight_count);
            row(at.cell, first, static_cast<std::size_t>(at.weight_count), Row::Kind::UNFOUND, at.answer.point);
        }
        return false;
    }

    void World::Service::under_beams(const Landed& at) {
        const Event e = event_of(at);
        const Visibility& seen = at.answer.visibility;
        const Placement& placement = cell(at.cell).placement;
        const bool matt = at.answer.flight_diffuse_row && at.answer.repeatable_event;
        under_.clear();
        const Vec3 flat = placement.to_world_direction(seen.geometric_normal);
        const std::vector<int>* together =
            at.group != nullptr && w_.in_.group_beams != nullptr ? w_.in_.group_beams->of(at.group) : nullptr;
        if (together != nullptr) {
            w_.in_.beams->at(*together, at.point, flat, matt, &under_);
        } else {
            w_.in_.beams->at(at.cell, at.point, flat, matt, &under_);
        }
        Colour sum{};
        if (matt) {
            // A matt side answers to every direction before it by the cosine alone: it is asked once.
            const Vec3 normal = placement.to_world_direction(seen.shading_normal);
            for (const TurnedBeams::Light& l : under_) {
                const Real cosine = dot(l.toward, normal);
                if (cosine > 0 && dot(l.toward, flat) > 0) {
                    sum = sum + cosine * l.irradiance;
                }
            }
            if (!is_zero(sum)) {
                sum = sum * w_.lamps_.response(e, ArrivalPlace{normal, true, false, {}, {}});
            }
        } else {
            for (const TurnedBeams::Light& l : under_) {
                sum =
                    sum + l.irradiance * w_.lamps_.response(e, ArrivalPlace{l.toward, true, false, {}, {}}, !l.goes_on);
            }
        }
        light(at.weight * sum);
    }

    // The event of a continued line. It is read from the solution, where all the light is, and no source is asked
    // there; one that writes no row is gone through.
    bool World::Service::event(Packet& p, const Line& line, const Answer& a, std::uint32_t row_first) {
        ++p.events;
        ++st_.reader_events;
        const Event e{p.cell, a, cell(p.cell).placement.to_world(a.point), stream_, sample_, p.key};
        own_light(p, a, Part::NONE);
        const std::size_t written = out_.weights.size() - row_first;
        if (written == 0) {
            later_light(p, e);
        }
        light(p.weight * through_slots(p, e));
        branch(p, line, a, e);
        if (written > 0) {
            row(p.cell, row_first, written, Row::Kind::EVENT, a.point);
            return false;
        }
        return by_law(p, a);
    }

    bool World::Service::names_open(const Landed& at) const {
        const ScatteredBefore& of = *w_.in_.scattered;
        if (of.open[static_cast<std::size_t>(at.cell)].empty()) {
            return false;
        }
        const int arriving = w_.arriving_set_[static_cast<std::size_t>(at.cell)];
        const auto row = landing_.path.weights.begin() + at.first_weight;
        return std::any_of(row, row + at.weight_count, [&](const Weight& w) {
            const Unknown u = w.unknown();
            return u.set.kind == SetKind::PRODUCT && u.set.index == arriving &&
                   of.may_be_open(at.cell, static_cast<std::size_t>(u.index));
        });
    }

    std::size_t World::Service::keep_scattered(const Landed& at, bool doubt) {
        const Record& path = landing_.path;
        ScatteredRead read = path.scattered[static_cast<std::size_t>(at.scattered)];
        const auto term = path.terms.begin() + read.first_term;
        const auto weight = path.weights.begin() + read.first;
        read.first_term = static_cast<std::uint32_t>(out_.terms.size());
        read.first = static_cast<std::uint32_t>(out_.weights.size());
        read.in_doubt = doubt;
        out_.terms.insert(out_.terms.end(), term, term + read.term_count);
        out_.weights.insert(out_.weights.end(), weight, weight + read.count);
        out_.scattered.push_back(read);
        return out_.scattered.size() - 1;
    }

    void World::Service::later_light(const Packet& p, const Event& e) {
        w_.lamps_.at_later_event(e, p.weight, st_, random_, [&](Colour l) { light(l); }, later_ == nullptr);
        leave_sky(e, p.weight, false, Part::NONE);
    }

    bool World::Service::by_law(Packet& p, const Answer& a) {
        const UnifiedCell& c = cell(p.cell);
        const std::uint64_t purpose = PURPOSE_LINE + 2 * a.lines;
        const auto law_line = [&] {
            return c.rays.line(a.handle, a.lines, {uniform(p, purpose), uniform(p, purpose + 1)});
        };
        if (!known(p.cell)) {
            // The rest of what arrives is what the field would have answered. Its weight is that of the field-law line,
            // by one draw.
            unknown(c.rays.line ? p.weight * law_line().weight : Colour{});
            random_ = true;
            return false;
        }
        if (!c.rays.line) {
            return false;
        }
        // One line of the field's law goes on.
        if (auto* q = query_counts()) {
            ++q->continuations;
        }
        const LineDraw d = law_line();
        p.at = Packet::At::LEAVE;
        p.point = c.placement.to_world(d.origin);
        p.direction = c.placement.to_world_direction(d.direction);
        p.handle = a.handle;
        p.weight = p.weight * d.weight;
        p.connected = static_cast<bool>(c.rays.kernel);
        p.mapped_taken = w_.lamps_.by_maps();
        p.hit_share = 1;
        p.hit_density = -1;
        p.given = false;
        p.images = nullptr;
        p.key = mix64(p.key ^ (KEY_LINE * (a.lines + 1)));
        return true;
    }

    bool World::Service::has_arrivals(int i, int patch) const {
        if (w_.in_.arrivals == nullptr || patch < 0) {
            return false;
        }
        const std::vector<int>& first = w_.in_.arrivals->first[static_cast<std::size_t>(i)];
        const auto k = static_cast<std::size_t>(patch);
        return k + 1 < first.size() && first[k] < first[k + 1];
    }

    bool World::Service::arrivals(const Landed& at) {
        const Event e = event_of(at);
        const std::vector<int>& first = w_.in_.arrivals->first[static_cast<std::size_t>(at.cell)];
        const std::size_t begin = out_.weights.size();
        const auto patch = static_cast<std::size_t>(at.answer.patch);
        const bool drawn = w_.in_.arrivals->take(
            first[patch], first[patch + 1], w_.options_.place_draws, e.uniform(PURPOSE_PLACE), [&](int k, Real factor) {
                const Colour weight =
                    (factor * at.weight) * w_.lamps_.response(e, w_.in_.arrivals->places[static_cast<std::size_t>(k)]);
                if (!is_zero(weight)) {
                    out_.weights.push_back({0, k, weight});
                }
            });
        random_ = random_ || drawn;
        row(at.cell, begin, out_.weights.size() - begin, Row::Kind::ARRIVALS, at.answer.point);
        return drawn;
    }

    void World::Service::lattice(const Landed& at) {
        const Answer& a = at.answer;
        const UnifiedCell& c = cell(at.cell);
        Packet p;
        p.cell = at.cell;
        p.weight = at.weight;
        p.key = at.key;
        p.events = at.events;
        p.steps = at.steps;
        p.share = at.share;
        p.branch_gain = at.branch_gain;
        p.lattice_spent = at.lattice_spent;
        const int g = w_.options_.g, count = g * g, stride = rank_stride(g);
        const Real ou = uniform(p, PURPOSE_LATTICE), ov = uniform(p, PURPOSE_LATTICE + 1);
        const bool controlled = w_.options_.shell > 1;
        if (auto* counts = query_counts()) {
            counts->rank_draws += static_cast<long long>(g) * g;
        }
        random_ = true;
        // Where several lines of a lobe went on beside this one, they share the lattice: the shift is uniform, so each
        // line of it stands for the whole.
        const int step = std::clamp(at.beside, 1, count), sent = (count + step - 1) / step;
        std::vector<Packet> lines;
        lines.reserve(static_cast<std::size_t>(sent));
        for (int j = 0; j < count; j += step) {
            // One per quadrant and per quarter strip before the common shift.
            constexpr int quarter[4] = {1, 3, 2, 0};
            const int k =
                controlled && g == 2 ? quarter[j] : static_cast<int>((static_cast<std::uint64_t>(j) * stride) % count);
            const LineDraw d = c.rays.line(a.handle, a.lines, {shifted(j, count, ou), shifted(k, count, ov)});
            Packet child = p;
            child.at = Packet::At::LEAVE;
            child.from = run_;
            child.divisor = static_cast<Real>(sent);
            child.share = p.share / child.divisor;
            child.point = c.placement.to_world(d.origin);
            child.direction = c.placement.to_world_direction(d.direction);
            child.handle = a.handle;
            child.weight = p.weight * d.weight;
            child.connected = static_cast<bool>(c.rays.kernel);
            child.mapped_taken = w_.lamps_.by_maps();
            child.hit_share = 1;
            child.hit_density = -1;
            child.continued = true;
            child.given = true;
            child.way = Way::STRAIGHT;
            child.last_event = p.cell;
            child.images = at.group != nullptr ? at.group->of->mirrored() : nullptr;
            child.crossing_ahead = controlled && child.connected;
            child.key = mix64(p.key ^ (KEY_LATTICE * (1 + j)));
            child.marks = Run::CONTINUED;
            sends(at, j, child);
            // A draw of weight 0 carries nothing (a glass ball, a forward-peaked medium).
            if (largest(child.weight) > 0.0) {
                lines.push_back(child);
            }
        }
        st_.lattice_lines += static_cast<long>(lines.size());
        if (w_.carrier_.compact_view()) {
            view_.prepare(p.cell, lines);
        }
        stack_.insert(stack_.end(), lines.begin(), lines.end());
    }

}  // namespace bolt::front
