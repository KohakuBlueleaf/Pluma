// Flight's service of a landed line (docs/read_halves.md 4b): the scattered light its events are to be read from, and
// lines that collect what was turned. An event that Flight does not take is served as Ray serves it.
#include <algorithm>
#include <utility>

#include "bolt/core/keyed.hpp"
#include "service.hpp"

namespace bolt::front {

    class World::FlightService : public World::Service {
    public:
        // `keep`: what later repetitions need not do again is put there; `kept`: what the first has put.
        FlightService(const World& world, const Landing& landing, Record& record, ReadStats& stats, OpenSky* later,
                      KeptEvent* keep, const KeptEvent* kept)
            : Service(world, landing, record, stats, later), keep_(keep), kept_(kept) {
            if (kept != nullptr) {
                maps_light_ = kept->fixed;
            }
        }

        void serve(std::size_t line);

    private:
        void light_of(const Landed& at) override;
        void sends(const Landed& at, int j, Packet& child) override;
        void wrote(const Packet& p, const Answer& a, std::uint32_t first) override;
        bool event(Packet& p, const Line& line, const Answer& a, std::uint32_t row) override;
        void end_on_face(const Packet& p, const Line& line) override;

        // Whether the event's row names a state that may be open.
        bool in_doubt(const Landed& at) const;
        // The scattered light to be read at the event.
        void reads_scattered(const Landed& at, bool doubt);
        // Only a line of the Ray rule goes on from here: what it finds stands in a run of its own.
        void go_beyond(Packet& p);
        FlightReceiver& receiver() { return out_.receivers.back(); }

        KeptEvent* const keep_;
        const KeptEvent* const kept_;
        Lamps::Fixed maps_light_;
        // How the lines of the event in hand are marked, and whether the first of them calibrates.
        std::uint8_t marks_ = 0;
        bool observes_ = false;
    };

    void World::serve_flight(const Landing& landing, std::size_t line, Record& record, ReadStats& stats, OpenSky* later,
                             KeptEvent* keep, const KeptEvent* kept) const {
        FlightService(*this, landing, record, stats, later, keep, kept).serve(line);
    }

    void World::serve_again(const KeptEvent& kept, std::uint64_t line, int rep, const SkyEvent* sky, Record& record,
                            ReadStats& stats, OpenSky* later) const {
        const UnifiedCell& cell = in_.cells ? in_.cells(kept.cell) : carrier_.cell(kept.cell);
        Landing landing;
        landing.first_event = {0};
        landing.path.lines.push_back({0, kept.cell, rep, false, false});
        landing.path.runs.push_back({-1, 1, 0, 1, 0});
        Landed at;
        at.run = 0;
        at.cell = kept.cell;
        at.answer = kept.event.answer();
        at.point = cell.placement.to_world(at.answer.point);
        at.weight = {1, 1, 1};
        at.stream = mix64(line ^ mix64(options_.stream));
        at.sample = static_cast<std::uint64_t>(rep);
        // The key of a line at its first answer.
        at.key = mix64(mix64(at.stream ^ mix64(at.sample + 1)) ^ KEY_STEP);
        at.events = at.steps = 1;
        at.clean = true;
        at.group = kept.group;
        at.scattered = 0;
        if (sky != nullptr && sky->same(at.cell, at.point, at.answer.visibility.key)) {
            at.sky = *sky;
        }
        ScatteredRead read;
        read.cell = kept.cell;
        read.first_event = read.again = true;
        read.unfound_again = !kept.places_drawn;
        read.weight = at.weight;
        landing.path.scattered.push_back(read);
        landing.events.push_back(std::move(at));
        serve_flight(landing, 0, record, stats, later, nullptr, &kept);
    }

    void World::FlightService::serve(std::size_t line) {
        out_.receivers.push_back({});
        Service::serve(line);
    }

    bool World::FlightService::in_doubt(const Landed& at) const {
        if (kept_ != nullptr) {
            return kept_->in_doubt;
        }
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

    void World::FlightService::reads_scattered(const Landed& at, bool doubt) {
        const Record& path = landing_.path;
        ScatteredRead read = path.scattered[static_cast<std::size_t>(at.scattered)];
        const auto term = path.terms.begin() + read.first_term;
        const auto weight = path.weights.begin() + read.first;
        read.first_term = static_cast<std::uint32_t>(out_.terms.size());
        read.first = static_cast<std::uint32_t>(out_.weights.size());
        read.in_doubt = doubt;
        out_.terms.insert(out_.terms.end(), term, term + read.term_count);
        out_.weights.insert(out_.weights.end(), weight, weight + read.count);
        step(Step::Kind::SCATTERED, out_.scattered.size());
        out_.scattered.push_back(read);
    }

    void World::FlightService::light_of(const Landed& at) {
        marks_ = 0;
        observes_ = false;
        // What is kept is of the line's first event; another that a branch comes to has its own.
        fixed_ = at.clean ? &maps_light_ : nullptr;
        const bool given = at.scattered >= 0 && w_.has_scattered(at.cell);
        if (!given) {
            st_.flight_refused += at.scattered >= 0 ? 1 : 0;
            Service::light_of(at);
            return;
        }
        const bool doubt = in_doubt(at), turns = !w_.in_.nothing_turns;
        st_.flight_doubted += doubt ? 1 : 0;
        reads_scattered(at, doubt);
        if (at.clean && turns && at.answer.flight_chart >= 0) {
            const UnifiedCell& c = cell(at.cell);
            receiver() = {at.cell,
                          at.answer.flight_chart,
                          at.answer.point,
                          at.point,
                          c.placement.to_world_direction(at.answer.visibility.geometric_normal),
                          false};
            observes_ = true;
        }
        direct_light(at);
        const bool places_drawn = kept_ != nullptr && !kept_->places_drawn ? false : unfound_light(at);
        // (The lines of a world where nothing turns find nothing.)
        if (turns || doubt) {
            marks_ = static_cast<std::uint8_t>(Run::TURNED | (doubt ? Run::IN_DOUBT : 0));
            const long before = st_.lattice_lines;
            lattice(at);
            st_.flight_lines += st_.lattice_lines - before;
        }
        // One answer led here and nothing in it was drawn: every repetition comes to the same event.
        if (keep_ != nullptr && at.clean && at.steps == 1 && at.answer.repeatable_event) {
            keep_->event = RepeatedEvent::of(at.answer);
            keep_->cell = at.cell;
            keep_->fixed = maps_light_;
            keep_->group = at.group;
            keep_->in_doubt = doubt;
            keep_->places_drawn = places_drawn;
        }
    }

    void World::FlightService::sends(const Landed&, int j, Packet& child) {
        child.marks = static_cast<std::uint8_t>(child.marks | marks_ | (j == 0 && observes_ ? Run::OBSERVING : 0));
        // Of a lobe's lattice one line goes on at every event.
        child.lattice_spent = child.lattice_spent || (marks_ & Run::TURNED) != 0;
    }

    void World::FlightService::wrote(const Packet& p, const Answer& a, std::uint32_t first) {
        if ((p.marks & Run::TURNED) == 0) {
            return;
        }
        if ((p.marks & Run::OBSERVING) != 0 && known(p.cell) && a.drawn && out_.weights.size() == first &&
            a.handle.lattice <= 0) {
            // The line crossed a medium that gave no row, by a draw. What it scatters is in C and not in what the line
            // meets, whether it collided or passed: the lines that passed would stand for the others. (A narrow lobe's
            // lattice is drawn too, and its lines go on.)
            receiver().open = true;
        }
        if ((p.marks & (Run::OBSERVING | Run::IN_DOUBT)) == 0) {
            out_.weights.resize(first);
        }
    }

    void World::FlightService::end_on_face(const Packet& p, const Line& line) {
        if ((p.marks & Run::TURNED) == 0) {
            Service::end_on_face(p, line);
            return;
        }
        if ((p.marks & Run::OBSERVING) != 0 && known(p.cell)) {
            // C holds what this cell sends; its bins do not tell that from its own emission, which is D.
            receiver().open = true;
        }
        if ((p.marks & Run::IN_DOUBT) != 0) {
            Packet beyond = p;
            go_beyond(beyond);
            Service::end_on_face(beyond, line);
        }
    }

    void World::FlightService::go_beyond(Packet& p) {
        if ((p.marks & Run::BEYOND) != 0) {
            return;
        }
        p.marks |= Run::BEYOND;
        const int from = run_;
        run_ = static_cast<int>(out_.runs.size());
        out_.runs.push_back({from, 1, static_cast<std::uint32_t>(out_.steps.size()), run_ + 1, p.marks});
    }

    // The event of a line that collects what was turned: the emission it gives, the narrow sources through its slots,
    // and its sharp branches. A broad response ends the line, for what it sends has been scattered.
    bool World::FlightService::event(Packet& p, const Line& line, const Answer& a, std::uint32_t row_first) {
        if ((p.marks & Run::TURNED) == 0) {
            return Service::event(p, line, a, row_first);
        }
        ++p.events;
        const Event e{p.cell, a, cell(p.cell).placement.to_world(a.point), stream_, sample_, p.key};
        own_light(p, a, Part::NONE);
        const std::size_t written = out_.weights.size() - row_first;
        light(p.weight * w_.lamps_.through_slots(e, st_));
        branch(p, line, a, e);
        if (written > 0) {
            row(p.cell, row_first, written, Row::Kind::EVENT, a.point);
            return false;
        }
        if ((p.marks & Run::IN_DOUBT) == 0) {
            return false;
        }
        go_beyond(p);
        later_light(p, e);
        return by_law(p, a);
    }

}  // namespace bolt::front
