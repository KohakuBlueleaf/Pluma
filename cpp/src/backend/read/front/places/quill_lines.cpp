// Quill's service of a landed line and the look of a place (docs/read_halves.md 4d).
#include <algorithm>
#include <cmath>
#include <limits>

#include "bolt/unified/locate.hpp"
#include "../service.hpp"

namespace bolt::front {

    // As Flight's, but that the scattered light of an event is left to the places.
    class World::QuillService : public World::Service {
    public:
        QuillService(const World& world, const Landing& landing, Record& record, ReadStats& stats, OpenSky* later,
                     OpenPlaces* places)
            : Service(world, landing, record, stats, later), places_(places) {}

        void serve(std::size_t line) {
            Service::serve(line);
            close();
        }

    private:
        // The lines of the event before have been followed.
        void close() {
            if (keeps_ || sent_) {
                places_->events.back().last_run = ended_;
                keeps_ = sent_ = false;
            }
        }
        void light_of(const Landed& at) override {
            close();
            turned_ = takes_places(at);
            if (!turned_) {
                ++st_.flight_refused;
                Service::light_of(at);
                return;
            }
            ++(at.events == 1 ? st_.flight_hits : st_.flight_chain);
            const UnifiedCell& c = cell(at.cell);
            OpenPlaces::At open;
            open.light = static_cast<std::uint32_t>(out_.light.size());
            open.unknown = static_cast<std::uint32_t>(out_.unknown.size());
            open.cell = at.cell;
            open.answer = at.answer;
            open.point = at.point;
            open.normal = c.placement.to_world_direction(at.answer.visibility.geometric_normal);
            open.weight = at.weight;
            open.travelled = at.travelled;
            open.turned = at.events > 1;
            open.images = at.group != nullptr ? at.group->of->mirrored() : nullptr;
            places_->events.push_back(open);
            step(Step::Kind::LIGHT, out_.light.size());
            out_.light.push_back({});
            unknown({});
            const std::size_t skies = later_ != nullptr ? later_->events.size() : 0;
            direct_light(at);
            if (w_.options_.sky_by_places && later_ != nullptr && later_->events.size() > skies) {
                places_->events.back().sky_of = later_;
                places_->events.back().sky_at = skies;
            }
            unfound_light(at);
            // Behind a turn the lines read what they come to as well where neither a place may stand near
            // Nor may the record of the scattered light by patch answer.
            if (open.turned && at.scattered >= 0 && w_.has_scattered(at.cell)) {
                const bool doubt = names_open(at);
                places_->events.back().scattered = static_cast<std::int32_t>(keep_scattered(at, doubt));
                keeps_ = doubt;
            } else {
                keeps_ = open.turned;
            }
            places_->events.back().first_run = ended_ = out_.runs.size();
            // (Where the places bring the turned light only an event behind a turn sends lines, for it may have no
            // place; if it has one they are left out again.)
            sent_ = w_.options_.turned_by_places && open.turned;
            if (sent_ || !w_.options_.turned_by_places) {
                const long before = st_.lattice_lines;
                lattice(at);
                st_.flight_lines += st_.lattice_lines - before;
            }
        }

        // Whether the event takes its broad light from the side of its normal alone, by a response that is known.
        bool takes_places(const Landed& at) const {
            const RayPart& rays = cell(at.cell).rays;
            if (at.answer.handle.collision || !rays.kernel || !rays.line) {
                return false;
            }
            const Vec3 back = -1.0 * at.answer.visibility.geometric_normal;
            return at.answer.front_side_only || is_zero(rays.kernel(at.answer.handle, Toward{false, back}).value);
        }

        void sends(const Landed&, int, Packet& child) override {
            if (turned_) {
                child.marks |= Run::TURNED;
                child.lattice_spent = true;
            }
        }
        void wrote(const Packet& p, const Answer&, std::uint32_t first) override {
            if ((p.marks & Run::TURNED) != 0 && !keeps_) {
                out_.weights.resize(first);
            }
            note(p);
        }
        void end_on_face(const Packet& p, const Line& line) override {
            if ((p.marks & Run::TURNED) == 0 || keeps_) {
                Service::end_on_face(p, line);
            }
        }
        // The runs of the event's lines end with the last that such a line is in.
        void note(const Packet& p) {
            if ((keeps_ || sent_) && (p.marks & Run::TURNED) != 0) {
                ended_ = out_.runs.size();
            }
        }
        // A broad response ends a line that collects what was turned.
        bool event(Packet& p, const Line& line, const Answer& a, std::uint32_t row_first) override {
            if ((p.marks & Run::TURNED) == 0 || (p.marks & Run::BEYOND) != 0) {
                return Service::event(p, line, a, row_first);
            }
            ++p.events;
            const Event e{p.cell, a, cell(p.cell).placement.to_world(a.point), stream_, sample_, p.key};
            own_light(p, a, Part::NONE);
            const std::size_t written = out_.weights.size() - row_first;
            light(p.weight * through_slots(p, e));
            branch(p, line, a, e);
            if (!keeps_) {
                return false;
            }
            if (written > 0) {
                row(p.cell, row_first, written, Row::Kind::EVENT, a.point);
                return false;
            }
            p.marks |= Run::BEYOND;
            const int from = run_;
            run_ = static_cast<int>(out_.runs.size());
            out_.runs.push_back({from, 1, static_cast<std::uint32_t>(out_.steps.size()), run_ + 1, p.marks});
            note(p);
            later_light(p, e);
            return by_law(p, a);
        }

        OpenPlaces* const places_;
        bool turned_ = false;
        // Whether the lines of the event in hand keep their rows, and the end of their runs so far.
        bool keeps_ = false;
        // Whether its lines are left out again where a place covers it.
        bool sent_ = false;
        std::size_t ended_ = 0;
    };

    // The lines of a place: to the first broad event, whose row is read. Light they meet before it is not theirs.
    class World::PlaceLook : public World::Service {
    public:
        PlaceLook(const World& world, const Landing& nothing, Record& record, ReadStats& stats)
            : Service(world, nothing, record, stats, nullptr), turned_(world.options_.turned_by_places) {
            one_goes_on_ = true;
            // (What the lamps send through a slot is light before the end.)
            asks_lamps_ = turned_;
        }

        // A line that leaves an event. (Its key is by its number and not by the place: what is drawn on the way is the
        // same for all.)
        static Packet packet_of(const OpenPlaces::At& from, Vec3 point, Vec3 direction, int number) {
            Packet p;
            p.at = Packet::At::LEAVE;
            p.cell = p.last_event = from.cell;
            p.point = point;
            p.direction = direction;
            p.handle = from.answer.handle;
            p.key = mix64(KEY_LATTICE * (static_cast<std::uint64_t>(number) + 1));
            p.lattice_spent = true;
            return p;
        }
        static LookLines lines_of(const World& world, const OpenPlaces::At& from, const std::vector<Vec3>& directions,
                                  const std::vector<int>& numbers);

        void look(const LookLines& of, std::size_t begin, std::size_t end, std::vector<LookEnd>* ends,
                  std::vector<LookTurn>* turned);

    private:
        void follow_whole(const Packet& p, int from) {
            const auto first = static_cast<std::int32_t>(out_.runs.size());
            sky_steps_.clear();
            stack_.push_back(p);
            run();
            // Light before the first broad event is not the place's, or it is the turned light: what the event the
            // place was made of has asked for itself is no line's.
            for (std::size_t r = static_cast<std::size_t>(first); !turned_ && r < out_.runs.size(); ++r) {
                for (std::uint32_t s = out_.runs[r].first_step; s < out_.steps_end(r); ++s) {
                    if (out_.steps[s].kind == Step::Kind::LIGHT && (out_.runs[r].marks & Run::BEYOND) == 0 &&
                        std::find(sky_steps_.begin(), sky_steps_.end(), s) == sky_steps_.end()) {
                        out_.light[out_.steps[s].at] = {};
                    }
                }
            }
            out_.lines.push_back({first, from, 0, false, false});
        }
        bool event(Packet& p, const Line& line, const Answer& a, std::uint32_t row_first) override {
            if ((p.marks & Run::BEYOND) != 0) {
                return Service::event(p, line, a, row_first);
            }
            ++p.events;
            ++st_.reader_events;
            const Event e{p.cell, a, cell(p.cell).placement.to_world(a.point), stream_, sample_, p.key};
            const std::size_t written = out_.weights.size() - row_first;
            if (written > 0 && p.events == 1 && p.connected) {
                end_ = {p.cell, a.place, e.point,
                        cell(p.cell).placement.to_world_direction(a.visibility.geometric_normal)};
            }
            if (turned_) {
                own_light(p, a, Part::NONE);
                light(p.weight * through_slots(p, e));
            }
            const std::size_t stacked = stack_.size();
            branch(p, line, a, e);
            if (p.events == 1 && std::isinf(turned_at_)) {
                turned_at_ = p.travelled;
                for (std::size_t n = stacked; n < stack_.size(); ++n) {
                    goes_on_ += largest(stack_[n].weight) * p.divisor / (stack_[n].divisor * largest(p.weight));
                }
            }
            if (written > 0) {
                row(p.cell, row_first, written, Row::Kind::EVENT, a.point);
                return false;
            }
            // A cell that writes no row: a broad event may be here all the same, and what comes to it from the sources
            // is behind it.
            const UnifiedCell& c = cell(p.cell);
            const bool broad = !known(p.cell) || (c.rays.kernel && c.rays.line &&
                                                  largest(c.rays.line(a.handle, a.lines, {0.5, 0.5}).weight) > 0);
            if (!broad) {
                return false;
            }
            p.marks |= Run::BEYOND;
            const int from = run_;
            run_ = static_cast<int>(out_.runs.size());
            out_.runs.push_back({from, 1, static_cast<std::uint32_t>(out_.steps.size()), run_ + 1, p.marks});
            if (known(p.cell)) {
                later_light(p, e);
            }
            return by_law(p, a);
        }

        // A line that nothing has turned brings the sky, but for a sun, which every event asks for itself.
        void leaves(const Packet& p) override {
            if (!w_.options_.sky_by_places || p.events != 0 || !p.connected || w_.empty_ < 0) {
                return;
            }
            const UnifiedCell& empty = cell(w_.empty_);
            const Vec3 d = empty.placement.to_local_direction(p.direction);
            const Colour light_there = p.weight * empty.source.sky(d);
            if (!is_zero(light_there)) {
                const auto at = static_cast<std::uint32_t>(out_.steps.size());
                sky_steps_.push_back(at);
                sky_there_ = sky_there_ + (p.share * light_there);
                light(light_there);
            }
        }

        // The steps of the line in hand that bring the sky.
        std::vector<std::uint32_t> sky_steps_;
        Colour sky_there_{};
        const bool turned_;
        LookEnd end_;
        // The way to the line's first event, and the share of its weight that goes on from there.
        Real turned_at_ = 0, goes_on_ = 0;
    };

    // A line for its way alone: it writes no row and asks no light. What goes straight on at an event (clear glass)
    // is followed; the rest ends there, for the edge of a mirror hides and shows as any other does.
    class World::WayLook : public World::Walk {
    public:
        WayLook(const World& world, Record& record, ReadStats& stats) : Walk(world, record, stats) {
            one_goes_on_ = true;
            asks_lamps_ = asks_rows_ = false;
        }
        Real look(const Packet& p) {
            stream_ = w_.options_.stream;
            near_ = 0;
            stack_.push_back(p);
            run();
            return near_;
        }

    private:
        void ends(const Packet& p) { near_ += p.share * largest(p.weight) / p.travelled; }
        void wrote(const Packet& p, const Answer& a, std::uint32_t) override {
            if (a.kind == Answer::Kind::EMIT) {
                ends(p);
            }
        }
        void end_on_face(const Packet& p, const Line&) override { ends(p); }
        void open_slot(const Packet&, const Event&, const GoesOn&, std::uint64_t, Real) override {}
        bool event(Packet& p, const Line& line, const Answer& a, std::uint32_t) override {
            ++p.events;
            const std::size_t stacked = stack_.size();
            branch(p, line, a, {p.cell, a, cell(p.cell).placement.to_world(a.point), stream_, sample_, p.key});
            Real straight = 0;
            std::size_t kept = stacked;
            for (std::size_t n = stacked; n < stack_.size(); ++n) {
                const Vec3 turn = stack_[n].direction - p.direction;
                if (dot(turn, turn) == 0) {
                    straight += largest(stack_[n].weight) * p.divisor / (stack_[n].divisor * largest(p.weight));
                    stack_[kept++] = stack_[n];
                }
            }
            stack_.resize(kept);
            near_ += p.share * largest(p.weight) * std::max(Real(0), 1 - straight) / p.travelled;
            return false;
        }
        Real near_ = 0;
    };

    Real World::nearness(const OpenPlaces::At& from, Vec3 direction, int number, ReadStats& stats) const {
        thread_local Record record;
        record.clear();
        const UnifiedCell& c = in_.cells ? in_.cells(from.cell) : carrier_.cell(from.cell);
        const Vec3 point =
            c.placement.to_world(c.rays.line(from.answer.handle, from.answer.lines, {Real(0.5), Real(0.5)}).origin);
        return WayLook(*this, record, stats).look(PlaceLook::packet_of(from, point, direction, number));
    }

    void World::serve_quill(const Landing& landing, std::size_t line, Record& record, ReadStats& stats, OpenSky* later,
                            OpenPlaces* places) const {
        QuillService(*this, landing, record, stats, later, places).serve(line);
    }

    class World::LookLines {
    public:
        std::vector<Packet> lines;
        DirectionView view;
        int cell = -1;
    };

    World::LookLines World::PlaceLook::lines_of(const World& world, const OpenPlaces::At& from,
                                                const std::vector<Vec3>& directions, const std::vector<int>& numbers) {
        const UnifiedCell& c = world.in_.cells ? world.in_.cells(from.cell) : world.carrier_.cell(from.cell);
        const LineDraw law = c.rays.line(from.answer.handle, from.answer.lines, {Real(0.5), Real(0.5)});
        LookLines out;
        out.cell = from.cell;
        out.lines.resize(directions.size());
        for (std::size_t j = 0; j < directions.size(); ++j) {
            Packet& p = out.lines[j];
            p = packet_of(from, c.placement.to_world(law.origin), directions[j],
                          numbers.empty() ? static_cast<int>(j) : numbers[j]);
            p.connected = static_cast<bool>(c.rays.kernel);
            p.mapped_taken = world.lamps_.by_maps();
            // (What an event's own line for the turned light is told: who brings which lamp.)
            p.given = true;
            p.images = from.images;
        }
        if (world.carrier_.compact_view()) {
            out.view.prepare(from.cell, out.lines);
            out.view.project(world.carrier_);
        }
        return out;
    }

    void World::PlaceLook::look(const LookLines& of, std::size_t begin, std::size_t end, std::vector<LookEnd>* ends,
                                std::vector<LookTurn>* turned) {
        stream_ = w_.options_.stream;
        view_ = of.view;
        for (std::size_t j = begin; j < end; ++j) {
            end_ = {};
            turned_at_ = std::numeric_limits<Real>::infinity();
            goes_on_ = 0;
            sky_there_ = {};
            follow_whole(of.lines[j], of.cell);
            ends->push_back(end_);
            if (turned != nullptr) {
                turned->push_back({turned_at_, goes_on_, sky_there_});
            }
        }
    }

    std::shared_ptr<const World::LookLines> World::look_lines(const OpenPlaces::At& from,
                                                              const std::vector<Vec3>& directions,
                                                              const std::vector<int>& numbers) const {
        return std::make_shared<const LookLines>(PlaceLook::lines_of(*this, from, directions, numbers));
    }

    void World::look_out(const LookLines& lines, std::size_t begin, std::size_t end, Record& record,
                         std::vector<LookEnd>* ends, std::vector<LookTurn>* turned, ReadStats& stats) const {
        static const Landing nothing;
        PlaceLook(*this, nothing, record, stats).look(lines, begin, end, ends, turned);
    }

}  // namespace bolt::front
