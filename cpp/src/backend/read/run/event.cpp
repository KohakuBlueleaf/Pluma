#include "event.hpp"

#include <algorithm>
#include <utility>

#include "bolt/backend/read/sky/sky_certificate.hpp"
#include "count_by_cell.hpp"

namespace bolt {

    using namespace line_keys;

    Reader::Walk::Event::Event(Walk& walk, int cell, const Line& line, const Answer& answer, const LookupRow& row,
                               Real hit_share)
        : w_(walk), reader_(walk.reader_), p_(walk.p_), r_(walk.r_), st_(walk.st_), light_(walk.light_),
          bare_(walk.bare_), pushing_(walk.pushing_), e_(walk.e_), n_sources_(walk.n_sources_), cell_(cell),
          unified_(walk.reader_.carrier_.cell(cell)), line_(line), answer_(answer), row_(row), hit_share_(hit_share),
          slot_share_(std::exchange(walk.p_.slot_share, Real(1))), camera_event_(!walk.p_.reader) {
    }

    bool Reader::Walk::Event::take() {
        if (p_.slots_only) {
            only_slots();
            return false;
        }
        // An event of a ray-only line: it takes the emission the event gives by the
        // classical rule and goes on along the event's ray lines.
        if (p_.ray_only) {
            return ray_only();
        }
        at_ = unified_.placement.to_world(answer_.point);
        take_emission();
        choose_read();
        if (r_.walk != nullptr) {
            first_event();
            return false;
        }
        read_own_row();
        give_sample();
        read_segment();
        take_sources();
        // A bare reference takes the direct response too, but does not launch sharp children.
        slot_response_ = discrete_slots();
        const Colour slot_direct = p_.share * (slot_share_ * (p_.weight * slot_response_));
        light_ = light_ + slot_direct;
        if (!bare_ && camera_event_ && r_.tally != nullptr) {
            r_.tally->carried = r_.tally->carried + slot_direct;
        }
        if (!bare_) {
            send_slots();
        }
        // A field-law continuation starts its own accounting.
        p_.hit_share = 1;
        p_.hit_density = -1;
        if (unanswered_) {
            leave_unknown();
            return false;
        }
        // The event's field part by look-up: its row times the solution; the line-carried
        // arrival was taken above, the ray lines go on above.
        if (lookup_event_) {
            take_row();
            return false;
        }
        if (!unified_.rays.line) {
            return false;
        }
        if (!camera_event_) {
            go_on();
            return true;
        }
        if (reader_.options_.gather == GatherMode::ANGULAR && pushing_ && !bare_) {
            by_angle();
        } else {
            by_lattice();
        }
        return false;
    }

    void Reader::Walk::Event::only_slots() {
        const Colour slots = slot_share_ * (p_.weight * discrete_slots());
        w_.note(p_, slots);
        const Colour direct = p_.share * slots;
        if (!bare_ && !p_.reader && r_.tally != nullptr) {
            r_.tally->carried = r_.tally->carried + direct;
        }
        light_ = direct;
    }

    void Reader::Walk::Event::take_emission() {
        p_.events += 1;
        (camera_event_ ? st_.camera_events : st_.reader_events) += 1;
        if (answer_.value &&
            (answer_.handle.collision || (reader_.counted(p_, cell_) && !w_.taken_by_map(p_, cell_)))) {
            light_ = light_ + p_.share * (hit_share_ * *answer_.value);
            if (camera_event_ && r_.tally != nullptr && !bare_) {
                r_.tally->value = r_.tally->value + p_.share * (hit_share_ * *answer_.value);
            }
        }
    }

    void Reader::Walk::Event::choose_read() {
        // A camera event whose answer has a row, in the read by look-up: the row stands for
        // the event's field part (no lattice of lines is drawn), the line-carried arrival at
        // it is taken by the realisation asked.
        // The event is one the row is to read (not an integrating event that still pushes its
        // weight through lines).
        // The arrival of an event is READ from the solved field, which holds all the light (the
        // sources' first flight too), where the weight is not pushed through it: the camera's event at
        // push = 0, the end of a pushed line. Nothing is added to such a read.
        reads_here_ = r_.lookup && (pushing_ ? p_.pushes >= reader_.options_.push : camera_event_);
        lookup_event_ = reads_here_ && !row_.items.empty();
        unanswered_ = reads_here_ && !reader_.known(cell_);
    }

    void Reader::Walk::Event::first_event() {
        // The walk to the camera's first event (7.3) ends here. The event is kept where the read will
        // take the sources' light by the maps, with the sky beams entered for it.
        const Vec3 normal = unified_.placement.to_world_direction(answer_.visibility.geometric_normal);
        if (camera_event_ && !bare_ && !lookup_event_ && reader_.options_.arrival == ArrivalMode::MAP &&
            !reader_.lights_.sky_beams().empty() && sky_on_axis(normal)) {
            r_.walk->found = true;
            r_.walk->cell = cell_;
            r_.walk->point = at_;
            r_.walk->normal = normal;
            r_.walk->key = answer_.visibility.key;
            reader_.lights_.sky_enter(cell_, answer_, at_, p_.key, r_.stats, r_.walk->entered);
        }
    }

    void Reader::Walk::Event::read_own_row() {
        if (lookup_event_) {
            read_ = w_.read_field(row_, cell_, answer_);
            if (r_.tally != nullptr) {
                r_.tally->row_sum = r_.tally->row_sum + p_.share * read_.arrival_weight;
            }
        } else if (reads_here_ && camera_event_ && !unanswered_) {
            // Counted only where the row is to be read and the cell has none: a line is made then.
            st_.fallback_events += 1;
            bump(st_.fallback_by_cell, cell_, static_cast<std::size_t>(reader_.carrier_.count()));
            if (r_.tally != nullptr) {
                r_.tally->random = true;
            }
        }
    }

    void Reader::Walk::Event::record_row() {
        ++st_.lookup_events;
        st_.row_entries += static_cast<long>(row_.items.size());
        bump(st_.lookup_by_cell, cell_, static_cast<std::size_t>(reader_.carrier_.count()));
    }

    void Reader::Walk::Event::give_sample() {
        // Spatial aggregation still needs a clean first event and a surface certificate.
        const bool plain = camera_event_ && !bare_ && !answer_.lines && !answer_.value && !answer_.segment_row_items &&
                           !row_.items.empty();
        const bool primary = plain && p_.events == 1 && p_.share == 1 && p_.weight.x == 1 && p_.weight.y == 1 &&
                             p_.weight.z == 1 && light_.x == 0 && light_.y == 0 && light_.z == 0;
        if (r_.receiver && primary &&
            (lookup_event_ ||
             (reader_.hybrid() && reader_.connectable_ && unified_.rays.kernel && unified_.rays.line)) &&
            unified_.abilities.has(Ability::DIFFUSE_SURFACE_POINT) && unified_.abilities.diffuse_point) {
            if (auto pt = unified_.abilities.diffuse_point(answer_.handle); pt && pt->surface >= 0) {
                auto& sample = *r_.receiver;
                sample.cell = cell_;
                sample.surface = pt->surface;
                sample.side = pt->side;
                sample.local = pt->point;
                sample.chart = pt->chart;
                sample.position = at_;
                sample.normal = unified_.placement.to_world_direction(pt->geometric_normal);
                sample.reflectance = pt->reflectance;
                r_.probe = reader_.hybrid();
                if (r_.probe) {
                    sample.field = reader_.read_row(row_, cell_, answer_, *reader_.in_.solution, &st_).field;
                    record_row();
                } else
                    sample.field = read_.field;
            }
        }
    }

    void Reader::Walk::Event::read_segment() {
        // The segment's in-scatter at an event the weight is pushed through: the first items of its row
        // (Answer::segment_row_items) are the medium's along the segment, read from the field; the
        // rest of the row is the event's own and is not read (the weight goes through the event).
        if (r_.lookup && !bare_ && !lookup_event_ && answer_.segment_row_items > 0 && !row_.items.empty()) {
            LookupRow segment;
            const std::size_t count = std::min(static_cast<std::size_t>(answer_.segment_row_items), row_.items.size());
            segment.items.assign(row_.items.begin(), row_.items.begin() + static_cast<std::ptrdiff_t>(count));
            light_ = light_ + p_.share * w_.read_field(segment, cell_, answer_).field;
            st_.segment_rows += 1;
        }
    }

    void Reader::Walk::Event::take_row() {
        light_ = light_ + p_.share * read_.field;
        if (r_.tally != nullptr) {
            r_.tally->delta = r_.tally->delta + p_.share * read_.delta;
            r_.tally->span = r_.tally->span + p_.share * read_.span;
        }
        record_row();
    }

    void Reader::Walk::Event::leave_unknown() {
        // The sources' direct light was added above and the ray lines go on; the rest of what arrives is what
        // the field would have answered. Its weight is the field-law line's, by one draw (a Lambert law's is
        // the same for every draw).
        st_.unknown_events += 1;
        if (!bare_ && r_.tally != nullptr && unified_.rays.line) {
            const std::uint64_t purpose = PURPOSE_LINE + 2 * answer_.lines;
            const LineDraw d = unified_.rays.line(answer_.handle, answer_.lines,
                                                  {w_.uniform(p_, purpose), w_.uniform(p_, purpose + 1)});
            r_.tally->unknown = r_.tally->unknown + p_.share * (p_.weight * d.weight);
            r_.tally->random = true;
        }
    }

}  // namespace bolt
