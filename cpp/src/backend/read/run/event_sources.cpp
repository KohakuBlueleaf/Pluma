#include "event.hpp"

namespace bolt {

    using namespace line_keys;

    Colour Reader::Walk::Event::connect_lattice(bool skip_mapped) {
        const int gd = reader_.options_.g_direct;
        Colour sum_all{};
        for (std::size_t k = 0; k < n_sources_; ++k) {
            const Real ou = w_.uniform(p_, purpose_points(k)), ov = w_.uniform(p_, purpose_points(k) + 1);
            const bool skip = skip_mapped && reader_.lights_.mapped(reader_.connector_.sources()[k]);
            // The same rule as front::Lamps::one_source.
            const Connector::Parts parts = reader_.connector_.parts(k, skip);
            if (parts.broad) {
                sum_all = sum_all + reader_.connector_.broad(cell_, answer_, at_, Colour{1, 1, 1}, p_.key, k,
                                                             Vec2{ou, ov}, reader_.options_.sky_draws, &st_);
                if (r_.tally != nullptr && !bare_) {
                    r_.tally->random = true;
                }
            }
            if (!parts.one) {
                continue;  // The maps hold the rest, or there is none.
            }
            Colour sum{};
            for (int b = 0; b < gd; ++b) {
                for (int aa = 0; aa < gd; ++aa) {
                    const Vec2 u = lattice_point(b * gd + aa, Vec2{ou + Real(0.5), ov + Real(0.5)});
                    sum = sum +
                          reader_.connector_.connection(cell_, answer_, at_, Colour{1.0, 1.0, 1.0}, p_.key, k, u, &st_);
                }
            }
            sum_all = sum_all + (1.0 / (static_cast<Real>(gd) * gd)) * sum;
        }
        return sum_all;
    }

    void Reader::Walk::Event::take_sources() {
        if (lookup_event_) {
            // The arrival is read from the solved field: nothing is added to it (no map, no
            // connection, no deposit: the field holds the sources' light).
        } else if (camera_event_) {
            sources_at_camera();
        } else {
            sources_at_later();
        }
    }

    void Reader::Walk::Event::sources_at_camera() {
        // What the stage proved for this event, where it is the camera line's first (7.3).
        const SkyEvent* certified =
            r_.sky != nullptr && camera_event_ && p_.events == 1 && r_.sky->same(cell_, at_, answer_.visibility.key)
                ? r_.sky
                : nullptr;
        // (An event with no row in the read by look-up takes the direct light of the
        // sources that have a map by the map too: the same light as their connection.)
        const bool maps =
            r_.lookup && reader_.options_.arrival == ArrivalMode::MAP && !reader_.lights_.mapped_cells().empty();
        took_maps_ = maps;
        if (reader_.lamps_by_place_) {
            bool random = false;
            direct_ = reader_.lamps_by_place_->at_camera_event({cell_, answer_, at_, r_.stream, r_.sample, p_.key},
                                                               certified, st_, random);
            if (r_.tally != nullptr && !bare_) {
                r_.tally->random = r_.tally->random || random;
            }
        } else {
            direct_ = connect_lattice(maps);
        }
        // A source taken by a lattice of connections (no map) gives the pixel a keyed random part,
        // which the repetitions measure; where every source has its map the part is exact.
        if (r_.tally != nullptr && !bare_ && !reader_.lamps_by_place_) {
            for (const int s : reader_.connector_.sources()) {
                if (!(maps && reader_.lights_.mapped(s))) {
                    r_.tally->random = true;
                }
            }
        }
        if (maps && !reader_.lamps_by_place_) {
            direct_ =
                direct_ + reader_.lights_.direct(cell_, answer_, at_, Colour{1.0, 1.0, 1.0}, p_.key, &st_, certified);
        }
        if (r_.probe) {
            r_.receiver->direct = direct_;
        }
        light_ = light_ + p_.share * (p_.weight * direct_);
        if (r_.tally != nullptr && !bare_) {
            r_.tally->carried = r_.tally->carried + p_.share * (p_.weight * direct_);
        }
    }

    void Reader::Walk::Event::sources_at_later() {
        // An event of a reader's line: one connection a source; in the expanded look-up
        // the sources that have a map are taken by the map, as at the camera's event.
        const bool maps =
            pushing_ && reader_.options_.arrival == ArrivalMode::MAP && !reader_.lights_.mapped_cells().empty();
        took_maps_ = maps;
        if (reader_.lamps_by_place_) {
            bool random = false;
            reader_.lamps_by_place_->at_later_event({cell_, answer_, at_, r_.stream, r_.sample, p_.key}, p_.weight, st_,
                                                    random, [&](Colour light) { light_ = light_ + p_.share * light; });
            if (r_.tally != nullptr && !bare_) {
                r_.tally->random = r_.tally->random || random;
            }
        } else if (maps) {
            light_ = light_ + p_.share * reader_.lights_.direct(cell_, answer_, at_, p_.weight, p_.key, &st_);
        }
        for (std::size_t k = 0; k < (reader_.lamps_by_place_ ? 0 : n_sources_); ++k) {
            const bool mapped = maps && reader_.lights_.mapped(reader_.connector_.sources()[k]);
            const Connector::Parts parts = reader_.connector_.parts(k, mapped);
            if (!parts.broad && !parts.one) {
                continue;
            }
            const std::uint64_t purpose = purpose_connection(k);
            const Vec2 u{w_.uniform(p_, purpose), w_.uniform(p_, purpose + 1)};
            light_ = light_ + p_.share * reader_.connector_.unmapped(cell_, answer_, at_, p_.weight, p_.key, k, u,
                                                                     mapped, reader_.options_.sky_draws, &st_);
            if (parts.broad && r_.tally != nullptr && !bare_) {
                r_.tally->random = true;
            }
        }
    }

}  // namespace bolt
