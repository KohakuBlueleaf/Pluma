// The sources' direct light at an event a line's weight goes on from (docs/read_halves.md 2, 9 and 10): by the
// lamps' maps, by connections, and through the event's sharp slots. It asks the world and no solution.
#pragma once

#include <cstdint>
#include <functional>
#include <mutex>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/carry/goes_on.hpp"
#include "bolt/backend/carry/turned/turned_pairs.hpp"
#include "bolt/backend/carry/unfound/unfound.hpp"
#include "bolt/backend/read/connect.hpp"
#include "bolt/backend/read/front/lamps/known_lamps.hpp"
#include "bolt/backend/read/front/lamps/lamp_index.hpp"
#include "bolt/backend/read/lights.hpp"

namespace bolt {
    struct ReadOptions;
}

namespace bolt::front {

    // The surface emitters whose direct hits and connections have matching support, in the order of the cells;
    // none where some cell has volume emission, a medium or a field part only, which no such certificate covers.
    std::vector<int> surface_sources(const Carrier& carrier);
    // The lamps with an extent, of which an event draws when there are more than it may ask one by one.
    int drawable_lamps(const Carrier& carrier, const SourceIndex& index);
    // Whether an event takes each of the lamps with extent for itself (ReadOptions::lamp_draws).
    bool takes_each_lamp(const Carrier& carrier, const ReadOptions& options, const LampIndex* index);

    // An event of a line: its cell and answer, its world point, the line's key there and the stream of its draws.
    struct Event {
        int cell = -1;
        const Answer& answer;
        Vec3 point{};
        std::uint64_t stream = 0, sample = 0, key = 0;
        // What is known of the lamps for it and its neighbours, or null.
        const LampGroup* group = nullptr;

        Real uniform(std::uint64_t purpose) const;
    };

    class Lamps {
    public:
        // The carrier, the maps, the options and the index must outlive it. Throws std::invalid_argument where the
        // options ask for draws and there is no index.
        Lamps(const Carrier& carrier, const LightMaps& maps, const ReadOptions& options, const LampIndex* index);

        // Whether lamps are taken by place: ReadOptions::lamp_draws is given and the world has more of them than that.
        bool by_place() const { return index_ != nullptr; }
        // Whether an event takes the sources that have a map by the map.
        bool by_maps() const { return by_maps_; }
        // Whether a source that has a map is in `cell`.
        bool mapped(int cell) const;

        // The maps' light at an event where no number decides it: the same for every repetition.
        struct Fixed {
            Colour light{};
            bool known = false;
        };
        // At a camera line's event, per unit weight: a lattice of points a source, and the maps. `sky`: what is
        // proven for the event (7.3), or none. `random` is set where a number was drawn for it. `broad`: with the broad
        // parts of the sources; without them `broad_at` gives them, any time later. `fixed`: taken where it is known,
        // else filled where it can be.
        Colour at_camera_event(const Event& e, const SkyEvent* sky, ReadStats& stats, bool& random, bool broad = true,
                               Fixed* fixed = nullptr) const;
        // At a later event, for a line of weight `weight`: the maps' light, then one connection a source, each given
        // to `add` in this order.
        void at_later_event(const Event& e, Colour weight, ReadStats& stats, bool& random,
                            const std::function<void(Colour)>& add, bool broad = true) const;
        // The broad parts alone, per unit weight, of a camera event or of a later one. Of all that is taken at an event
        // only they look where the sky was seen to stand open (LampIndex::sky).
        Colour broad_at(const Event& e, bool camera, ReadStats& stats) const;
        // Whether a source has such a part.
        bool has_broad() const { return has_broad_; }
        // Per unit weight, the event's whole continuous response toward a place light arrives from, its narrow lobes'
        // with it, times the irradiance there for a strength of one (ArrivalPlace::spread).
        // `lobes`: with that of the narrow lobes' lines.
        Colour response(const Event& e, const ArrivalPlace& place, bool lobes = true) const;
        // Per unit weight, through the sharp slots of the event: the light of the sources no line can hit.
        // `brought`: the sources whose light by the event's lobes is not wanted (TurnedPairs::has_bare).
        Colour through_slots(const Event& e, ReadStats& stats, const TurnedPairs* brought = nullptr) const;

        // Whether a camera event is to ask for the sky through its narrow lobes itself (`sky_through_lobes`), in place
        // of what the line that leaves by one of them finds there: where the open sky would bring more through them
        // than `direct`, the light that the event has straight (the largest channel, per unit weight). No number that
        // the lobes' own lines depend on decides it.
        bool asks_sky(const Event& e, Real direct) const;
        // Whether there is a sky to be asked so.
        bool has_sky() const { return static_cast<bool>(sky_along_); }
        // Per unit weight, the sky that is seen straight through the event's narrow lobes: along the lines of their
        // lattices, laid several times, drawn by their weights. What the event's group knows of a direction saves its
        // line of sight.
        Colour sky_through_lobes(const Event& e, ReadStats& stats) const;

        // A sharp slot `g` along `direction` (the cell's frame), toward the surface emitters: the line keeps
        // `hit_share` of what it hits, and the rest is `light`, taken here by connection, per unit weight.
        struct SlotShare {
            Real hit_share = 1.0;
            Colour light{};
            bool taken = false;
            // By place: the density of the line's direction, from which `kept` says its share of a lamp when it hits
            // one. Negative: `hit_share` holds for every lamp.
            Real density = -1.0;
        };
        // `floor`: the common lower bound of the sources' densities at the event, negative until it is made.
        SlotShare share_slot(const Event& e, const GoesOn& g, Vec3 direction, std::uint64_t slot_key, Real& floor,
                             ReadStats& stats) const;
        // Its two parts. The line's: `light` is left 0, and no lamp is looked for. Where it is `taken`, the rest: by
        // the same `floor`, any time later.
        // `at`: the event's cell as it was asked.
        SlotShare line_share(const UnifiedCell& at, const Event& e, const GoesOn& g, Vec3 direction, Real& floor) const;
        // `brought`: the lamps whose light by a lobe of this cell comes from their side are left out; null: none is.
        Colour slot_light(const Event& e, const GoesOn& g, std::uint64_t slot_key, Real floor, ReadStats& stats,
                          const TurnedPairs* brought = nullptr) const;
        // By place, what a line that left `from` in a direction of that density keeps of the lamp of `cell`.
        Real kept(int cell, Vec3 from, Real density) const;
        // Whether the emitter of `cell` is one whose hits are shared so.
        bool shared(int cell) const;

    private:
        // Whether the event takes the source of that cell from its map. One whose group's lists speak of the source
        // never does: it is asked by connections, on an edge by more of them. So what a tile finds decides how many
        // connections there are and never which of two computations gives the light.
        bool by_map(const Event& e, int cell) const;
        // Whether the event may stand on the edge of the shadow in the light of that source, by its group's trial. It
        // then asks the source by `part_draws` connections.
        static bool at_edge(const Event& e, int cell);
        // The source `k` of the connector at a camera line's event, but for its map. `least`: that many draws at least.
        Colour one_source(const Event& e, std::size_t k, ReadStats& stats, bool& random, bool broad,
                          int least = 1) const;
        // The lamps that the event's group sees whole, per unit weight: in closed form and with no line. `irradiance`:
        // theirs about the law's normal, of the largest channel; left as it is where there are none.
        Colour seen_whole(const Event& e, ReadStats& stats, bool& random, Real* irradiance) const;
        // The broad part of the source `k` of the connector, per unit weight: by what the event's group knows of the
        // sky, or as Connector::broad draws it by `shift`.
        Colour broad_part(const Event& e, std::size_t k, Vec2 shift, ReadStats& stats) const;
        Colour by_squares(const Event& e, const KnownSky& sky, ReadStats& stats) const;
        // The same of an event that knows nothing of the sky: draws by the sky's own law, by what the solve saw of it
        // where it says something, and by the event's own, a direction weighed by how often either comes to it.
        Colour by_both_laws(const Event& e, int source, Vec2 shift, ReadStats& stats) const;
        // Of an event on a surface: whether its own law draws by the cosine alone, so that draws along it find no more
        // than others: as the cell says, or as the law's density shows.
        bool draws_by_cosine(const Event& e) const;
        // The place beyond the scene that x sees along a direction of the sky; empty: there is no sky or more than one.
        std::function<SourceToward(Vec3 x, Vec3 d)> sky_along_;
        int empty_ = -1;
        // The radiance a line that leaves the scene along `d` finds; in the empty space's frame.
        Colour sky_seen_along(Vec3 from, Vec3 d) const;
        // What the event's group says of the sky along `d`, in the same frame: that it is open, hidden, or nothing.
        enum class SkyThere { WHOLE, NONE, PERHAPS };
        SkyThere sky_told(const Event& e, Vec3 d) const;
        // Whether the event's group says that the source of `cell` has no line to be sent to.
        bool settled(const Event& e, int cell) const;
        bool sees_whole(const Event& e, int cell) const;
        // The lamps taken by place (ReadOptions::lamp_draws), per unit weight.
        Colour by_place(const Event& e, const SkyEvent* sky, ReadStats& stats, bool& random, bool broad,
                        bool camera) const;
        // Of the lamps by place, what is left for the draws: which are not to be drawn, for they were taken each for
        // itself; and, where the event has a group, by its lamps in part the bound of each here (0: not drawn), their
        // sum and that of those its cell's faces saw.
        struct ToDraw {
            std::vector<SourceItem> near;
            std::vector<Real> bound;
            // Of the lamps in flat mirrors, behind those: what each sends here with nothing in the way.
            std::vector<Real> images;
            Real all = 0, seen = 0;
            int draws = 0;
        };
        // Calls `one` with each lamp that is taken for itself, which gives back by how many draws. `whole`: the
        // irradiance of the lamps that the event's group sees whole; as many draws of ReadOptions::lamp_draws are made
        // as is the share of the lamps in part in what they and those may bring; null: all of them.
        ToDraw take_near(const Event& e, Vec3 normal, const Real* whole, ReadStats& stats,
                         const std::function<int(int cell)>& one) const;
        // The draws among the lamps left: calls `take` with each lamp's place in the connector, the whole probability
        // of the draw and its point on the lamp; `key` keys the numbers.
        void draw(const Event& e, std::uint64_t key, Vec3 normal, const ToDraw& left, ReadStats& stats,
                  const std::function<void(std::size_t k, Real probability, Vec2 u)>& take) const;
        // The light of the lamps left, of an event that knows nothing of them: some for each line are drawn, each is
        // weighed by what it would bring to the event if nothing stood in the way, and the lines go to those kept in
        // proportion.
        Colour by_candidates(const Event& e, Vec3 normal, const ToDraw& left, ReadStats& stats) const;
        // The same among those that the event's group sees in part, and `image` with the lamps in flat mirrors.
        void draw_in_part(const Event& e, std::uint64_t key, Vec3 normal, const ToDraw& left, ReadStats& stats,
                          const std::function<void(std::size_t k, Real probability, Vec2 u)>& take,
                          const std::function<void(const LampImage& of, Real probability, Vec2 u)>& image) const;
        // What each of the event's lamps in flat mirrors sends to it with nothing in the way, of the largest channel.
        std::vector<Real> images_of(const Event& e) const;
        // The light of a point of such a lamp, per unit weight and over the density of `u`, through both parts of the
        // way.
        Colour by_mirror(const Event& e, const LampImage& of, Vec2 u, ReadStats& stats) const;
        // That of all of them, by as many draws as there are, ReadOptions::lamp_draws at the most.
        Colour by_mirrors(const Event& e, ReadStats& stats, bool& random) const;
        // What a point of the lamp of `cell` sends through the slot, but for what stands in the way.
        struct SlotTerm {
            Real factor = 0;
            Colour response{}, radiance{};
            LineSegment leaving{};
            Vec3 target{};
            // `scale` times the light that comes through the transmittance T.
            Colour light(Real scale, Colour T) const { return (scale * factor) * (response * T * radiance); }
        };
        // `floor`: the density of the lamp's points that parts the light between the line and the connection.
        SlotTerm slot_term(const Event& e, const GoesOn& g, int cell, Vec2 u, Real floor) const;
        Colour slot_by_place(const Event& e, const GoesOn& g, std::uint64_t slot_key, ReadStats& stats,
                             const TurnedPairs* brought) const;
        // The certified lower bound of the density with which the lamp of `cell` proposes a point seen from x, or 0.
        Real density_floor(int cell, Vec3 x) const;

        const Carrier& carrier_;
        const LightMaps& maps_;
        const ReadOptions& options_;
        Connector connector_;
        std::vector<int> surfaces_;
        bool by_maps_ = false;
        const LampIndex* index_ = nullptr;
        bool has_broad_ = false;
        const SkySeen* seen_sky_ = nullptr;
        // By square of the sky (KnownSky) the part of `seen_sky_` its middle lies in; named at the first question.
        mutable std::once_flag squares_named_;
        mutable std::vector<int> seen_part_;
        // By place: the sources that are not drawn, by their place in the connector, and those of them with a map; by
        // cell of the carrier the place in the connector of a lamp that is drawn (-1: none).
        std::vector<std::size_t> others_;
        std::vector<int> other_maps_, place_of_;
        // The cells with a map.
        std::vector<int> mapped_;
    };

}  // namespace bolt::front
