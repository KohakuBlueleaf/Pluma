#include "bolt/backend/gaze/instrument.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <set>
#include <stdexcept>

#include "bolt/core/keyed.hpp"
#include "bolt/core/squares.hpp"
#include "in_parallel.hpp"

namespace bolt::gaze {

    namespace {

        // The camera's view in two angles, across and up, from the forward direction.
        class View {
        public:
            explicit View(const CarryCamera& camera)
                : camera_(camera), forward_(normalize(camera.forward)), right_(normalize(cross(forward_, camera.up))),
                  above_(cross(right_, forward_)), half_x_(camera.fov_x_degrees * PI / 360),
                  half_y_(std::atan(std::tan(half_x_) * static_cast<Real>(camera.height) /
                                    static_cast<Real>(camera.width))) {}

            // The beams of at most `degrees` across and up. The view across is counted in the degrees it is
            // given in, so that a whole ratio is a whole number; so is the view up where the two are equal.
            int across(Real degrees) const { return count(camera_.fov_x_degrees / degrees); }
            int up(Real degrees) const {
                return camera_.width == camera_.height ? across(degrees) : count(360 * half_y_ / PI / degrees);
            }

            // The direction at the shares (u, v) of the two angles, and the solid angle a unit of the
            // two shares stands for there, up to one factor of the view.
            Vec3 direction(Real u, Real v, Real* density) const {
                const Real x = std::tan((2 * u - 1) * half_x_), y = std::tan((2 * v - 1) * half_y_);
                const Real r2 = 1 + x * x + y * y;
                *density = (1 + x * x) * (1 + y * y) / (r2 * std::sqrt(r2));
                return normalize(forward_ + x * right_ - y * above_);
            }

        private:
            static int count(Real beams) { return std::max(1, static_cast<int>(std::ceil(beams))); }

            CarryCamera camera_;
            Vec3 forward_, right_, above_;
            Real half_x_, half_y_;
        };

        void add_to(NotFollowed* sum, const NotFollowed& cut) {
            sum->by_weight = sum->by_weight + cut.by_weight;
            sum->by_steps = sum->by_steps + cut.by_steps;
            sum->by_budget = sum->by_budget + cut.by_budget;
        }

        struct BeamFound {
            std::vector<FirstEvent> events;
            std::vector<int> segments;
            NotFollowed cut;
        };

    }  // namespace

    Measurement measure(World& world, const CarryCamera& camera, const GazeCounts& counts) {
        if (!(counts.beam_degrees > 0) || counts.beam_side < 1) {
            throw std::invalid_argument("gaze: a beam needs a width and a count of lines a side of 1 or more");
        }
        const View view(camera);
        const int across = view.across(counts.beam_degrees), up = view.up(counts.beam_degrees);
        const int side = counts.beam_side;
        const Carrier& carrier = world.carrier();
        LineStart eye;
        eye.point = camera.position;
        eye.cell = carrier.inside(camera.position);
        eye.at = eye.cell >= 0 ? LineStart::At::INSIDE : LineStart::At::EMPTY;

        const auto follow_beam = [&](int beam) {
            std::vector<LineStart> starts;
            std::vector<Real> shares;
            Real whole = 0;
            for (int l = 0; l < side * side; ++l) {
                const Real u = (beam % across + (l % side + Real(0.5)) / side) / across;
                const Real v = (beam / across + (l / side + Real(0.5)) / side) / up;
                Real density = 0;
                LineStart start = eye;
                start.direction = view.direction(u, v, &density);
                start.key =
                    mix64(mix64(counts.stream ^ static_cast<std::uint64_t>(beam)) ^ static_cast<std::uint64_t>(l));
                starts.push_back(start);
                shares.push_back(density);
                whole += density;
            }
            BeamFound found;
            for (std::size_t l = 0; l < starts.size(); ++l) {
                const Real share = shares[l] / whole;
                starts[l].weight = {share, share, share};
                Followed line = follow(world, starts[l], counts);
                for (std::size_t e = 0; e < line.ends.size(); ++e) {
                    const Colour w = line.weights[e];
                    found.events.push_back({beam, line.ends[e].cell, std::move(line.ends[e].row),
                                            std::max({w.x, w.y, w.z}), line.places[e]});
                }
                found.segments.push_back(static_cast<int>(line.segments));
                add_to(&found.cut, line.cut);
            }
            return found;
        };

        Measurement out;
        out.beams = across * up;
        // The cells the beams' middles meet first get their assets now; one met later is made by the line that meets
        // it.
        std::vector<int> first(static_cast<std::size_t>(out.beams), -1);
        in_parallel(first.size(), [&](std::size_t beam) {
            const int b = static_cast<int>(beam);
            Real density = 0;
            const Vec3 d = view.direction((b % across + Real(0.5)) / across, (b / across + Real(0.5)) / up, &density);
            CarrierHit hit;
            if (carrier.first_region(eye.point, d, eye.cell, counts.stream, &hit)) {
                first[beam] = hit.cell;
            }
        });
        std::set<int> met(first.begin(), first.end());
        met.erase(-1);
        const std::vector<int> cells(met.begin(), met.end());
        world.make_assets(cells);
        out.lines = static_cast<long>(out.beams) * side * side;
        std::vector<BeamFound> found(static_cast<std::size_t>(out.beams));
        world.in_parallel(found.size(), [&](std::size_t beam) { found[beam] = follow_beam(static_cast<int>(beam)); });
        for (BeamFound& beam : found) {
            std::move(beam.events.begin(), beam.events.end(), std::back_inserter(out.events));
            for (const int n : beam.segments) {
                out.segments += n;
                out.line_segments.push_back(n);
            }
            add_to(&out.cut, beam.cut);
            const Colour cut = beam.cut.sum();
            out.largest_cut = std::max({out.largest_cut, cut.x, cut.y, cut.z});
        }
        return out;
    }

}  // namespace bolt::gaze
