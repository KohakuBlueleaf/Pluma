#include "bolt/backend/carry/unfound/unfound_light.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <span>
#include <stdexcept>
#include <tuple>

#include "bolt/core/numerics.hpp"
#include "bolt/core/sum.hpp"
#include "unfound_walk.hpp"

namespace bolt {

    namespace {

        // By cell: its slice of a sum over the unknowns, for the cells that have any.
        using ByCell = std::map<int, std::vector<Colour>>;

        // The deposits on the private unknowns of the cells, added in their order.
        ByCell by_cell(const AssembledScene& scene, const FieldSolution& solution,
                       const std::vector<std::pair<int, Colour>>& deposits) {
            ByCell out;
            if (deposits.empty()) {
                return out;
            }
            // The first private unknown of each cell that has one set, in their order.
            std::vector<std::pair<int, int>> starts;
            for (std::size_t c = 0; c < scene.numbering.private_first.size(); ++c) {
                if (scene.numbering.private_first[c].size() == 1) {
                    starts.push_back({scene.numbering.private_first[c].front(), static_cast<int>(c)});
                }
            }
            for (const auto& [g, w] : deposits) {
                const auto next =
                    std::upper_bound(starts.begin(), starts.end(), std::pair{g, scene.numbering.unknown_count});
                if (next == starts.begin()) {
                    continue;  // an entry's
                }
                const auto [first, cell] = *std::prev(next);
                const auto states = solution.products[static_cast<std::size_t>(cell)].find("leaving_landed");
                if (states == solution.products[static_cast<std::size_t>(cell)].end() ||
                    static_cast<std::size_t>(g - first) >= states->second.size()) {
                    continue;
                }
                std::vector<Colour>& own = out[cell];
                own.resize(states->second.size());
                Colour& v = own[static_cast<std::size_t>(g - first)];
                v = v + w;
            }
            return out;
        }

        // The arrivals of one patch that are taken as one.
        struct Sum {
            Vec3 from{};
            std::array<Vec3, 3> turn{};
            Real weight = 0.0;
            Colour strength{};
        };

        // The cell of directions, and of relative distance, an arrival belongs to, all of a patch seen from one point.
        using Bin = std::tuple<bool, bool, int, int, int, int>;

        // `nearest` is the least distance, from the point, of the places of the patch that are not far: the bins of
        // distance are of the ratio to it, which no unit of lengths touches.
        Bin bin_of(const ArrivalPlace& p, Vec3 at, int directions, Real nearest) {
            const Vec3 way = p.far ? p.from : p.from - at;
            const int axis = std::abs(way.x) >= std::abs(way.y) ? (std::abs(way.x) >= std::abs(way.z) ? 0 : 2)
                                                                : (std::abs(way.y) >= std::abs(way.z) ? 1 : 2);
            const Real major = std::abs(way[axis]);
            const auto place = [&](Real v) {
                return std::min(directions - 1, static_cast<int>((Real(0.5) * (v / major + Real(1.0))) * directions));
            };
            const int distance =
                p.far ? 0 : static_cast<int>(std::floor(std::log(length(way) / nearest) * Real(0.5) * directions));
            return {p.far,
                    p.bent,
                    2 * axis + (way[axis] < 0.0 ? 1 : 0),
                    place(way[(axis + 1) % 3]),
                    place(way[(axis + 2) % 3]),
                    distance};
        }

        // Whether two places are one but for rounding, seen from a patch's arrival.
        bool same_place(const ArrivalPlace& a, const ArrivalPlace& b, Vec3 at) {
            const Real scale = a.far ? Real(1.0) : length(a.from - at);
            return a.far == b.far && !a.bent && !b.bent &&
                   length(a.from - b.from) <= numerics().unfound_same_place * scale;
        }

        // ArrivalPlaces::up_to.
        void add_shares(Unfound* light) {
            const auto size = [&](int k) {
                const Colour c = light->strength[static_cast<std::size_t>(k)];
                return c.x + c.y + c.z;
            };
            light->arrivals.up_to.resize(light->arrivals.places.size());
            for (const std::vector<int>& first : light->arrivals.first) {
                for (std::size_t p = 0; p + 1 < first.size(); ++p) {
                    CompensatedSum all, sum;
                    for (int k = first[p]; k < first[p + 1]; ++k) {
                        all += size(k);
                    }
                    for (int k = first[p]; k < first[p + 1]; ++k) {
                        sum += size(k);
                        light->arrivals.up_to[static_cast<std::size_t>(k)] =
                            k + 1 < first[p + 1] ? sum.value() / all.value() : Real(1);
                    }
                }
            }
        }

    }  // namespace

    std::unique_ptr<Unfound> unfound_light(const Carrier& carrier, const AssembledScene& scene,
                                           const FieldSolution& solution, const std::vector<UnfoundSheet>& sheets,
                                           const UnfoundCounts& counts, UnfoundWork* work) {
        return unfound_of(carrier, scene, solution, carry_detail::follow_unfound(carrier, scene, sheets, counts, work),
                          counts.directions);
    }

    std::unique_ptr<Unfound> unfound_of(const Carrier& carrier, const AssembledScene& scene,
                                        const FieldSolution& solution, const UnfoundDeposits& deposits,
                                        int directions) {
        auto out = unfound_places(static_cast<std::size_t>(carrier.count()), deposits, directions);
        if (out) {
            give_unfound_field(carrier, scene, solution, deposits, out.get());
        }
        return out;
    }

    void give_unfound_field(const Carrier& carrier, const AssembledScene& scene, const FieldSolution& solution,
                            const UnfoundDeposits& deposits, Unfound* out) {
        out->field.u.resize(static_cast<std::size_t>(scene.numbering.unknown_count));
        out->field.xu.resize(out->field.u.size());
        out->field.products.resize(solution.products.size());
        for (const auto& [g, w] : deposits.entered) {
            Colour& v = out->field.xu[static_cast<std::size_t>(g)];
            v = v + w;
        }
        for (auto& [c, tail] : by_cell(scene, solution, deposits.incident)) {
            const Abilities& a = carrier.cell(c).abilities;
            const auto& have = solution.products[static_cast<std::size_t>(c)];
            const auto arrival = have.find("arrival_field");
            if (!a.separate_tail || arrival == have.end()) {
                continue;
            }
            // The cell takes a tail out of an arrival: out of nothing, its negative is the arrival itself.
            for (Colour& v : tail) {
                v = -1.0 * v;
            }
            std::vector<Colour> arriving(arrival->second.size()), slopes;
            a.separate_tail(tail, arriving, slopes);
            auto& products = out->field.products[static_cast<std::size_t>(c)];
            products["arrival_field"] = std::move(arriving);
            products["slopes"] = std::move(slopes);
        }
        for (const auto& [c, laid] : by_cell(scene, solution, deposits.laid)) {
            const Abilities& a = carrier.cell(c).abilities;
            if (a.directional_landed) {
                out->field.products[static_cast<std::size_t>(c)]["leaving_landed"] = a.directional_landed(laid);
            }
        }
    }

    std::unique_ptr<Unfound> unfound_places(std::size_t cells, const UnfoundDeposits& deposits, int directions) {
        if (directions < 1) {
            throw std::invalid_argument("unfound: the cells of directions are a count of 1 or more");
        }
        if (deposits.empty()) {
            return nullptr;
        }
        auto out = std::make_unique<Unfound>();
        std::map<std::pair<int, int>, std::map<Bin, Sum>> patches;
        std::map<std::pair<int, int>, Vec3> seen_from;
        std::map<std::pair<int, int>, Real> nearest;
        for (const UnfoundDeposits::Arrival& a : deposits.arrivals) {
            const std::pair<int, int> patch{a.cell, a.patch};
            const Vec3 at = seen_from.emplace(patch, a.at).first->second;
            const ArrivalPlace place = a.place.bent ? a.place.seen_from(at) : a.place;
            if (!place.far) {
                const Real distance = length(place.from - at);
                const auto found = nearest.emplace(patch, distance);
                if (!found.second && distance < found.first->second) {
                    found.first->second = distance;
                }
            }
        }
        for (const UnfoundDeposits::Arrival& a : deposits.arrivals) {
            const std::pair<int, int> patch{a.cell, a.patch};
            const Vec3 at = seen_from.at(patch);
            const ArrivalPlace place = a.place.bent ? a.place.seen_from(at) : a.place;
            const Real spread = place.spread(a.at);
            const Colour strength = spread > 0.0 ? (1.0 / spread) * a.irradiance : Colour{};
            const Real weight = strength.x + strength.y + strength.z;
            if (!(weight > 0.0)) {
                continue;
            }
            Sum& s = patches[patch][bin_of(place, at, directions, place.far ? Real(1.0) : nearest.at(patch))];
            s.from = s.from + weight * place.from;
            for (std::size_t k = 0; k < s.turn.size(); ++k) {
                s.turn[k] = s.turn[k] + weight * place.turn[k];
            }
            s.weight += weight;
            s.strength = s.strength + strength;
        }
        out->arrivals.first.resize(cells);
        std::vector<std::vector<std::pair<int, std::pair<int, int>>>> ranges(cells);
        for (const auto& [patch, bins] : patches) {
            const std::size_t begin = out->arrivals.places.size();
            const Vec3 at = seen_from.at(patch);
            for (const auto& [bin, s] : bins) {
                ArrivalPlace place{(1.0 / s.weight) * s.from, std::get<0>(bin), false, {}, {}};
                if (place.far) {
                    place.from = normalize(place.from);
                }
                if (std::get<1>(bin)) {
                    place.bent = true;
                    place.at = at;
                    for (std::size_t k = 0; k < s.turn.size(); ++k) {
                        place.turn[k] = (1.0 / s.weight) * s.turn[k];
                    }
                }
                // One source by one flat mirror may lie on the border of two cells of directions.
                std::size_t k = begin;
                while (k < out->arrivals.places.size() && !same_place(place, out->arrivals.places[k], at)) {
                    ++k;
                }
                if (k == out->arrivals.places.size()) {
                    out->arrivals.places.push_back(place);
                    out->strength.push_back(s.strength);
                } else {
                    out->strength[k] = out->strength[k] + s.strength;
                }
            }
            ranges[static_cast<std::size_t>(patch.first)].push_back(
                {patch.second, {static_cast<int>(begin), static_cast<int>(out->arrivals.places.size())}});
        }
        // By cell and patch the first place: the patches are in their order, and those without any are empty.
        for (std::size_t c = 0; c < cells; ++c) {
            if (ranges[c].empty()) {
                continue;
            }
            std::vector<int>& first = out->arrivals.first[c];
            first.assign(static_cast<std::size_t>(ranges[c].back().first) + 2, ranges[c].front().second.first);
            int end = ranges[c].front().second.first;
            std::size_t k = 0;
            for (std::size_t p = 0; p + 1 < first.size(); ++p) {
                first[p] = end;
                if (k < ranges[c].size() && ranges[c][k].first == static_cast<int>(p)) {
                    end = ranges[c][k].second.second;
                    ++k;
                }
            }
            first.back() = end;
        }
        add_shares(out.get());
        return out;
    }

}  // namespace bolt
