#include "../formula_state.hpp"

#include <algorithm>
#include <cmath>
#include <map>

#include "bolt/core/squares.hpp"
#include "bolt/frontend/formula/formula_constants.hpp"

namespace bolt::detail {

    using formula_constants::SOLID_END_MARGIN;

    void FormulaState::solid_intervals(Vec3 origin, Vec3 direction, Real length,
                                       std::vector<std::pair<Real, Real>>* out) const {
        out->clear();
        if (!solid_index) {
            return;
        }
        // The crossings are looked for a little past the segment's end (SOLID_END_MARGIN of its
        // length): a segment that ends ON a surface of the solid it is inside (a line that left
        // an event toward the back side, the connection's end on a surface) has that surface
        // as its first crossing, from behind, which is how it is known to have begun inside.
        std::vector<std::pair<Real, int>> hits;
        solid_index->tree.all_hits(origin, direction, length * (1.0 + SOLID_END_MARGIN), &hits);
        if (hits.empty()) {
            return;
        }
        // A mesh whose first crossing is from behind began inside: its counter starts at 1.
        std::map<int, int> counter;
        int solid = 0;
        for (const auto& hit : hits) {
            const int mesh = pieces[static_cast<std::size_t>(hit.second)].mesh;
            if (counter.find(mesh) == counter.end()) {
                const bool from_front = dot(direction, pieces[static_cast<std::size_t>(hit.second)].frame.m) < 0.0;
                counter[mesh] = from_front ? 0 : 1;
                solid += counter[mesh];
            }
        }
        Real opened = 0.0;
        for (const auto& hit : hits) {
            const int mesh = pieces[static_cast<std::size_t>(hit.second)].mesh;
            const bool from_front = dot(direction, pieces[static_cast<std::size_t>(hit.second)].frame.m) < 0.0;
            const int before = solid;
            counter[mesh] += from_front ? 1 : -1;
            solid += from_front ? 1 : -1;
            if (before <= 0 && solid > 0) {
                opened = hit.first;
            } else if (before > 0 && solid <= 0) {
                if (opened < length) {
                    out->push_back({opened, std::min(hit.first, length)});
                }
            }
        }
        if (solid > 0 && opened < length) {
            out->push_back({opened, length});
        }
    }

    void FormulaState::write_medium_row(Vec3 start, Vec3 direction, Real length, Colour line_weight, bool light,
                                        Receiver& row) const {
        if (!patches) {
            return;
        }
        const FormulaState& st = *this;
        const PatchSet& patches = *st.patches;
        const Real sigma = patches.sigma();
        if (!(sigma > 0.0)) {
            return;
        }
        std::vector<PatchSet::BoxPiece> crossed;
        patches.segment_boxes(start, direction, length, &crossed);
        // The medium does not exist inside a closed solid that transmits: the pieces of the segment inside one
        // are left out and the optical length counts only what lies outside (the tables' own rule).
        std::vector<std::pair<Real, Real>> solids;
        st.solid_intervals(start, direction, length, &solids);
        const auto optical = [&](Real t) {
            Real inside = 0.0;
            for (const auto& interval : solids) {
                inside += std::max<Real>(0.0, std::min(t, interval.second) - interval.first);
            }
            return t - inside;
        };
        std::vector<PatchSet::BoxPiece> boxes;
        for (const PatchSet::BoxPiece& piece : crossed) {
            Real a = piece.t1;
            for (const auto& interval : solids) {
                if (interval.second <= a || interval.first >= piece.t2) {
                    continue;
                }
                if (interval.first > a) {
                    boxes.push_back({piece.box, a, interval.first});
                }
                a = std::max(a, interval.second);
            }
            if (a < piece.t2) {
                boxes.push_back({piece.box, a, piece.t2});
            }
        }
        const Colour albedo = patches.medium_albedo();
        std::vector<std::pair<int, Real>> support;
        for (const PatchSet::BoxPiece& piece : boxes) {
            if (piece.box < 0) {
                continue;
            }
            const Real collided = std::exp(-sigma * optical(piece.t1)) - std::exp(-sigma * optical(piece.t2));
            const Colour weight = collided * (albedo * line_weight);
            const bool isotropic = patches.patch(piece.box).uniform;
            if (light) {
                if (isotropic) {
                    // The box's one state: the row is after the response (the albedo), the light
                    // that arrives in it is the collided share of the line's light.
                    const Unknown box_unknown{{SetKind::PRIVATE, 0}, patches.leaving_first(piece.box)};
                    row.add(box_unknown, weight);
                    row.add_incident(box_unknown, collided * line_weight);
                } else {
                    const std::vector<Real> share = st.sphere->leaving_shares(direction, patches.medium_g());
                    for (std::size_t k = 0; k < share.size(); ++k) {
                        row.add({{SetKind::PRIVATE, 0}, patches.leaving_first(piece.box) + static_cast<int>(k)},
                                share[k] * weight);
                    }
                }
            } else {
                const Vec3 middle = start + (0.5 * (piece.t1 + piece.t2)) * direction;
                patches.reconstruction(piece.box, middle, &support);
                std::vector<Real> phase_toward;
                if (!isotropic) {
                    phase_toward = st.sphere->arriving_phase(-1.0 * direction, patches.medium_g());
                }
                for (const auto& [r, w] : support) {
                    if (isotropic) {
                        row.add({{SetKind::PRODUCT, st.product_field}, patches.arriving_first(r)}, w * weight);
                    } else {
                        for (std::size_t k = 0; k < phase_toward.size(); ++k) {
                            row.add(
                                {{SetKind::PRODUCT, st.product_field}, patches.arriving_first(r) + static_cast<int>(k)},
                                (w * 4.0 * PI * phase_toward[k]) * weight);
                        }
                    }
                }
            }
        }
    }

}  // namespace bolt::detail
