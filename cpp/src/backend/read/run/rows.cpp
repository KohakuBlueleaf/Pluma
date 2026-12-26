#include "packet.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "../spatial/charts.hpp"
#include "bolt/backend/read/angular.hpp"
#include "bolt/backend/read/entry_light.hpp"

namespace bolt {

    namespace {

        Colour channel_abs(Colour c) {
            return {std::fabs(c.x), std::fabs(c.y), std::fabs(c.z)};
        }

        Colour channel_max(Colour a, Colour b) {
            return {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)};
        }

    }  // namespace

    Colour Reader::radiance(const FieldSolution& field, int cell, bool in, int local) const {
        const AssembledScene& scene = *in_.scene;
        const std::size_t c = static_cast<std::size_t>(cell);
        const CellEntries& e = scene.cell_entries[c];
        const Real nu =
            in ? e.in_measure[static_cast<std::size_t>(local)] : e.out_measure[static_cast<std::size_t>(local)];
        return (1.0 / nu) *
               (in ? in_light(field, scene.numbering, c, local) : out_light(field, scene.numbering, c, local));
    }

    void Reader::prepare_surface() {
        std::vector<SurfaceCharts::OfCell> light(static_cast<std::size_t>(carrier_.count()));
        for (std::size_t c = 0; in_.solution && c < light.size() && c < in_.solution->products.size(); ++c) {
            const auto& products = in_.solution->products[c];
            const auto arrival = products.find(ARRIVAL_FIELD), slopes = products.find("slopes"),
                       mean = products.find("diffuse_exit_mean");
            if (arrival != products.end() && slopes != products.end() && !arrival->second.empty() &&
                slopes->second.size() == 2 * arrival->second.size()) {
                light[c] = {&arrival->second, &slopes->second, mean != products.end() ? &mean->second : nullptr,
                            nullptr};
            }
        }
        surfaces_ = std::make_shared<const SurfaceCharts>(carrier_, light);
    }

    Real Reader::surface_pitch(int cell, int chart, ReadStats& stats) const {
        return surfaces_ ? surfaces_->pitch(cell, chart, stats) : Real(0);
    }

    bool Reader::surface_row(const LookupRow& row, int cell, const Answer& a, RowRead& out, ReadStats& stats) const {
        if (!surfaces_ || a.kind != Answer::Kind::EVENT || a.segment_row_items || row.items.empty())
            return false;
        const auto& first = row.items.front();
        const auto named = [&](const Unknown& u, const char* name) {
            return u.set.kind == SetKind::PRODUCT && u.index >= 0 &&
                   size_t(u.set.index) < product_names_[cell].size() && product_names_[cell][u.set.index] == name;
        };
        const int j = first.unknown.index;
        Colour value{};
        const auto on_chart = [&](int state) {
            const SurfaceCharts::Answer answer = surfaces_->value(cell, state, a.point, &value, stats);
            const bool given = answer == SurfaceCharts::Answer::GIVEN;
            if (!hybrid() && answer != SurfaceCharts::Answer::NO_CHART) {
                ++stats.spatial_queries;
                ++(given ? stats.spatial_field : stats.spatial_rejected);
            }
            return given;
        };
        if (!a.lines && !a.value && named(first.unknown, "leaving_landed")) {
            if (!on_chart(-1 - j))
                return false;
        } else {
            if (!named(first.unknown, ARRIVAL_FIELD))
                return false;
            for (size_t i = 1; i < row.items.size(); ++i) {
                const auto& u = row.items[i].unknown;
                if (!named(u, "slopes") || u.index / 2 != j)
                    return false;
            }
            if (!on_chart(j))
                return false;
            out.arrival_weight = first.weight;
        }
        out.field = first.weight * value;
        return true;
    }

    // The row of an event, read by look-up (7.1). A named product or a private unknown: weight
    // times the value the cell wrote (the cell reconstructs across its own unknowns itself);
    // `arrival_field` is the whole arrival, so nothing is read beside it. An in-entry: the flux of xu, through the
    // reconstruction of the entries around the line that stands for it (or as one value an entry where `reconstruct` is
    // off). The predicted size is the first order of the representation term: delta the weights times the reconstructed
    // read less the read of one value an entry, span the weights times the largest difference of the neighbouring
    // values the row combines (for the unknowns of a product or a private set: the half range of the values the row
    // combines).
    Reader::RowRead Reader::read_row(const LookupRow& row, int cell, const Answer& a, const FieldSolution& sol,
                                     ReadStats* stats) const {
        RowRead out;
        // Only total tables are valid for a terminal row after an integration.
        if (&sol == in_.solution && surface_row(row, cell, a, out, *stats))
            return out;
        const EntryNumbering& num = in_.scene->numbering;
        const std::size_t c = static_cast<std::size_t>(cell);
        const CellEntries& en = in_.scene->cell_entries[c];
        const Real inf = std::numeric_limits<Real>::infinity();
        Colour lo{inf, inf, inf}, hi{-inf, -inf, -inf}, weights{};
        bool own_unknowns = false;
        std::vector<Reconstruction::Term> terms;
        for (const LookupRow::Item& it : row.items) {
            const Unknown& u = it.unknown;
            Colour value;
            switch (u.set.kind) {
                case SetKind::PRODUCT: {
                    const std::string& name = product_names_[c][static_cast<std::size_t>(u.set.index)];
                    if (options_.gather == GatherMode::ANGULAR) {
                        const auto values = in_.angular->products.at(c).at(u.set.index);
                        if (static_cast<std::size_t>(u.index) >= values.size()) {
                            ++stats->row_item_missing;
                            continue;
                        }
                        value = values[u.index];
                        ++stats->angular_products;
                    } else {
                        const auto found = sol.products[c].find(name);
                        if (found == sol.products[c].end()) {
                            ++stats->row_item_missing;
                            continue;
                        }
                        value = found->second[static_cast<std::size_t>(u.index)];
                    }
                    if (name == ARRIVAL_FIELD) {
                        out.arrival_weight = out.arrival_weight + it.weight;
                    }
                    break;
                }
                case SetKind::PRIVATE: {
                    value = held_light(sol, num, c, u.set.index, u.index);
                    break;
                }
                case SetKind::OUT: {
                    out.field = out.field + it.weight * out_light(sol, num, c, u.index);
                    continue;
                }
                case SetKind::IN: {
                    const std::size_t j = static_cast<std::size_t>(u.index);
                    const Colour one = in_light(sol, num, c, u.index);
                    const Real nu = en.in_measure[j];
                    Vec2 st, sq;
                    recon_[c]->reading_line(u.index, a.point, &st, &sq);
                    recon_[c]->weights(true, en.in_ref[j].piece, st, sq, &terms);
                    if (terms.empty()) {
                        out.field = out.field + it.weight * one;
                        continue;
                    }
                    const Colour own = (1.0 / nu) * one;
                    Colour dev{};
                    for (const Reconstruction::Term& t : terms) {
                        dev = channel_max(dev, channel_abs(radiance(sol, cell, true, t.local) - own));
                    }
                    const Colour rec = recon_[c]->value(true, en.in_ref[j].piece, st, sq, options_.edge,
                                                        [&](int local) { return radiance(sol, cell, true, local); });
                    const Colour read = nu * rec;
                    out.field = out.field + it.weight * (options_.reconstruct ? read : one);
                    out.delta = out.delta + it.weight * (read - one);
                    out.span = out.span + channel_abs(it.weight) * (nu * dev);
                    continue;
                }
            }
            own_unknowns = true;
            out.field = out.field + it.weight * value;
            weights = weights + channel_abs(it.weight);
            lo = {std::min(lo.x, value.x), std::min(lo.y, value.y), std::min(lo.z, value.z)};
            hi = channel_max(hi, value);
        }
        if (own_unknowns) {
            out.span = out.span + weights * (0.5 * (hi - lo));
        }
        return out;
    }

    // A camera line that meets the faces of a cell with no ray part (or that gives the field
    // only): the radiance of the out-entry that holds the point and the direction back toward
    // the camera, through the reconstruction; `scale` is the line's share and weight.
    Colour Reader::face_read(int cell, int face, Vec2 st, Vec3 w_out, Colour scale, LookupTally* tally) const {
        return face_value(*in_.solution, cell, face, st, w_out, scale, tally);
    }

    Colour Reader::face_value(const FieldSolution& sol, int cell, int face, Vec2 st, Vec3 w_out, Colour scale,
                              LookupTally* tally) const {
        const std::size_t c = static_cast<std::size_t>(cell);
        const int local = locators_[c]->find(face, st, w_out);
        if (local < 0) {
            return {};
        }
        const CellEntries& en = in_.scene->cell_entries[c];
        const Colour one = radiance(sol, cell, false, local);
        std::vector<Reconstruction::Term> terms;
        recon_[c]->weights(false, en.out_ref[static_cast<std::size_t>(local)].piece, st,
                           recon_[c]->square_point(face, w_out), &terms);
        if (terms.empty()) {
            return scale * one;
        }
        Colour dev{};
        for (const Reconstruction::Term& t : terms) {
            dev = channel_max(dev, channel_abs(radiance(sol, cell, false, t.local) - one));
        }
        const Colour rec = recon_[c]->value(false, en.out_ref[static_cast<std::size_t>(local)].piece, st,
                                            recon_[c]->square_point(face, w_out), options_.edge,
                                            [&](int l) { return radiance(sol, cell, false, l); });
        if (tally != nullptr) {
            tally->delta = tally->delta + scale * (rec - one);
            tally->span = tally->span + scale * dev;
        }
        return scale * (options_.reconstruct ? rec : one);
    }

}  // namespace bolt
