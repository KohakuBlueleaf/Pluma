#include "bolt/backend/read/front/light.hpp"

#include "bolt/backend/read/entry_light.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "../line_keys.hpp"

namespace bolt::front {

    using line_keys::largest;

    namespace {

        Colour absolute(Colour c) {
            return {std::fabs(c.x), std::fabs(c.y), std::fabs(c.z)};
        }

        Colour larger(Colour a, Colour b) {
            return {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)};
        }

        void bump(std::vector<long>& by_cell, int cell, std::size_t cells) {
            by_cell.resize(cells, 0);
            ++by_cell[static_cast<std::size_t>(cell)];
        }

    }  // namespace

    Light::Light(const Carrier& cells, const LightInputs& inputs, const ReadOptions& options)
        : in_(inputs), scene_(*inputs.scene), reconstruct_(options.reconstruct), edge_(options.edge),
          cells_(static_cast<std::size_t>(cells.count())) {
        if (in_.unfound != nullptr &&
            (in_.unfound->field.products.size() != cells_.size() ||
             in_.unfound->field.u.size() != in_.unfound->field.xu.size() ||
             in_.unfound->field.u.size() != static_cast<std::size_t>(scene_.numbering.unknown_count))) {
            throw std::invalid_argument("front: the light no line can find is given in the form of the solution");
        }
        for (std::size_t c = 0; c < cells_.size(); ++c) {
            const UnifiedCell& from = cells.cell(static_cast<int>(c));
            Cell& cell = cells_[c];
            const auto products_of = [&](const FieldSolution& field) {
                std::vector<Product> out;
                for (const std::string& name : from.callbacks.product_names()) {
                    const auto found = field.products[c].find(name);
                    out.push_back({found == field.products[c].end() ? nullptr : &found->second, name == ARRIVAL_FIELD});
                }
                return out;
            };
            if (held(static_cast<int>(c)) != ReadInputs::NOT_KNOWN) {
                cell.products = products_of(*in_.solution);
                if (in_.unfound != nullptr) {
                    cell.unfound = products_of(in_.unfound->field);
                }
            }
            if (held(static_cast<int>(c)) == ReadInputs::PARTLY_KNOWN) {
                cell.open = products_of(*in_.unanswered);
            }
            if (from.geometry.has_region()) {
                cell.geometry = from.geometry;
                cell.locator = std::make_unique<EntryLocator>(cell.geometry, scene_.cell_entries[c]);
            }
        }
    }

    const Reconstruction& Light::reconstruction(std::size_t c) const {
        const Cell& cell = cells_[c];
        std::call_once(cell.once, [&] {
            auto made = std::make_unique<Reconstruction>(cell.geometry, scene_.cell_entries[c]);
            made->join_lit(*in_.solution, scene_.numbering, c);
            cell.built = std::move(made);
        });
        return *cell.built;
    }

    Colour Light::radiance(const FieldSolution& field, std::size_t cell, bool in, int local) const {
        const auto l = static_cast<std::size_t>(local);
        const CellEntries& e = scene_.cell_entries[cell];
        return (1.0 / (in ? e.in_measure[l] : e.out_measure[l])) *
               (in ? in_light(field, scene_.numbering, cell, local) : out_light(field, scene_.numbering, cell, local));
    }

    LineAnswer Light::read(const Record& record, std::size_t line, const Control* control, ReadStats& stats) const {
        LineAnswer out;
        LookupTally& tally = out.tally;
        tally.random = record.lines[line].random;
        out.repetition = record.lines[line].repetition;
        out.path = record.lines[line].walked ? LineAnswer::WALKED : 0;
        const std::int32_t begin = record.lines[line].first_run, end = record.runs_end(line);
        std::vector<Real> shares(static_cast<std::size_t>(end - begin));
        for (std::int32_t r = begin; r < end;) {
            const Run& run = record.runs[static_cast<std::size_t>(r)];
            Real& share = shares[static_cast<std::size_t>(r - begin)];
            share = (run.from < 0 ? Real(1) : shares[static_cast<std::size_t>(run.from - begin)]) / run.divisor;
            Colour sum{};
            bool controlled = control != nullptr, stopped = false;
            const std::uint32_t last = record.steps_end(static_cast<std::size_t>(r));
            for (std::uint32_t s = run.first_step; s < last && !stopped; ++s) {
                const Step& step = record.steps[s];
                if (step.kind != Step::Kind::CROSSING) {
                    sum = sum + take(record, step, share, out, stats);
                    continue;
                }
                if (!controlled) {
                    continue;
                }
                const Control::Verdict v = control->at(record.crossings[step.at], stats);
                if (!v.tested) {
                    continue;
                }
                controlled = false;
                const Colour base = share * v.stands_for;
                if (v.goes_on) {
                    sum = sum + (1 - Real(1) / v.probability) * base;
                    share /= v.probability;
                } else {
                    sum = sum + base;
                    stopped = true;
                }
            }
            out.value = out.value + sum;
            r = stopped ? run.after : r + 1;
        }
        return out;
    }

    Colour Light::of_row(const Record& record, const Row& of, ReadStats& stats) const {
        return row(record, of, *in_.solution, cells_[static_cast<std::size_t>(of.cell)].products, stats).field;
    }

    Colour Light::take(const Record& record, const Step& step, Real share, LineAnswer& out, ReadStats& stats) const {
        LookupTally& tally = out.tally;
        Colour sum{};
        switch (step.kind) {
            case Step::Kind::LIGHT: {
                const Colour part = share * record.light[step.at];
                sum = sum + part;
                if (step.part == Part::VALUE) {
                    tally.value = tally.value + part;
                } else if (step.part == Part::CARRIED) {
                    tally.carried = tally.carried + part;
                }
                break;
            }
            case Step::Kind::ROW: {
                const Row& row_step = record.rows[step.at];
                const Cell& cell = cells_[static_cast<std::size_t>(row_step.cell)];
                const char held_there = held(row_step.cell);
                if (held_there == ReadInputs::NOT_KNOWN) {
                    throw std::invalid_argument(
                        "front: a row was asked of a cell whose light the solution does not hold");
                }
                if (row_step.kind == Row::Kind::ARRIVALS) {
                    if (in_.unfound == nullptr) {
                        throw std::invalid_argument("front: a row was kept for light that is not given");
                    }
                    Colour arrived{};
                    for (std::size_t k = row_step.first; k < row_step.first + static_cast<std::size_t>(row_step.count);
                         ++k) {
                        const front::Weight& w = record.weights[k];
                        arrived = arrived + w.weight * in_.unfound->strength[static_cast<std::size_t>(w.index)];
                    }
                    sum = sum + share * arrived;
                    ++stats.unfound_rows;
                    stats.row_entries += row_step.count;
                    break;
                }
                if (row_step.kind == Row::Kind::UNFOUND) {
                    if (in_.unfound == nullptr) {
                        throw std::invalid_argument("front: a row was kept for light that is not given");
                    }
                    // A product that is not there holds none of this light: nothing is missing.
                    ReadStats apart;
                    const RowValue v = row(record, row_step, in_.unfound->field, cell.unfound, apart);
                    sum = sum + share * v.field;
                    tally.delta = tally.delta + share * v.delta;
                    tally.span = tally.span + share * v.span;
                    ++stats.unfound_rows;
                    stats.row_entries += row_step.count;
                    break;
                }
                if (held_there == ReadInputs::PARTLY_KNOWN) {
                    // What nothing asked for of the row: its weight, by the same row.
                    ReadStats apart;
                    const Colour open = row(record, row_step, *in_.unanswered, cell.open, apart).field;
                    stats.unknown_events += largest(open) > 0.0 ? 1 : 0;
                    tally.unknown = tally.unknown + share * open;
                }
                const RowValue v = row(record, row_step, *in_.solution, cell.products, stats);
                sum = sum + share * v.field;
                if (row_step.kind == Row::Kind::SEGMENT) {
                    ++stats.segment_rows;
                    break;
                }
                tally.row_sum = tally.row_sum + share * v.arrival_weight;
                tally.delta = tally.delta + share * v.delta;
                tally.span = tally.span + share * v.span;
                ++stats.lookup_events;
                stats.row_entries += row_step.count;
                bump(stats.lookup_by_cell, row_step.cell, cells_.size());
                out.path |= LineAnswer::LOOKUP;
                break;
            }
            case Step::Kind::FACE: {
                const Face& at = record.faces[step.at];
                Colour value{};
                if (face(at, *in_.solution, share * at.weight, &value, &tally)) {
                    Colour open{};
                    if (held(at.cell) == ReadInputs::PARTLY_KNOWN &&
                        face(at, *in_.unanswered, share * at.weight, &open, nullptr)) {
                        tally.unknown = tally.unknown + open;
                    }
                    sum = sum + value;
                    bump(stats.face_by_cell, at.cell, cells_.size());
                    ++stats.table_reads;
                    out.path |= LineAnswer::FACES;
                } else {
                    ++stats.face_unheld;
                }
                break;
            }
            case Step::Kind::UNKNOWN:
                ++stats.unknown_events;
                tally.unknown = tally.unknown + share * record.unknown[step.at];
                break;
            case Step::Kind::CROSSING:
            case Step::Kind::SCATTERED:
                throw std::invalid_argument("front: a step of a record that is not read by itself");
        }
        return sum;
    }

    // A product or a private unknown: its weight times the value the cell wrote (the cell reconstructs across its own
    // unknowns itself). An out-entry: its flux. An in-entry: the flux of xu, through the reconstruction around the
    // line that stands for it. `delta` and `span` are the first-order sizes of the representation (LookupPicture).
    Light::RowValue Light::row(const Record& record, const Row& row, const FieldSolution& field,
                               const std::vector<Product>& products, ReadStats& stats) const {
        const auto c = static_cast<std::size_t>(row.cell);
        RowValue out;
        const EntryNumbering& num = scene_.numbering;
        const CellEntries& entries = scene_.cell_entries[c];
        const Real inf = std::numeric_limits<Real>::infinity();
        Colour lo{inf, inf, inf}, hi{-inf, -inf, -inf}, weights{};
        bool own_unknowns = false;
        std::vector<Reconstruction::Term> terms;
        for (std::size_t k = row.first; k < row.first + static_cast<std::size_t>(row.count); ++k) {
            const Colour weight = record.weights[k].weight;
            const Unknown u = record.weights[k].unknown();
            const auto index = static_cast<std::size_t>(u.index), set = static_cast<std::size_t>(u.set.index);
            Colour value;
            switch (u.set.kind) {
                case SetKind::PRODUCT: {
                    const Product& product = products[set];
                    if (product.values == nullptr) {
                        ++stats.row_item_missing;
                        continue;
                    }
                    value = (*product.values)[index];
                    if (product.arrival) {
                        out.arrival_weight = out.arrival_weight + weight;
                    }
                    break;
                }
                case SetKind::PRIVATE:
                    value = held_light(field, num, c, u.set.index, u.index);
                    break;
                case SetKind::OUT:
                    out.field = out.field + weight * out_light(field, num, c, u.index);
                    continue;
                case SetKind::IN: {
                    const Colour one = in_light(field, num, c, u.index);
                    const Real nu = entries.in_measure[index];
                    const int piece = entries.in_ref[index].piece;
                    Vec2 st, square;
                    const Reconstruction& around = reconstruction(c);
                    around.reading_line(u.index, row.point, &st, &square);
                    around.weights(true, piece, st, square, &terms);
                    if (terms.empty()) {
                        out.field = out.field + weight * one;
                        continue;
                    }
                    const auto at = [&](int local) { return radiance(field, c, true, local); };
                    const Colour own = (1.0 / nu) * one;
                    Colour range{};
                    for (const Reconstruction::Term& t : terms) {
                        range = larger(range, absolute(at(t.local) - own));
                    }
                    const Colour read = nu * around.value(true, piece, st, square, edge_, at);
                    out.field = out.field + weight * (reconstruct_ ? read : one);
                    out.delta = out.delta + weight * (read - one);
                    out.span = out.span + absolute(weight) * (nu * range);
                    continue;
                }
            }
            own_unknowns = true;
            out.field = out.field + weight * value;
            weights = weights + absolute(weight);
            lo = {std::min(lo.x, value.x), std::min(lo.y, value.y), std::min(lo.z, value.z)};
            hi = larger(hi, value);
        }
        if (own_unknowns) {
            out.span = out.span + weights * (0.5 * (hi - lo));
        }
        return out;
    }

    bool Light::face(const Face& f, const FieldSolution& field, Colour scale, Colour* value, LookupTally* tally) const {
        const auto c = static_cast<std::size_t>(f.cell);
        const Cell& cell = cells_[c];
        const int local = cell.locator->find(f.face, f.st, f.out);
        if (local < 0) {
            return false;
        }
        const auto at = [&](int l) { return radiance(field, c, false, l); };
        const int piece = scene_.cell_entries[c].out_ref[static_cast<std::size_t>(local)].piece;
        const Reconstruction& around = reconstruction(c);
        const Vec2 square = around.square_point(f.face, f.out);
        const Colour one = at(local);
        std::vector<Reconstruction::Term> terms;
        around.weights(false, piece, f.st, square, &terms);
        if (terms.empty()) {
            *value = scale * one;
            return true;
        }
        Colour range{};
        for (const Reconstruction::Term& t : terms) {
            range = larger(range, absolute(at(t.local) - one));
        }
        const Colour read = around.value(false, piece, f.st, square, edge_, at);
        if (tally != nullptr) {
            tally->delta = tally->delta + scale * (read - one);
            tally->span = tally->span + scale * range;
        }
        *value = scale * (reconstruct_ ? read : one);
        return true;
    }

}  // namespace bolt::front
