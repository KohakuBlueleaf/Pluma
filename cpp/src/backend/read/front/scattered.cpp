#include "bolt/backend/read/front/scattered.hpp"

#include <algorithm>
#include <cmath>
#include <mutex>
#include <string>

#include "../spatial/charts.hpp"
#include "bolt/backend/read/reader.hpp"

namespace bolt::front {

    namespace {

        bool is_light(Colour c) {
            return c.x >= 0 && c.y >= 0 && c.z >= 0 && std::isfinite(c.x + c.y + c.z);
        }

    }  // namespace

    // C of a cell on the direction nodes of its charts, made at the first question.
    struct Scattered::Projection {
        std::once_flag once;
        DirectionalProjection made;
    };

    Scattered::Scattered(const Carrier& cells, const Complement& complement)
        : cells_(cells), complement_(complement), sets_(complement.cells.size()),
          projections_(complement.cells.size()) {
        std::vector<SurfaceCharts::OfCell> light(complement.cells.size());
        for (std::size_t c = 0; c < complement.cells.size(); ++c) {
            const Complement::Cell& of = complement.cells[c];
            if (!of.given) {
                continue;
            }
            const UnifiedCell& cell = cells.cell(static_cast<int>(c));
            const std::vector<std::string> names = cell.callbacks.product_names();
            const auto set_of = [&names](const char* name) {
                const auto found = std::find(names.begin(), names.end(), name);
                return found == names.end() ? -1 : static_cast<int>(found - names.begin());
            };
            sets_[c] = {set_of(ARRIVAL_FIELD), set_of("slopes"), set_of("leaving_landed")};
            light[c] = {&of.arriving, &of.slopes, nullptr, &of.open};
            if (!of.leaving.empty() && cell.abilities.has(Ability::SURFACE_CUBATURE) &&
                cell.abilities.surface_cubature && cell.abilities.project_directions) {
                projections_[c] = std::make_unique<Projection>();
            }
        }
        charts_ = std::make_unique<const SurfaceCharts>(cells, light);
    }

    Scattered::~Scattered() = default;

    std::vector<KeptChart> Scattered::kept_charts() const {
        return charts_->kept();
    }

    bool Scattered::takes_questions(int cell) const {
        return static_cast<std::size_t>(cell) < projections_.size() && projections_[static_cast<std::size_t>(cell)];
    }

    bool Scattered::answer(const Question& question, Colour* light, ReadStats& stats, bool* unfaced) const {
        if (!takes_questions(question.cell)) {
            return false;
        }
        const auto c = static_cast<std::size_t>(question.cell);
        Projection& of = *projections_[c];
        ProjectedRead value;
        // What making it took is counted for the question that made it.
        std::call_once(of.once, [&] {
            const Complement::Cell& from = complement_.cells[c];
            of.made = cells_.cell(question.cell).abilities.project_directions(from.arriving, from.leaving, from.open);
            value.products += static_cast<long>(of.made.products);
        });
        const bool known = of.made.query(question.chart, question.point, question.away, question.law, value);
        stats.projection_mac += value.products;
        stats.projection_response += value.response_terms;
        stats.row_entries += value.products + value.response_terms;
        stats.projection_unfaced += value.unfaced ? 1 : 0;
        if (unfaced != nullptr) {
            *unfaced = value.unfaced;
        }
        *light = question.carried * (value.arriving + value.leaving);
        if (!known || !is_light(*light)) {
            return false;
        }
        ++stats.projected;
        return true;
    }

    bool Scattered::at(const Record& record, const ScatteredRead& read, Colour* light, int* entries,
                       ReadStats& stats) const {
        *entries = 0;
        if (read.chart >= 0) {
            const std::span<const WideTerm> law(record.terms.data() + read.first_term,
                                                static_cast<std::size_t>(read.term_count));
            bool unfaced = false;
            if (answer({read.cell, read.chart, read.point, read.away, read.carried, law}, light, stats, &unfaced)) {
                return true;
            }
            if (unfaced) {
                return false;
            }
        }
        const std::span<const Weight> row(record.weights.data() + read.first, static_cast<std::size_t>(read.count));
        *entries = read.count;
        return this->read(read.cell, row, read.at, read.squares, light, stats);
    }

    bool Scattered::read(int cell, std::span<const Weight> row, Vec3 point, bool squares, Colour* light,
                         ReadStats& stats) const {
        const auto c = static_cast<std::size_t>(cell);
        if (row.empty() || c >= sets_.size() || !complement_.cells[c].given) {
            return false;
        }
        if (squares) {
            return read_squares(cell, row, light) && is_light(*light);
        }
        const auto names = [](const Unknown& u, int set) {
            return u.set.kind == SetKind::PRODUCT && u.set.index == set && u.index >= 0;
        };
        const Unknown first = row.front().unknown();
        if (!names(first, sets_[c].arriving)) {
            return false;
        }
        for (const Weight& w : row.subspan(1)) {
            const Unknown u = w.unknown();
            if (!names(u, sets_[c].slopes) || u.index / 2 != first.index) {
                return false;
            }
        }
        Colour irradiance{};
        const SurfaceCharts::Answer answer = charts_->value(cell, first.index, point, &irradiance, stats);
        if (answer == SurfaceCharts::Answer::NO_CHART) {
            return false;
        }
        const bool given = answer == SurfaceCharts::Answer::GIVEN;
        ++stats.spatial_queries;
        ++(given ? stats.spatial_field : stats.spatial_rejected);
        if (!given) {
            return false;
        }
        *light = row.front().weight * irradiance;
        return is_light(*light);
    }

    bool Scattered::read_squares(int cell, std::span<const Weight> row, Colour* light) const {
        const auto c = static_cast<std::size_t>(cell);
        const Complement::Cell& of = complement_.cells[c];
        Colour sum{};
        bool arrives = false, leaves = false;
        for (const Weight& w : row) {
            const Unknown u = w.unknown();
            const auto k = static_cast<std::size_t>(u.index);
            if (u.set.kind != SetKind::PRODUCT || u.index < 0) {
                return false;
            }
            if (u.set.index == sets_[c].arriving && k < of.arriving.size() && !of.is_open(k)) {
                sum = sum + w.weight * of.arriving[k];
                arrives = true;
            } else if (u.set.index == sets_[c].landed && k < of.leaving.size()) {
                sum = sum + w.weight * of.leaving[k];
                leaves = true;
            } else {
                return false;
            }
        }
        *light = sum;
        return arrives && leaves;
    }

}  // namespace bolt::front
