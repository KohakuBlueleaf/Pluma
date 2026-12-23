#include "bolt/backend/read/front/flight_light.hpp"

#include <span>
#include <utility>
#include <vector>

namespace bolt::front {

    namespace {

        // How the lines that an event sent on are read: they hold the turned light alone and the event reads C, or
        // they are Ray's.
        enum class Lines { TURNED, RAY };

        struct RunState {
            Real share = 1;
            // Of the event at its end, for a run of the camera's; of itself, for a continued one.
            Lines lines = Lines::RAY;
        };

    }  // namespace

    FlightLight::FlightLight(const Carrier& cells, const LightInputs& inputs, const Scattered& scattered,
                             const ReadOptions& options)
        : scattered_(scattered), light_(cells, inputs, options),
          lattice_(static_cast<Real>(options.g) * static_cast<Real>(options.g)),
          cells_(static_cast<std::size_t>(cells.count())) {
    }

    bool FlightLight::scattered_at(const Record& record, const ScatteredRead& read, KeptLight* kept, Colour* light,
                                   LineAnswer& out, ReadStats& stats) const {
        if (read.again) {
            *light = kept->scattered;
            return kept->given;
        }
        bool given = false;
        int entries = 0;
        if (read.chart >= 0) {
            const std::span<const WideTerm> law(record.terms.data() + read.first_term,
                                                static_cast<std::size_t>(read.term_count));
            given = scattered_.answer({read.cell, read.chart, read.point, read.away, read.carried, law}, light, stats);
        }
        if (!given) {
            const std::span<const Weight> row(record.weights.data() + read.first, static_cast<std::size_t>(read.count));
            given = scattered_.read(read.cell, row, read.at, read.squares, light, stats);
            entries = read.count;
        }
        if (given) {
            ++stats.lookup_events;
            stats.row_entries += entries;
            stats.lookup_by_cell.resize(cells_, 0);
            ++stats.lookup_by_cell[static_cast<std::size_t>(read.cell)];
            out.path |= LineAnswer::LOOKUP;
        }
        if (kept != nullptr) {
            kept->given = given;
            kept->scattered = *light;
        }
        return given;
    }

    FlightAnswer FlightLight::read(const Record& record, std::size_t line, KeptLight* kept, ReadStats& stats) const {
        FlightAnswer out;
        LineAnswer& answer = out.line;
        const AskedLine& asked = record.lines[line];
        const FlightReceiver& receiver = record.receivers[line];
        answer.tally.random = asked.random;
        answer.repetition = asked.repetition;
        answer.path = asked.walked ? LineAnswer::WALKED : 0;
        const std::int32_t begin = asked.first_run, end = record.runs_end(line);
        std::vector<RunState> states(static_cast<std::size_t>(end - begin));
        // An event whose lines hold too little for the Ray rule, and for which C has no answer all the same.
        std::vector<std::pair<const ScatteredRead*, Real>> left;
        for (std::int32_t r = begin; r < end; ++r) {
            const Run& run = record.runs[static_cast<std::size_t>(r)];
            RunState& state = states[static_cast<std::size_t>(r - begin)];
            const RunState from = run.from < 0 ? RunState{} : states[static_cast<std::size_t>(run.from - begin)];
            state.share = from.share / run.divisor;
            const bool continued = (run.marks & Run::CONTINUED) != 0;
            const bool turned = continued && from.lines == Lines::TURNED;
            state.lines = turned ? Lines::TURNED : Lines::RAY;
            if (turned && (run.marks & Run::BEYOND) != 0) {
                continue;
            }
            Colour sum{};
            const std::uint32_t last = record.steps_end(static_cast<std::size_t>(r));
            for (std::uint32_t s = run.first_step; s < last; ++s) {
                const Step& step = record.steps[s];
                if (step.kind == Step::Kind::SCATTERED) {
                    const ScatteredRead& read = record.scattered[step.at];
                    Colour light{};
                    if (scattered_at(record, read, kept, &light, answer, stats)) {
                        ++(read.first_event ? stats.flight_hits : stats.flight_chain);
                        state.lines = Lines::TURNED;
                        sum = sum + state.share * light;
                        // The receiver stands at the line's first event; what a branch comes to is another place.
                        if (read.first_event && receiver.cell >= 0) {
                            out.receives = true;
                            out.field = state.share * light;
                        }
                    } else if (read.in_doubt) {
                        ++stats.flight_refused;
                    } else {
                        ++stats.flight_refused;
                        state.lines = Lines::TURNED;
                        left.push_back({&read, state.share});
                    }
                    if (read.unfound_again) {
                        sum = sum + state.share * kept->unfound;
                    }
                    continue;
                }
                if (turned && step.kind == Step::Kind::ROW) {
                    // The rows of the calibrating line are the second estimate of C, and no term of the light: what
                    // arrives where it ends has had a broad event when it comes to the camera's.
                    if ((run.marks & Run::OBSERVING) != 0) {
                        const Row& row = record.rows[step.at];
                        out.continuation =
                            out.continuation + (state.share * lattice_) * light_.of_row(record, row, stats);
                        if (row.kind == Row::Kind::SEGMENT) {
                            ++stats.segment_rows;
                        } else {
                            ++stats.lookup_events;
                            stats.row_entries += row.count;
                            stats.lookup_by_cell.resize(cells_, 0);
                            ++stats.lookup_by_cell[static_cast<std::size_t>(row.cell)];
                        }
                    }
                    continue;
                }
                const Colour light = light_.take(record, step, state.share, answer, stats);
                sum = sum + light;
                if (kept != nullptr && !continued && step.kind == Step::Kind::ROW) {
                    const Row::Kind kind = record.rows[step.at].kind;
                    if (kind == Row::Kind::UNFOUND || kind == Row::Kind::ARRIVALS) {
                        kept->unfound = kept->unfound + light;
                    }
                }
            }
            answer.value = answer.value + sum;
        }
        for (const auto& [read, share] : left) {
            if (read->first_event && receiver.cell >= 0) {
                // One line's estimate of the same light.
                ++stats.flight_by_line;
                answer.value = answer.value + out.continuation;
            } else {
                answer.tally.unknown = answer.tally.unknown + share * read->weight;
                ++stats.unknown_events;
            }
        }
        return out;
    }

}  // namespace bolt::front
