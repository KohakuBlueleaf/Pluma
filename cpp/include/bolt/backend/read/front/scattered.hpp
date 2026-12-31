// The reading of C, the light with a broad event behind it, at an event of a camera line (docs/read_halves.md): by the
// question the cell puts for a side of direction squares, joined over the nodes of its charts, or by the event's row.
// It reads front::Complement and asks no line; of the cells it takes their charts, made at the first question.
#pragma once

#include <array>
#include <memory>
#include <span>
#include <vector>

#include "bolt/backend/carry/carrier.hpp"
#include "bolt/backend/read/front/complement.hpp"
#include "bolt/backend/read/front/record.hpp"
#include "bolt/backend/read/stats.hpp"
#include "bolt/unified/ray_part.hpp"

namespace bolt {
    class SurfaceCharts;

    // The fit of the light over the nodes of a chart, as it was read: the lattice's first node and its size, and by
    // node its polynomial in the offset from `origin` in units of the spacing.
    struct KeptChart {
        struct Node {
            Real mass = 0;
            std::array<Real, 3> centre{}, mean{}, limit{};
            std::array<std::array<Real, 3>, 3> gradient{};
        };
        int cell = -1, id = -1;
        Real pitch = 0;
        Vec3 origin{};
        SurfaceMetric metric;
        std::array<int, 3> low{}, size{};
        std::vector<Node> nodes;
        std::vector<int> states;  // the arriving states it holds
    };
}  // namespace bolt

namespace bolt::front {

    class Scattered {
    public:
        // Both must outlive it.
        Scattered(const Carrier& cells, const Complement& complement);
        ~Scattered();

        // What a cell asks of a side of squares (Receiver::project): the light that leaves the chart at a point along
        // `away`, of what lines laid there and of what arrives by the wide law, for a line of weight `carried`. The
        // point and the directions are in the cell's frame.
        struct Question {
            int cell = -1, chart = -1;
            Vec3 point{}, away{};
            Colour carried{};
            std::span<const WideTerm> law;
        };
        // Whether questions of the cell have an answer at all.
        bool takes_questions(int cell) const;
        // False: nothing about the point knows a direction that is asked for, and the event is read by its row; or
        // (`unfaced`) no patch about it faces one, and the row does not know it either.
        bool answer(const Question& question, Colour* light, ReadStats& stats, bool* unfaced = nullptr) const;

        // The row an event wrote, at its point in the cell. False: it names an open state, or an unknown that C has no
        // value of. `squares`: the side is held by direction squares (Answer::flight_directional_row), and each patch
        // the row names is read by itself; else the row is an arriving state and its slopes, read on the state's chart.
        bool read(int cell, std::span<const Weight> row, Vec3 point, bool squares, Colour* light,
                  ReadStats& stats) const;

        // What a record keeps to read at an event: by the question, else by the row. `entries`: how many weights of the
        // row were read.
        bool at(const Record& record, const ScatteredRead& read, Colour* light, int* entries, ReadStats& stats) const;
        // The charts that were read.
        std::vector<KeptChart> kept_charts() const;

    private:
        struct Projection;
        // The sets of a cell's products that a row on C names, -1: it has none.
        struct Sets {
            int arriving = -1, slopes = -1, landed = -1;
        };
        bool read_squares(int cell, std::span<const Weight> row, Colour* light) const;

        const Carrier& cells_;
        const Complement& complement_;
        std::vector<Sets> sets_;
        std::unique_ptr<const SurfaceCharts> charts_;
        std::vector<std::unique_ptr<Projection>> projections_;  // null: the cell takes no questions
    };

}  // namespace bolt::front
