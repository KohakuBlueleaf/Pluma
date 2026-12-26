// The answers of a formula cell to a line: the base cell's, with the density of an event's response as a row.
#pragma once

#include <memory>
#include <utility>
#include <vector>

#include "../../law/formula_law.hpp"
#include "../formula_state.hpp"

namespace bolt::detail {

    // The ray part: the triangle kind's. The BRANCHES of an event's response (its lines whose
    // direction does not depend on the law's numbers) go on as lines; the part with a density
    // is written into the field and followed by no line: for light a row on the patch's
    // leaving unknowns, for radiance the reconstruction's row on `arrival_field`.
    class EventAnswers {
    public:
        EventAnswers(std::shared_ptr<const FormulaState> state, RayPart base);

        // The lines of the medium's collisions (9.5, the line form of the collided part), for a
        // walk by lines alone (`Line::rows` false; a walk that uses the rows is answered with no
        // draw above): a line that flies in the medium collides where its free flight, drawn for
        // the line's own key with the exact density sigma_t e^(-sigma_t t), ends before the line's
        // first meeting; the collision is then the line's event (a handle that holds the point
        // and the direction), with the one line the phase function draws (weight: the albedo). A
        // line that meets its surface or leaves first goes on with the weight it had (the
        // weights of a line drawn this way are in expectation the collided part and e^(-sigma_t
        // L) of (VOL)).
        Answer operator()(const Line& given, Receiver& row) const;

    private:
        // An event the patch `patch` holds, on `side` of the piece: `carried` is the weight of the line there.
        struct Event {
            const Piece& pc;
            int piece, side, patch;
            bool light;
            Colour carried;
        };
        using States = std::vector<std::pair<int, Real>>;

        Answer with_rows(const Line& line, Receiver& row) const;
        // The medium (9.5): along the line from its start to its end (the surface it meets,
        // the face it leaves by) the collided part is written in the field at once, as a row
        // on the boxes it crosses (the expectation of the collision: no draw, no walk), and
        // the surface's row at its end carries the weight e^(-sigma_t L) (the expectation of
        // the line's passage); the lines themselves are drawn by `answer` below.
        // Returns the part that passes.
        Real cross_medium(const Line& line, Answer& a, Receiver& row) const;
        // The entry piece that holds the event's point, for a piece lying in a face (-1: none).
        int entry_piece_of(const Line& line, const Answer& a, const Piece& pc) const;
        // The account of the real events (breport).
        void count_event(const Line& line, const Answer& a, const Piece& pc, int entry_piece) const;
        // On a uniform side: the light a line carries laid on the patches, or the arrival read.
        States laid_shares(const Line& line, const Answer& a, int p) const;
        void lay_light(const Line& line, const Answer& a, const Event& event, Colour rho, Receiver& row) const;
        void read_arrival(Answer& a, const Event& event, Colour rho, Receiver& row) const;
        // On a side of squares.
        void answer_by_scale(const Line& line, Answer& a, const Event& event, Receiver& row) const;
        void count_response(const Response& response, Colour carried) const;
        void add_density(const Answer& a, const Event& event, const Response& response, Receiver& row) const;
        void lay_density(const LawLine& d, int q, Colour weight, Receiver& row) const;

        std::shared_ptr<const FormulaState> state_;
        RayPart base_;
        Real sigma_medium_;
    };

}  // namespace bolt::detail
