#include "gaps.hpp"

namespace bolt::detail::tables {

    namespace {

        // x + expm1(-x) = x^2/2 - x^3/6 + ...: the flights that start and collide in one box.
        Real series(Real x) {
            return x < 0.1 ? x * x * (0.5 - x * (1.0 / 6.0 - x * (1.0 / 24.0 - x / 120.0))) : x + std::expm1(-x);
        }

        // The mean of the free flight that starts and collides in one box of chord T, as a
        // share of T, x = sigma T: the place of the source end (T less it from the box's far
        // side) and of the destination end (from its near side) of the pair the box makes
        // with itself, whose density along the chord is sigma (1 - e^{-sigma u}) in the
        // distance u to the far (near) side: (x^2 / 2 - 1 + e^{-x} (1 + x)) / (x (x - 1 + e^{-x})),
        // 2/3 for a thin box (series), 1/2 for a thick one.
        Real self_fraction(Real x) {
            if (x < 0.1) {
                const Real top = 1.0 / 3.0 - x * (1.0 / 8.0 - x * (1.0 / 30.0 - x * (1.0 / 144.0 - x / 840.0)));
                const Real bottom = 0.5 - x * (1.0 / 6.0 - x * (1.0 / 24.0 - x * (1.0 / 120.0 - x / 720.0)));
                return Real(top / bottom);
            }
            const Real decay = std::exp(-x);
            return Real((0.5 * x * x - 1.0 + decay * (1.0 + x)) / (x * (x - 1.0 + decay)));
        }

    }  // namespace

    void Gaps::add(Collector& c, const End& a, const End& b, Real w, const Ends& ends) const {
        if (a.kind == Kind::SINK && b.kind == Kind::SINK) {
            return;
        }
        c.segments += 1;
        const Moment ma = ends.a_real ? places_.source_moment(a, ends.pa, ends.d, w) : Moment{};
        const Moment mb = ends.b_real ? places_.reverse_moment(b, ends.pb, ends.d, w) : Moment{};
        if (b.kind == Kind::SINK) {
            c.sinks.push_back({source_of(cell_, a), w, ma, c.gap});
            return;
        }
        if (a.kind == Kind::SINK) {
            c.sinks.push_back({reverse_source(cell_, b), w, mb, c.gap});
            return;
        }
        c.triples.push_back({source_of(cell_, a), destination_of(cell_, b), w, ma, c.gap});
        const int destination_back =
            a.kind == Kind::IN ? cell_.nA + cell_.reverse_out(a.index) : cell_.patches.arriving_of(a.index);
        c.triples.push_back({reverse_source(cell_, b), destination_back, w, mb, c.gap});
    }

    void Gaps::add_flights(Collector& c, const End& a, const End& b, Real w, Vec3 o, Vec3 d, Real length,
                           std::vector<PatchSet::BoxPiece>* crossed, bool in_solid) const {
        crossed->clear();
        const Ends whole{o, o + length * d, d, true, true};
        if (in_solid || !(sigma_ > 0.0) || !(length > 0.0)) {
            add(c, a, b, w, whole);
            return;
        }
        add(c, a, b, w * std::exp(-sigma_ * length), whole);
        cell_.patches.segment_boxes(o, d, length, crossed);
        const std::vector<PatchSet::BoxPiece>& boxes = *crossed;
        std::vector<End> leave(boxes.size()), arrive(boxes.size());
        for (std::size_t i = 0; i < boxes.size(); ++i) {
            if (boxes[i].box >= 0) {
                const int l = cell_.patches.leaving_state(boxes[i].box, d);
                const int r = cell_.patches.arriving_state(boxes[i].box, -1.0 * d);
                leave[i] = {Kind::LEAVE, l};
                arrive[i] = {Kind::ARRIVE, r};
            }
        }
        const auto e = [&](Real x) { return std::exp(-sigma_ * x); };
        // The mean depth, from the start of a stretch, of a collision whose free flight has
        // the density sigma e^(-sigma s) on [s1, s2]: the place of a box's end of a segment
        // from (or to) a surface, exact for that density.
        const auto mean_depth = [&](Real s1, Real s2) {
            const Real m = e(s1) - e(s2);
            return m > 0.0 ? Real((s1 * e(s1) - s2 * e(s2) + m / sigma_) / m) : Real(0.5 * (s1 + s2));
        };
        // The pair measure of the box i and a later box j along the line factorises,
        // sigma e^{sigma x} dx sigma e^{-sigma y} dy, so the place of each end is the mean of
        // its own factor: the source end in [t1, t2] at t2 less the mean depth of a collision
        // from t2 backwards, the destination end in [t3, t4] at t3 plus the mean depth from
        // t3 forwards (the same densities as a box's end of a segment from or to a surface,
        // with the box's own far or near side in the place of the surface). Exact for the
        // pair, so are the places of a box with itself (self_fraction).
        for (std::size_t i = 0; i < boxes.size(); ++i) {
            const Real t1 = boxes[i].t1, t2 = boxes[i].t2;
            add(c, a, arrive[i], w * (e(t1) - e(t2)), {o, o + mean_depth(t1, t2) * d, d, true, true});
            add(c, leave[i], b, w * (e(length - t2) - e(length - t1)),
                {o + (length - mean_depth(length - t2, length - t1)) * d, o + length * d, d, true, true});
            const Real chord = t2 - t1;
            const Real within = self_fraction(sigma_ * chord) * chord;
            add(c, leave[i], arrive[i], w * series(sigma_ * chord),
                {o + (t2 - within) * d, o + (t1 + within) * d, d, true, true});
            for (std::size_t j = i + 1; j < boxes.size(); ++j) {
                const Real t3 = boxes[j].t1, t4 = boxes[j].t2;
                add(c, leave[i], arrive[j], w * (e(t3 - t2) - e(t4 - t2) - e(t3 - t1) + e(t4 - t1)),
                    {o + (t2 - mean_depth(0.0, t2 - t1)) * d, o + (t3 + mean_depth(0.0, t4 - t3)) * d, d, true, true});
            }
        }
    }

    Real Gaps::collided_share(const std::vector<PatchSet::BoxPiece>& boxes, Real length, bool forward) const {
        Real share = 0.0;
        for (const PatchSet::BoxPiece& bp : boxes) {
            if (bp.box < 0) {
                continue;
            }
            share += forward ? std::exp(-sigma_ * (length - bp.t2)) - std::exp(-sigma_ * (length - bp.t1))
                             : std::exp(-sigma_ * bp.t1) - std::exp(-sigma_ * bp.t2);
        }
        return share;
    }

}  // namespace bolt::detail::tables
