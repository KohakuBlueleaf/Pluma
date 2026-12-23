// The chain of rooms as numbers (docs/gaze.md 4, 6, 7 on a scene where every entry of a face holds the same
// light). N panes stand one behind the other in a tube with perfect mirrors at its sides, or in contact: what
// leaves a side of a pane arrives whole on the facing side of the next one, so each side is one unknown and
// the document's rules are a few sums a pane. Written from the document, for one colour channel at a time
// where the light is linear and with the largest channel where a price decides. Header only.
//
// Pane k (0 nearest the camera) reflects r, lets through t and emits e_k on both sides. With X the radiance
// that arrives and Y the radiance that leaves, f the side to the camera and b the side away from it:
//     Yf_k = e_k + r Xf_k + t Xb_k        Yb_k = e_k + r Xb_k + t Xf_k        Xb_k = Yf_(k+1)   Xf_k = Yb_(k-1)
// and nothing arrives at the back of the last; on the front of the first arrives `before`, a sky's light or none. All B
// beams of the camera fall on pane 0, whose front they read as Yf_0. The demand, times the measure, of an arriving
// side: at the start B r on Xf_0 and B t on Xb_0. A side that is asked hands its demand to the side it sees; a pane in
// the solve turns the demand D on its Yf into r D on Xf and t D on Xb. A side is asked when the largest channel of all
// the demand it has received is over the price; a pane joins when the largest channel of (r + t) D is, D what its front
// has received (nothing else of it can receive any before). Both only ever grow, so the end does not depend on the
// order. A side that is not asked, and a side whose neighbour is not in the solve, has the neighbour's emission alone.
// From an asked side the neighbour is seen whole, by the mirrors too; a side that is not asked reaches it in a straight
// line only, which is the share `straight` of its view (1 in contact). Then the light is no longer even over a side,
// but its mean still follows the same sums.
#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

#include "bolt/core/colour.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"

namespace bolt::truth {

    struct ChainPane {
        Colour reflect{}, transmit{}, emit{};
    };

    struct ChainAnswer {
        // The panes in the solve (the first `joined`), and by pane whether its two arriving sides are asked.
        int joined = 0;
        std::vector<char> front_asked, back_asked;
        // By pane the largest channel of (r + t) times the demand its front has received: a pane not in the solve is
        // left out by any price from this on.
        std::vector<Real> demand;
        // By pane, the largest channel of all the demand each of its two arriving sides has received: what decides
        // whether it is asked.
        std::vector<Real> front_demand, back_demand;
        // The radiance that leaves each pane's front and back.
        std::vector<Colour> front, back;
    };

    inline Real largest_channel(Colour c) {
        return std::max({c.x, c.y, c.z});
    }

    // The mean view share of one square of side w from another that faces it at the distance d (Howell's C-11).
    inline Real facing_squares(Real w, Real d) {
        const Real x = w / d, q = std::sqrt(1.0 + x * x);
        return 2.0 / (PI * x * x) *
               (std::log(q * q / std::sqrt(1.0 + 2.0 * x * x)) + 2.0 * x * q * std::atan(x / q) -
                2.0 * x * std::atan(x));
    }

    // The mean light of the panes of the region `asked`.
    inline void chain_light(const std::vector<ChainPane>& panes, Real straight, const ChainAnswer& asked, Colour before,
                            ChainAnswer* out) {
        const std::size_t n = panes.size();
        out->front.assign(n, Colour{});
        out->back.assign(n, Colour{});
        for (Real change = 1.0; change > numerics().solve_stop;) {
            change = 0.0;
            const std::vector<Colour> front = out->front, back = out->back;
            for (std::size_t k = 0; k < static_cast<std::size_t>(asked.joined); ++k) {
                Colour xf = k == 0 ? before : Colour{}, xb{};
                if (k > 0) {
                    xf = asked.front_asked[k] ? back[k - 1] : straight * panes[k - 1].emit;
                }
                if (k + 1 < n) {
                    const bool joined = static_cast<int>(k + 1) < asked.joined;
                    xb = !asked.back_asked[k] ? straight * panes[k + 1].emit
                         : joined             ? front[k + 1]
                                              : panes[k + 1].emit;
                }
                const ChainPane& p = panes[k];
                out->front[k] = p.emit + p.reflect * xf + p.transmit * xb;
                out->back[k] = p.emit + p.reflect * xb + p.transmit * xf;
                change = std::max(
                    {change, largest_channel(out->front[k] - front[k]), largest_channel(out->back[k] - back[k])});
            }
        }
    }

    // The panes in the solve and the light, for `beams` beams on pane 0 at the price given.
    inline ChainAnswer chain_answer(const std::vector<ChainPane>& panes, Real straight, Real beams, Real price,
                                    Colour before = {}) {
        const std::size_t n = panes.size();
        ChainAnswer a;
        a.front_asked.assign(n, 0);
        a.back_asked.assign(n, 0);
        a.joined = 1;
        for (bool grown = true; grown;) {
            grown = false;
            // The demand of the region as it stands: on Yf and Yb, by the sums above until they settle.
            std::vector<Colour> yf(n), yb(n), xf(n), xb(n);
            for (Real change = 1.0; change > numerics().solve_stop * beams;) {
                change = 0.0;
                for (std::size_t k = 0; k < n; ++k) {
                    const Colour f = k > 0 && a.back_asked[k - 1] ? xb[k - 1] : Colour{};
                    const Colour b = k + 1 < n && a.front_asked[k + 1] ? xf[k + 1] : Colour{};
                    change = std::max({change, largest_channel(f - yf[k]), largest_channel(b - yb[k])});
                    yf[k] = f;
                    yb[k] = b;
                    if (static_cast<int>(k) >= a.joined) {
                        continue;
                    }
                    const Colour seen = k == 0 ? yf[k] + Colour{beams, beams, beams} : yf[k];
                    xf[k] = panes[k].reflect * seen + panes[k].transmit * yb[k];
                    xb[k] = panes[k].reflect * yb[k] + panes[k].transmit * seen;
                }
            }
            a.demand.assign(n, 0.0);
            a.front_demand.assign(n, 0.0);
            a.back_demand.assign(n, 0.0);
            for (std::size_t k = 0; k < n; ++k) {
                a.demand[k] = largest_channel((panes[k].reflect + panes[k].transmit) * yf[k]);
                a.front_demand[k] = largest_channel(xf[k]);
                a.back_demand[k] = largest_channel(xb[k]);
                if (static_cast<int>(k) < a.joined) {
                    if (!a.front_asked[k] && largest_channel(xf[k]) > price) {
                        a.front_asked[k] = 1;
                        grown = true;
                    }
                    if (!a.back_asked[k] && largest_channel(xb[k]) > price) {
                        a.back_asked[k] = 1;
                        grown = true;
                    }
                } else if (static_cast<int>(k) == a.joined && a.demand[k] > price) {
                    a.joined += 1;
                    grown = true;
                }
            }
        }
        chain_light(panes, straight, a, before, &a);
        return a;
    }

}  // namespace bolt::truth
