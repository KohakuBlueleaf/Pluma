// Check: the sums over directions with which an event reads its places (front/places/place_sums.hpp), on arrays, against the
// same sums one direction at a time: the light of some places of all directions and of some of a quarter of them, joined
// by weight, and its product with the event's answers. For counts of directions that the loops take whole and not.
// Arguments: none.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

#include "../../../src/backend/read/front/places/place_sums.hpp"
#include "bolt/core/keyed.hpp"

using namespace bolt;
using namespace bolt::front;

int main() {
    std::uint64_t drawn = 0;
    const auto number = [&] { return keyed_uniform(11, 0, 0, ++drawn); };
    const auto colour = [&] { return Colour{number(), number(), number()}; };
    Real worst = 0;
    for (const std::size_t quarter : {1, 9, 36, 64, 67}) {
        const std::size_t count = 4 * quarter;
        LightArrays joined(count);
        std::vector<Colour> plain(count), values(count);
        std::vector<Real> part(count);
        for (std::size_t k = 0; k < count; ++k) {
            values[k] = colour();
            part[k] = number();
        }
        for (int place = 0; place < 7; ++place) {
            const bool all = place % 3 == 0;
            const std::size_t among = all ? count : quarter, begin = all ? 0 : static_cast<std::size_t>(place % 4) * quarter;
            LightArrays light(among);
            const Real weight = number();
            for (std::size_t k = 0; k < among; ++k) {
                const Colour c = colour();
                light.set(k, c);
                plain[begin + k] = plain[begin + k] + weight * c;
            }
            add_weighted(light, weight, begin, &joined);
        }
        Colour light{}, response{};
        for (std::size_t k = 0; k < count; ++k) {
            const Colour a = part[k] * values[k];
            light = light + a * plain[k];
            response = response + a;
        }
        const ResponseSums sum = response_sums(part, values, joined);
        const auto off = [&](Colour a, Colour b) { return std::max({std::abs(a.x / b.x - 1), std::abs(a.y / b.y - 1), std::abs(a.z / b.z - 1)}); };
        worst = std::max({worst, off(sum.light, light), off(sum.response, response)});
    }
    // (All numbers are positive, so a sum is off by an epsilon for each of its terms at the most.)
    const Real most = 300 * std::numeric_limits<Real>::epsilon();
    std::printf("an event's sums over directions on arrays and one by one: the largest relative difference %.3e, at most %.3e\n", double(worst), double(most));
    std::printf("%s\n", worst <= most ? "all checks passed" : "CHECKS FAILED");
    return worst <= most ? 0 : 1;
}
