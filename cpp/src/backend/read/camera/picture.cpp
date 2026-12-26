#include "bolt/backend/read/camera/picture.hpp"

#include <algorithm>
#include <cmath>

namespace bolt {

    PixelSum::PixelSum(int reps) : by_rep_(static_cast<std::size_t>(reps), Colour{}) {
    }

    void PixelSum::add(const LineAnswer& answer) {
        const int rep = answer.repetition;
        const LookupTally& t = answer.tally;
        const int reps = static_cast<int>(by_rep_.size());
        // The parts are those of the mean that is published: a line without a number is every repetition's.
        const bool once = rep > 0 || t.random;
        const Real share = once ? Real(1) / reps : Real(1);
        for (int r = rep; r < (once ? rep + 1 : reps); ++r) {
            by_rep_[static_cast<std::size_t>(r)] = by_rep_[static_cast<std::size_t>(r)] + answer.value;
        }
        sum_.delta = sum_.delta + share * t.delta;
        sum_.span = sum_.span + share * t.span;
        sum_.value = sum_.value + share * t.value;
        sum_.carried = sum_.carried + share * t.carried;
        sum_.row_sum = sum_.row_sum + share * t.row_sum;
        sum_.unknown = sum_.unknown + share * t.unknown;
        if (rep == 0) {
            sum_.random = sum_.random || t.random;
            path_ |= answer.path;
        }
    }

    void PixelSum::write(LookupPicture& out, int p, int lines) const {
        const Real inv = 1.0 / static_cast<Real>(lines);
        const int reps = static_cast<int>(by_rep_.size());
        // Centred second moment: a shifted rule can return the same light on every repetition, and two large, nearly
        // equal moments are not to be subtracted.
        Colour mean{}, m2{};
        int count = 0;
        for (const Colour& c : by_rep_) {
            const Colour v = inv * c;
            const Colour step = v - mean;
            ++count;
            mean = mean + (Real(1) / count) * step;
            m2 = m2 + step * (v - mean);
        }
        for (int ch = 0; ch < 3; ++ch) {
            const std::size_t k = static_cast<std::size_t>(3 * p + ch);
            Real se = 0.0;
            if (sum_.random && reps > 1) {
                const Real var = std::max<Real>(0.0, m2[ch] / (reps - 1));
                se = std::sqrt(var / reps);
            }
            out.mean[k] = mean[ch];
            out.error[k] = se;
            out.delta[k] = inv * sum_.delta[ch];
            out.span[k] = inv * sum_.span[ch];
            out.value[k] = inv * sum_.value[ch];
            out.carried[k] = inv * sum_.carried[ch];
            out.row_sum[k] = inv * sum_.row_sum[ch];
            out.unknown[k] = inv * sum_.unknown[ch];
        }
        out.path[static_cast<std::size_t>(p)] =
            static_cast<std::uint8_t>(path_ | (sum_.random ? LineAnswer::RANDOM : 0));
    }

    LookupPicture blank_picture(int width, int height, int lattice, int reps) {
        LookupPicture out;
        out.width = width;
        out.height = height;
        out.lattice = lattice;
        out.reps = reps;
        const auto pixels = static_cast<std::size_t>(width) * static_cast<std::size_t>(height);
        for (std::vector<Real>* v :
             {&out.mean, &out.error, &out.delta, &out.span, &out.value, &out.carried, &out.row_sum, &out.unknown}) {
            v->assign(3 * pixels, 0.0);
        }
        out.path.assign(pixels, 0);
        out.cell.assign(pixels, -1);
        return out;
    }

    void weigh_pixels(std::span<const LineAnswer> answers, int begin, int end, LookupPicture& out) {
        const int lines = out.lattice * out.lattice;
        std::size_t next = 0;
        for (int p = begin; p < end; ++p) {
            PixelSum pixel(out.reps);
            for (int k = 0; k < lines; ++k) {
                do {
                    pixel.add(answers[next++]);
                } while (next < answers.size() && answers[next].repetition > 0);
            }
            pixel.write(out, p, lines);
        }
    }

}  // namespace bolt
