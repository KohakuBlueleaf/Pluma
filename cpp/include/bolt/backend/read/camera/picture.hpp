// The back half of the read (docs/read_halves.md, BACK): the camera's weights. A pixel is the mean of the answers of
// its lines, every line with the same weight; the repetitions of the lines that drew a number give its standard
// error. It asks neither the world nor the solution.
#pragma once

#include <span>
#include <vector>

#include "bolt/backend/read/camera/camera_read.hpp"
#include "bolt/backend/read/camera/line_answer.hpp"

namespace bolt {

    class PixelSum {
    public:
        explicit PixelSum(int reps);
        // The answer of the next line in the pixel's order, repetition 0 before the others; a line that drew no number
        // has only that one, which then stands for all.
        void add(const LineAnswer& answer);
        // Pixel p of the picture, from `lines` lines.
        void write(LookupPicture& out, int p, int lines) const;

    private:
        std::vector<Colour> by_rep_;
        LookupTally sum_;
        std::uint8_t path_ = 0;
    };

    // A picture of that size with nothing in it yet.
    LookupPicture blank_picture(int width, int height, int lattice, int reps);

    // The pixels begin .. end - 1 of the picture from the answers of their lines, in the order of the lines.
    void weigh_pixels(std::span<const LineAnswer> answers, int begin, int end, LookupPicture& out);

}  // namespace bolt
