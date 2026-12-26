// Which way a line has come since the event it left, and so who brings that event the light of a lamp at the line's end
// (docs/read_halves.md 3b). The words are said here alone.
#pragma once

namespace bolt::front {

    enum class Way {
        // Nothing has turned the line.
        STRAIGHT,
        // One perfect flat mirror and nothing else.
        ONE_FLAT_MIRROR,
        // Sharp turns alone, in any other way.
        SHARP,
        // One lobe with a width and nothing else.
        ONE_LOBE,
        // Two such lobes or more, one after another, and nothing else.
        LOBES,
        // A lobe with a width in any other way.
        BROAD
    };

    // What turns a line: a piece of Ability::FLAT_MIRRORS, any other sharp turn, or a lobe with a width.
    enum class Turn { FLAT_MIRROR, SHARP, LOBE };

    inline Way after(Way way, Turn turn) {
        if (turn == Turn::LOBE && way == Way::STRAIGHT) {
            return Way::ONE_LOBE;
        }
        if (turn == Turn::LOBE && (way == Way::ONE_LOBE || way == Way::LOBES)) {
            return Way::LOBES;
        }
        if (way == Way::ONE_LOBE || way == Way::LOBES || way == Way::BROAD || turn == Turn::LOBE) {
            return Way::BROAD;
        }
        return way == Way::STRAIGHT && turn == Turn::FLAT_MIRROR ? Way::ONE_FLAT_MIRROR : Way::SHARP;
    }

    // By lobes with a width and nothing else, however many.
    inline bool by_lobes(Way way) {
        return way == Way::ONE_LOBE || way == Way::LOBES;
    }

}  // namespace bolt::front
