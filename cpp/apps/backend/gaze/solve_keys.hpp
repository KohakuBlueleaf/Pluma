// The keys by which a program of apps/backend/gaze/ is told which solve to run and with what counts. Header only.
#pragma once

#include <cstdlib>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "both_solves.hpp"
#include "worlds.hpp"

namespace bolt::truth {

    // The keys of `SolveKeys`, for the program's list.
    inline std::vector<std::string> solve_key_names(std::vector<std::string> own) {
        for (const char* k :
             {"solve",  "n",          "K",     "lp",     "ld",         "tc",           "lamp",   "rooms",     "width",
              "height", "stream",     "price", "held",   "line_price", "source_price", "beam",   "beam_side", "look",
              "points", "lamp_share", "tries", "branch", "waves",      "still",        "cutside"}) {
            own.push_back(k);
        }
        return own;
    }

    class SolveKeys {
    public:
        explicit SolveKeys(std::map<std::string, std::string> keys) : keys_(std::move(keys)) {}
        std::string text(const char* key, const char* fallback) const {
            const auto it = keys_.find(key);
            return it == keys_.end() ? std::string(fallback) : it->second;
        }
        int count(const char* key, const char* fallback) const { return std::atoi(text(key, fallback).c_str()); }
        Real real(const char* key, const char* fallback) const {
            return parse_real(text(key, fallback).c_str(), nullptr);
        }

        SolveCounts full() const {
            SolveCounts k;
            k.events = 512;
            k.steps = 4 * k.events;
            k.rounds = 2000;
            k.handover_m = 8;
            k.table_s = 8;
            k.cut_side = count("cutside", "24");
            k.table_c = keys_.count("tc") ? real("tc", "0") : EMPTY_TABLE_C_DEFAULT;
            k.lamp_lines = count("lamp", "200000");
            k.passage = {count("lp", "2"), count("ld", "2"), k.events, 1};
            k.stream = static_cast<std::uint64_t>(count("stream", "11"));
            return k;
        }
        CaseCounts cells(int n) const { return {n, count("K", "4"), count("ball", "200"), full().passage}; }
        CaseCounts cells() const { return cells(count("n", "4")); }

        gaze::GazeCounts gaze(Real price) const {
            gaze::GazeCounts g;
            g.price = price;
            // By default the price alone decides (section 6 would halve it until little enough is held).
            g.held_most = keys_.count("held") ? real("held", "0") : std::numeric_limits<Real>::max();
            g.line_price = real("line_price", "1e-3");
            g.source_price = real("source_price", "1e-2");
            g.beam_degrees = real("beam", "1");
            g.beam_side = count("beam_side", "4");
            g.look_side = count("look", "4");
            g.look_points = count("points", "2");
            g.lamp_share = real("lamp_share", "0.25");
            g.max_tries = count("tries", "256");
            g.line_steps = full().steps;
            g.branch_target = real("branch", "0.03");
            g.max_waves = count("waves", "1000");
            g.still_waves = count("still", "2");
            g.stream = full().stream;
            return g;
        }

    private:
        std::map<std::string, std::string> keys_;
    };

    // What outlives one solve: the assets.
    struct Kept {
        gaze::AssetStore store;
    };

    // The world solved by the solve the keys name, at the first price they give.
    inline std::unique_ptr<Solved> solved_by(const SolveKeys& keys, WorldCells w, Kept& kept) {
        const std::string solve = keys.text("solve", "full");
        if (solve == "full") {
            return std::make_unique<FullSolved>(std::move(w.cells), keys.full());
        }
        if (solve == "gaze") {
            return std::make_unique<GazeSolved>(std::move(w.cells), w.camera, keys.full().passage, keys.full().cut_side,
                                                keys.gaze(keys.real("price", "0")), kept.store);
        }
        throw std::invalid_argument("solve is full or gaze");
    }

}  // namespace bolt::truth
