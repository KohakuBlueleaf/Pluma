// Property: the read of a solution that holds the light of some of the cells only (docs/gaze.md 8). The full solve's
// frame is read as it is; then the entries, the products and the unknowns of chosen cells are taken away and it is read
// again with the same keys. What is printed: that naming every cell known changes no bit; that a value none of whose
// lines asked an unknown cell stays; cell by cell, the weight of the rows that were not read (the difference of two
// reads in which the cell's stored arrival is pi and 0) over the weight written to `unknown`; and the means. That
// quotient is 1 where the cell stores one arrival a patch and K^2 where it stores one a direction square, whose arrival
// at radiance 1 is pi / K^2; it is exact for a Lambert law and has the noise of one draw for another. It is not for
// reader=flight, whose record of the scattered light is made before the arrivals are changed. With forget=all
// the picture is the light of at most two events of a path, which the path tracer gives with --events=2
// (render_control). Nothing is judged.
// Usage: unknown_cells SCENE WIDTH HEIGHT [forget=half|all] [key=value ...] (the keys of read_scene; shell=1 for the
// second line, a stopped line being a draw that depends on the cells known)
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

#include "../../../common/arguments.hpp"
#include "../../../common/entry.hpp"
#include "../../../common/property_line.hpp"
#include "../../../common/read_frame.hpp"
#include "bolt/backend/read/camera_read.hpp"
#include "bolt/backend/read/reader.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/io/npy.hpp"

using namespace bolt;
using namespace bolt::setup;

namespace {

    Real mean_of(const std::vector<Real>& v) {
        Real sum = 0;
        for (const Real x : v) {
            sum += x;
        }
        return v.empty() ? Real(0) : sum / static_cast<Real>(v.size());
    }

    int program_main(int argc, char** argv) {
        numerics_from_args(argc, argv);
        std::vector<std::string> names = key_names();
        names.push_back("forget");
        Arguments taken;
        if (!take_arguments(argc, argv, {"SCENE WIDTH HEIGHT [forget=half|all] [key=value ...]", 3, names}, &taken)) {
            return 2;
        }
        std::map<std::string, std::string> keys = taken.keys;
        const std::string forget = keys.count("forget") ? keys.at("forget") : "half";
        keys.erase("forget");
        const ReadKeys rk = make_read_keys(keys);
        long width = 0, height = 0;
        if (taken.positional.size() != 3 || !check_read_keys(rk, stderr, argv[0], "SCENE WIDTH HEIGHT") ||
            !parse_integer(taken.positional[1], &width) || !parse_integer(taken.positional[2], &height) || width < 1 ||
            height < 1 || (forget != "half" && forget != "all")) {
            return 2;
        }
        ReadFrame rf;
        build_read_frame(rf, taken.positional[0], static_cast<int>(width), static_cast<int>(height), rk);
        if (!rf.solved) {
            throw std::invalid_argument("unknown_cells reads a solved field");
        }
        const Carrier& carrier = rf.carrier();
        const ReadInputs whole = make_read_inputs(rf, rk, false);
        const ReadOptions options = make_read_options(rf, rk);
        const auto picture = [&](const ReadInputs& inputs) {
            Reader reader(carrier, inputs, options);
            reader.build_gather(rf.camera);
            return lookup_render(reader, carrier, rf.camera, static_cast<int>(rk.key("lat")),
                                 static_cast<int>(rk.key("reps")), PencilMode::RASTER);
        };
        const std::string condition = taken.positional[0] + " reader=" + rk.word("reader");
        const LookupPicture full = picture(whole);

        std::vector<char> known(static_cast<std::size_t>(carrier.count()), 1);
        ReadInputs named = whole;
        named.known = &known;
        {
            const LookupPicture same = picture(named);
            long changed = 0;
            for (std::size_t k = 0; k < full.mean.size(); ++k) {
                changed += full.mean[k] != same.mean[k] || same.unknown[k] != 0 ? 1 : 0;
            }
            property_line("every cell named known", condition, "values changed " + num(changed), "0", num(changed));
        }

        // The cells whose rows the read asked for, every one or every second of them, are forgotten.
        std::vector<std::size_t> forgotten;
        int asked = 0;
        for (std::size_t c = 0; c < full.stats.lookup_by_cell.size(); ++c) {
            if (full.stats.lookup_by_cell[c] > 0 && (asked++ % 2 == 0 || forget == "all")) {
                forgotten.push_back(c);
            }
        }
        const auto without = [&](const std::vector<std::size_t>& cells) {
            AssembledScene scene = *whole.scene;
            FieldSolution solution = *whole.solution;
            std::fill(known.begin(), known.end(), char(1));
            for (const std::size_t c : cells) {
                known[c] = 0;
                scene.cell_entries[c] = CellEntries{};
                scene.numbering.in_global[c].clear();
                scene.numbering.out_global[c].clear();
                if (c < scene.numbering.private_first.size()) {
                    scene.numbering.private_first[c].clear();
                }
                solution.products[c].clear();
            }
            ReadInputs part = named;
            part.scene = &scene;
            part.solution = &solution;
            return picture(part);
        };
        const LookupPicture partial = without(forgotten);
        const std::size_t taken_away = forgotten.size();
        long untouched = 0, moved = 0;
        // Flight reads the first surface itself; where that is forgotten the picture's lines read it instead.
        const bool flight = rk.word("reader") == "flight";
        for (std::size_t k = 0; k < full.mean.size(); ++k) {
            const int first = full.cell[k / 3];
            if (partial.unknown[k] == 0 && !(flight && first >= 0 && !known[static_cast<std::size_t>(first)])) {
                ++untouched;
                moved += partial.mean[k] != full.mean[k] ? 1 : 0;
            }
        }
        property_line(
            "a value whose lines asked no unknown cell", condition, num(moved) + " of " + num(untouched) + " changed",
            flight ? "some: a node of Flight's calibration with an unknown sample corrects no pixel" : "0 changed",
            flight ? "-" : num(moved));
        if (flight) {
            // Flight takes the light that scattered from a record made before the read (ReadInputs::complement), so a
            // stored arrival that is changed here does not reach the events it reads itself.
            property_line("the rows not read over the weight not answered", condition, "not measured",
                          "none for reader=flight: its record is made before the arrivals are changed", "-");
            forgotten.clear();
        }
        for (const std::size_t c : forgotten) {
            const auto arrival = [&](Real value) {
                FieldSolution solution = *whole.solution;
                for (auto& [name, values] : solution.products[c]) {
                    const Real v = name == ARRIVAL_FIELD ? value : Real(0);
                    std::fill(values.begin(), values.end(), Colour{v, v, v});
                }
                ReadInputs inputs = whole;
                inputs.solution = &solution;
                return mean_of(picture(inputs).mean);
            };
            const Real rows = arrival(PI) - arrival(0), weight = mean_of(without({c}).unknown);
            property_line("the rows not read over the weight not answered", condition + " cell " + rf.cell_name(c),
                          num(weight > 0 ? rows / weight : Real(0)) + " (weight " + num(weight) + ")",
                          "1, or " + num(static_cast<Real>(rk.key("K") * rk.key("K"))) + " by square", "-");
        }
        std::printf("means: every cell known %.6g; %zu cells forgotten %.6g, their weight %.6g (events not answered "
                    "%ld)\n",
                    static_cast<double>(mean_of(full.mean)), taken_away, static_cast<double>(mean_of(partial.mean)),
                    static_cast<double>(mean_of(partial.unknown)), partial.stats.unknown_events);
        const std::string dir = rk.word("out");
        std::filesystem::create_directories(dir);
        const std::string base = dir + "/unknown_cells_" + std::filesystem::path(taken.positional[0]).stem().string() +
                                 "_" + rk.word("reader") + "_" + forget;
        const std::vector<std::size_t> shape{static_cast<std::size_t>(height), static_cast<std::size_t>(width), 3};
        write_npy(base + "_full.npy", full.mean, shape);
        write_npy(base + "_partial.npy", partial.mean, shape);
        write_npy(base + "_weight.npy", partial.unknown, shape);
        return 0;
    }

}  // namespace

int main(int argc, char** argv) {
    return run_program(program_main, argc, argv);
}
