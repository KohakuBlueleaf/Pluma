// Property: the frame from nothing (docs/gaze.md 9, item 5). A cell, a lamp or the camera is moved. One process solves
// the world before the move and then the world after it; another process, which never saw the first world, solves the
// world after it alone. The light on every out-entry of every cell must be the same to the bit, and with the gaze so
// must the counters but those of the assets: none is made again in the second frame except where a contact changed.
// Usage: gaze_fresh CASE|SCENE move=camera|CELL-NAME shift=X,Y,Z [key=value ...], or gaze_fresh SCENE after=SCENE: the
// second is the first with a cell in another place (scenes/street.py).
//   by    frames between the first and the last, each moved by the same shift (1); and the keys of ../solve_keys.hpp
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "../../../common/arguments.hpp"
#include "../../../common/entry.hpp"
#include "../solve_keys.hpp"
#include "../worlds.hpp"
#include "bolt/core/numerics.hpp"

using namespace bolt;
using namespace bolt::truth;

namespace {

    template <class T> void put(std::FILE* f, const std::vector<T>& v) {
        const std::size_t n = v.size();
        if (std::fwrite(&n, sizeof n, 1, f) != 1 || std::fwrite(v.data(), sizeof(T), n, f) != n) {
            throw std::runtime_error("the light could not be written");
        }
    }
    template <class T> std::vector<T> take(std::FILE* f) {
        std::size_t n = 0;
        if (std::fread(&n, sizeof n, 1, f) != 1) {
            throw std::runtime_error("the light of a process is missing");
        }
        std::vector<T> v(n);
        if (std::fread(v.data(), sizeof(T), n, f) != n) {
            throw std::runtime_error("the light of a process is cut short");
        }
        return v;
    }

    struct Written {
        LightDump light;
        std::vector<char> summary;
    };

    void write_solved(const std::string& path, Solved& s) {
        std::FILE* f = std::fopen(path.c_str(), "wb");
        if (f == nullptr) {
            throw std::runtime_error("cannot write " + path);
        }
        const LightDump d = dump_of(s);
        const std::string text = s.summary();
        put(f, d.cell);
        put(f, d.count);
        put(f, d.leaving);
        put(f, std::vector<char>(text.begin(), text.end()));
        std::fclose(f);
    }

    Written read_solved(const std::string& path) {
        std::FILE* f = std::fopen(path.c_str(), "rb");
        if (f == nullptr) {
            throw std::runtime_error("cannot read " + path);
        }
        Written w;
        w.light.cell = take<int>(f);
        w.light.count = take<int>(f);
        w.light.leaving = take<Colour>(f);
        w.summary = take<char>(f);
        std::fclose(f);
        return w;
    }

    // Runs `body` in a process of its own; false where it did not end well. No thread has been started before.
    bool in_process(const std::function<void()>& body) {
        std::fflush(nullptr);
        const pid_t child = fork();
        if (child < 0) {
            throw std::runtime_error("no process could be started");
        }
        if (child == 0) {
            int code = 0;
            try {
                body();
            } catch (const std::exception& e) {
                std::fprintf(stderr, "a process ended: %s\n", e.what());
                code = 4;
            }
            std::fflush(nullptr);
            std::_Exit(code);
        }
        int status = 0;
        waitpid(child, &status, 0);
        return WIFEXITED(status) && WEXITSTATUS(status) == 0;
    }

    Real most(Colour c) {
        return std::max({std::fabs(c.x), std::fabs(c.y), std::fabs(c.z)});
    }

}  // namespace

static int program_main(int argc, char** argv) {
    numerics_from_args(argc, argv);
    bolt::setup::Arguments taken;
    if (!bolt::setup::take_arguments(argc, argv,
                                     {"CASE|SCENE move=camera|CELL-NAME shift=X,Y,Z [key=value ...]", 1,
                                      solve_key_names({"move", "shift", "by", "after"})},
                                     &taken)) {
        return 2;
    }
    const SolveKeys keys(taken.keys);
    Vec3 shift;
    char comma = 0;
    std::istringstream numbers(keys.text("shift", ""));
    const std::string other = keys.text("after", "");
    if (taken.positional.size() != 1 ||
        (other.empty() &&
         (!taken.keys.count("move") || !(numbers >> shift.x >> comma >> shift.y >> comma >> shift.z)))) {
        throw std::invalid_argument("a world is needed, and move= with shift=X,Y,Z, or after=SCENE");
    }
    const int frames = std::max(1, keys.count("by", "1"));
    const auto world = [&](int step) {
        const std::string& name = step > 0 && !other.empty() ? other : taken.positional[0];
        WorldCells w = world_by_name(name, keys.cells(), keys.count("rooms", "5"), keys.count("width", "96"),
                                     keys.count("height", "54"));
        return !other.empty() ? w : moved(std::move(w), keys.text("move", ""), static_cast<Real>(step) * shift);
    };
    const std::string base = std::string(BOLT_OUT_DIR) + "/gaze_fresh_" + std::to_string(getpid());
    const std::string after = base + "_after.bin", fresh = base + "_fresh.bin", before = base + "_before.bin";
    const bool ran = in_process([&] {
                         Kept kept;
                         for (int step = 0; step <= frames; ++step) {
                             const std::unique_ptr<Solved> s = solved_by(keys, world(step), kept);
                             if (step == 0) {
                                 write_solved(before, *s);
                             }
                             if (step == frames) {
                                 write_solved(after, *s);
                             }
                         }
                     }) &&
                     in_process([&] {
                         Kept kept;
                         write_solved(fresh, *solved_by(keys, world(frames), kept));
                     });
    if (!ran) {
        throw std::runtime_error("a process of the comparison did not end well");
    }
    const Written a = read_solved(after), b = read_solved(fresh), c = read_solved(before);
    std::remove(after.c_str());
    std::remove(fresh.c_str());
    std::remove(before.c_str());
    const auto say = [&](const char* what, const Written& x, const Written& y) {
        if (x.light.cell != y.light.cell || x.light.count != y.light.count) {
            std::printf("  %s: other cells or other entries (%zu and %zu cells, %zu and %zu entries)\n", what,
                        x.light.cell.size(), y.light.cell.size(), x.light.leaving.size(), y.light.leaving.size());
            return;
        }
        std::size_t apart = 0;
        Real largest = 0.0, brightest = 0.0;
        for (std::size_t i = 0; i < x.light.leaving.size(); ++i) {
            apart += same_bits(x.light.leaving[i], y.light.leaving[i]) ? 0 : 1;
            largest = std::max(largest, most(x.light.leaving[i] - y.light.leaving[i]));
            brightest = std::max(brightest, most(x.light.leaving[i]));
        }
        std::printf("  %s: %zu of %zu out-entries not the same to the bit, the largest difference %.2e of the "
                    "brightest\n",
                    what, apart, x.light.leaving.size(), static_cast<double>(largest / brightest));
    };
    std::printf("%s, solve %s, ", taken.positional[0].c_str(), keys.text("solve", "full").c_str());
    if (other.empty()) {
        std::printf("%s moved by (%g %g %g) in %d frame(s)\n", keys.text("move", "").c_str(),
                    static_cast<double>(shift.x), static_cast<double>(shift.y), static_cast<double>(shift.z), frames);
    } else {
        std::printf("then %s\n", other.c_str());
    }
    say("after the move, against a fresh process", a, b);
    say("before the move, against after it (it must have moved something)", c, a);
    const std::string moved_text(a.summary.begin(), a.summary.end()), fresh_text(b.summary.begin(), b.summary.end());
    std::istringstream first(moved_text), second(fresh_text);
    for (std::string x, y; std::getline(first, x) && std::getline(second, y);) {
        if (x != y) {
            std::printf("    after the move: %s\n    fresh:          %s\n", x.c_str(), y.c_str());
        }
    }
    return 0;
}

int main(int argc, char** argv) {
    return bolt::setup::run_program(program_main, argc, argv);
}
