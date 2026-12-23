// The presets of the reads (docs/read_presets.md): named settings of the counts of a read's lines and draws. A program
// takes one by `preset=NAME`; a count given by hand wins.
#pragma once

#include <map>
#include <string>
#include <vector>

namespace bolt::setup {

    struct ReadPreset {
        const char* name;
        // The keys g, gd, gs, dq, lobes and skyn.
        int g, gd, gs, dq, lobes, skyn;
    };

    // P1 to P9 were found on the way of the Flight read, R1 to R8 on Ray's, each from the cheapest up.
    inline const std::vector<ReadPreset>& read_presets() {
        static const std::vector<ReadPreset> presets = {
            {"P1", 1, 1, 1, 1, 1, 4},   {"P2", 1, 2, 1, 2, 1, 16},   {"P3", 1, 2, 1, 2, 2, 32},
            {"P4", 1, 4, 1, 2, 2, 64},  {"P5", 1, 4, 1, 4, 4, 64},   {"P6", 1, 4, 1, 4, 8, 128},
            {"P7", 2, 4, 1, 4, 8, 128}, {"P8", 2, 4, 1, 8, 16, 128}, {"P9", 4, 4, 1, 16, 16, 256},
            {"R1", 1, 1, 1, 1, 1, 4},   {"R2", 2, 1, 1, 1, 1, 8},    {"R3", 2, 2, 1, 2, 1, 32},
            {"R4", 4, 2, 1, 2, 1, 32},  {"R5", 4, 4, 1, 4, 2, 128},  {"R6", 4, 4, 1, 16, 8, 128},
            {"R7", 8, 2, 1, 2, 1, 32},  {"R8", 8, 4, 1, 4, 2, 128},
        };
        return presets;
    }

    // Null: no preset has the name.
    inline const ReadPreset* read_preset(const std::string& name) {
        for (const ReadPreset& p : read_presets()) {
            if (name == p.name) {
                return &p;
            }
        }
        return nullptr;
    }

    // `given` with the counts of its preset where it gives none itself; as it is where it names none.
    inline std::map<std::string, std::string> with_preset(std::map<std::string, std::string> given) {
        const auto named = given.find("preset");
        const ReadPreset* p = named == given.end() ? nullptr : read_preset(named->second);
        if (p != nullptr) {
            const auto text = [](int n) { return std::to_string(n); };
            given.insert({{"g", text(p->g)},
                          {"gd", text(p->gd)},
                          {"gs", text(p->gs)},
                          {"dq", text(p->dq)},
                          {"lobes", text(p->lobes)},
                          {"skyn", text(p->skyn)}});
        }
        return given;
    }

}  // namespace bolt::setup
