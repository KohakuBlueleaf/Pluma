// A scene's lengths are a unit and nothing else (docs/implementation/rules.md 0.2): the same scene with every length multiplied
// by a power of two, in single precision, gives the same tables of its formula cells, to the bit, and the same count of
// them: no absolute length or measure decides anything in a cell's tables or in the kind's own tests of them (a scale
// of 1024 refused the desk of a hall for a transfer of a rounding step whose rounding the scale changed). The cells of
// a small room are made at scale 1 and at scale 1024 and their tables compared.
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/named_scenes.hpp"
#include "bolt/unified/field_part.hpp"

namespace {
    using namespace bolt;

    constexpr const char* SCENE = "point_room";
    constexpr int SCALE = 1024;

    // What the formula cells' tables hold, by cell: the non-zeros' rows and columns and the bits of their values.
    struct Tables {
        std::vector<std::vector<int>> rows, cols;
        std::vector<std::vector<Real>> values;
        long cells = 0;
    };

    Tables tables_of(const std::string& name) {
        const auto scene = std::make_shared<const Scene>(load_scene(name, 16, 9));
        KindChoice choice;
        choice.lattice.l_p = 3;
        choice.lattice.l_d = 2;
        UnifiedScene u = unified_scene(scene, 4, 2, {}, choice);
        const AssembledScene assembled = assemble(u.cells, 4, 4, 1);
        Tables out;
        for (std::size_t c = 0; c < u.cells.size(); ++c) {
            if (c >= u.kinds.size() || u.kinds[c] != "formula" || !u.cells[c].callbacks.express) {
                continue;
            }
            const FieldPart part = u.cells[c].callbacks.express(assembled.cell_entries[c]);
            const SparseBlock table = summed_table(part);
            std::vector<Real> values;
            for (const Colour& v : table.vals) {
                values.insert(values.end(), {v.x, v.y, v.z});
            }
            out.rows.push_back(table.rows);
            out.cols.push_back(table.cols);
            out.values.push_back(values);
            ++out.cells;
        }
        return out;
    }
}  // namespace

int main(int argc, char** argv) {
    const std::string scene = argc > 1 ? argv[1] : SCENE;
    static_assert(sizeof(Real) == 4, "the check is of single precision: it is built with fp32");
    int failures = 0;
    const Tables one = tables_of(scene);
    const Tables big = tables_of(scene + "*" + std::to_string(SCALE));
    std::printf("%s: %ld formula cells at scale 1, %ld at scale %d\n", scene.c_str(), one.cells, big.cells, SCALE);
    failures += one.cells > 0 && one.cells == big.cells ? 0 : 1;
    long entries = 0, different = 0;
    for (long c = 0; c < std::min(one.cells, big.cells); ++c) {
        const std::size_t k = static_cast<std::size_t>(c);
        const bool same_shape = one.rows[k] == big.rows[k] && one.cols[k] == big.cols[k] &&
                                one.values[k].size() == big.values[k].size();
        entries += static_cast<long>(one.values[k].size());
        if (!same_shape) {
            ++different;
            continue;
        }
        different += std::memcmp(one.values[k].data(), big.values[k].data(), one.values[k].size() * sizeof(Real)) != 0;
    }
    std::printf("  %ld values; cells whose table differs in a bit: %ld  %s\n", entries, different,
                different == 0 && entries > 0 ? "good" : "NOT GOOD");
    failures += different == 0 && entries > 0 ? 0 : 1;
    return failures == 0 ? 0 : 1;
}
