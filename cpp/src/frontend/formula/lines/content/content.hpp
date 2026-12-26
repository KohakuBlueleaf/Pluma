// The surfaces inside a cell as its lines cross them.
#pragma once

#include <array>
#include <map>
#include <vector>

#include "../../geometry/formula_geometry.hpp"
#include "../cell_tables.hpp"

namespace bolt::detail::tables {

    struct Content {
        explicit Content(const TabledCell& cell);
        // (the tree refers to the triangles and planes held here)
        Content(const Content&) = delete;
        Content& operator=(const Content&) = delete;

        // By piece whether it is partly covered (a hole there is no crossing), and by mesh whether it is opaque matter
        // (no light inside).
        std::vector<char> partial;
        std::map<int, char> opaque;
        // The faces that hold a partly covered surface: where it holds, the line may pass
        // through a hole of it (the kind's own answer says).
        std::vector<char> face_partial;
        // By piece its triangle and its plane; the pieces that lie in no face, and the tree over them.
        std::vector<std::array<Vec3, 3>> triangles;
        std::vector<int> plane;
        std::vector<int> members;
        TriangleTree tree;
    };

    struct Crossing {
        Real t = 0.0;
        int piece = -1;
        bool front_first = true;
    };

}  // namespace bolt::detail::tables
