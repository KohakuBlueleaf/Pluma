// The scenes a reference is made for and the rulers read it for: a scene by its name (the
// scenes of scenes.hpp, the kit, a glTF file by its path), and, as "arr:NAME", the scene a
// hand-written arrangement stands for (its truth is the cell-free particles on that scene).
#pragma once

#include <string>

#include "bolt/scene/types.hpp"

namespace bolt {

    // The scene of the name, for a picture 16 x 9 (the rulers have no picture). Throws
    // std::invalid_argument for a name none of them knows.
    Scene reference_scene(const std::string& name);

}  // namespace bolt
