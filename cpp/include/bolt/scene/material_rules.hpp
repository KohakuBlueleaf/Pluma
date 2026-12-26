// What the opacity, the clear coat and the normal map of a scene's materials must satisfy
// (docs/implementation/scene.md 1.2, materials.md 13.5, 13.6), and the sentence a stage that does not read them yet
// refuses with.
#pragma once


#include "bolt/scene/types.hpp"

namespace bolt {

    // Throws std::invalid_argument naming the material and the fault: an alpha factor or a
    // cutoff outside [0, 1]; a coat factor or roughness outside [0, 1]; a normal scale that is not finite;
    // a texture index (of the base colour, the
    // opacity, the coat's factor or roughness, the normal map) that is not a texture of the
    // scene. What a stage can build over what (a coat over a mirror or a dielectric) is that
    // stage's refusal, not this rule's.
    void validate_materials(const Scene& scene);

}  // namespace bolt
