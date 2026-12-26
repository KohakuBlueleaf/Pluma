#include "bolt/scene/material_rules.hpp"

#include <cmath>
#include <stdexcept>

namespace bolt {

    namespace {

        [[noreturn]] void fail(std::size_t material, const std::string& what) {
            throw std::invalid_argument("materials: material " + std::to_string(material) + " " + what);
        }

        bool unit_interval(Real v) {
            return std::isfinite(v) && v >= 0.0 && v <= 1.0;
        }

    }  // namespace

    void validate_materials(const Scene& s) {
        const int textures = static_cast<int>(s.textures.size());
        auto texture_ok = [&](int t) { return t == -1 || (t >= 0 && t < textures); };
        for (std::size_t k = 0; k < s.materials.size(); ++k) {
            const Material& m = s.materials[k];
            if (!unit_interval(m.opacity.factor)) {
                fail(k, "has an alpha factor outside [0, 1]");
            }
            if (!unit_interval(m.opacity.cutoff)) {
                fail(k, "has an alpha cutoff outside [0, 1]");
            }
            if (!unit_interval(m.coat.factor)) {
                fail(k, "has a clear coat factor outside [0, 1]");
            }
            if (!unit_interval(m.coat.roughness)) {
                fail(k, "has a clear coat roughness outside [0, 1]");
            }
            if (!std::isfinite(m.normal.scale)) {
                fail(k, "has a normal scale that is not finite");
            }
            if (!texture_ok(m.base_texture) || !texture_ok(m.opacity.texture) || !texture_ok(m.coat.factor_texture) ||
                !texture_ok(m.coat.roughness_texture) || !texture_ok(m.normal.texture)) {
                fail(k, "names a texture the scene does not have");
            }
        }
    }

}  // namespace bolt
