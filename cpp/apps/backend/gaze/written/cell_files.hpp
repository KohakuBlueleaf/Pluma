// The cells of a scene as flat arrays: where they stand, what they hold and what their surfaces are made of
// (docs/implementation/cell_files.md).
#pragma once

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "bolt/frontend/formula/formula_content.hpp"
#include "bolt/frontend/triangles/pieces/ownership.hpp"
#include "bolt/material/gltf.hpp"
#include "bolt/scene/types.hpp"
#include "bolt/unified/unified_cell.hpp"
#include "rows.hpp"

namespace bolt::written {

    // The world's records: the cells' places, regions and roles (0 a region's cell, 1 the space between them, 2 another
    // that holds no region).
    inline void write_world(const std::string& folder, const std::vector<UnifiedCell>& cells, std::size_t regions) {
        Ints of_cell(4), ends(1);
        Reals placed(12), faces(12), corners(2);
        for (std::size_t c = 0; c < cells.size(); ++c) {
            const UnifiedCell& cell = cells[c];
            of_cell.add(cell.abilities.has(Ability::EMPTY) ? 1 : c < regions ? 0 : 2);
            of_cell.add(static_cast<int>(faces.count()));
            of_cell.add(static_cast<int>(cell.geometry.faces.size()));
            of_cell.add(cell.geometry.K);
            for (const Vec3 axis : cell.placement.axis) {
                placed.add(axis);
            }
            placed.add(cell.placement.origin);
            for (const FaceGeometry& f : cell.geometry.faces) {
                faces.add(f.origin);
                faces.add(f.eu);
                faces.add(f.ev);
                faces.add(f.normal());
                for (const Vec2 corner : f.polygon) {
                    corners.add(corner);
                }
                ends.add(static_cast<int>(corners.count()));
            }
        }
        of_cell.write(folder + "/world.cell.npy");
        placed.write(folder + "/world.placement.npy");
        faces.write(folder + "/world.face.npy");
        ends.write(folder + "/world.face_end.npy");
        corners.write(folder + "/world.corner.npy");
    }

    // The pieces of triangles that the cells hold, cell after cell, in the cell's own frame.
    inline void write_pieces(const std::string& folder, const Ownership& own, const std::vector<UnifiedCell>& cells) {
        Ints first(1), of_piece(6);
        Reals corners(9), in_face(6), frames(9), cover(1);
        for (std::size_t c = 0; c < own.cells.size(); ++c) {
            const std::vector<Piece>& pieces = own.cells[c];
            const LentTriangles& lent = cells[c].abilities.triangles;
            if (lent.size() != pieces.size()) {
                throw std::runtime_error("cell files: a cell lends other triangles than it owns");
            }
            first.add(static_cast<int>(of_piece.count()));
            for (std::size_t i = 0; i < pieces.size(); ++i) {
                const Piece& piece = pieces[i];
                of_piece.add(piece.plane);
                of_piece.add(piece.face);
                of_piece.add((lent[i].two_sided ? 1 : 0) | (piece.back_across ? 2 : 0) |
                             (lent[i].cover_varies ? 4 : 0));
                of_piece.add(piece.material);
                of_piece.add(piece.triangle);
                of_piece.add(static_cast<int>(c));
                for (const Vec3 p : lent[i].p) {
                    corners.add(p);
                }
                for (const Vec2 st : piece.st) {
                    in_face.add(st);
                }
                frames.add(piece.frame.t1);
                frames.add(piece.frame.t2);
                frames.add(piece.frame.m);
                cover.add(lent[i].cover);
            }
        }
        first.add(static_cast<int>(of_piece.count()));
        first.write(folder + "/triangles.first.npy");
        of_piece.write(folder + "/triangles.piece.npy");
        corners.write(folder + "/triangles.corners.npy");
        in_face.write(folder + "/triangles.in_face.npy");
        frames.write(folder + "/triangles.frame.npy");
        cover.write(folder + "/triangles.cover.npy");
    }

    // The scene's triangles (world coordinates), materials and textures.
    inline void write_surfaces(const std::string& folder, const Scene& scene) {
        Reals corners(9), uv(6), normals(9), tangents(12);
        Ints two_sided(1);
        for (const Triangle& t : scene.triangles) {
            for (int k = 0; k < 3; ++k) {
                corners.add(t.p[static_cast<std::size_t>(k)]);
                uv.add(t.uv[static_cast<std::size_t>(k)]);
                normals.add(t.normal[static_cast<std::size_t>(k)]);
            }
            for (std::size_t k = 0; k < 3; ++k) {
                tangents.add(t.tangent[k]);
            }
            tangents.add(Vec3{t.tangent_w[0], t.tangent_w[1], t.tangent_w[2]});
            two_sided.add(t.two_sided ? 1 : 0);
        }
        corners.write(folder + "/scene.corners.npy");
        uv.write(folder + "/scene.uv.npy");
        normals.write(folder + "/scene.normals.npy");
        tangents.write(folder + "/scene.tangents.npy");
        two_sided.write(folder + "/scene.two_sided.npy");

        Ints flags(8), cover(1);
        Reals numbers(15), more(3);
        for (const Material& m : scene.materials) {
            flags.add(m.mirror ? 1 : 0);
            flags.add(m.gltf ? 1 : 0);
            flags.add(m.base_texture);
            flags.add(m.normal.texture);
            flags.add(static_cast<int>(m.opacity.mode));
            flags.add(m.coat.present() ? 1 : 0);
            flags.add(m.coat.factor_texture);
            flags.add(m.coat.roughness_texture);
            numbers.add(m.rho);
            numbers.add(m.emitted);
            numbers.add(m.metallic);
            numbers.add(m.roughness);
            numbers.add(m.transmission);
            numbers.add(m.ior);
            numbers.add(m.attenuation);
            numbers.add(m.coat.factor);
            numbers.add(m.coat.roughness);
            cover.add(m.opacity.texture);
            more.add(Vec3{m.normal.scale, m.opacity.cutoff, m.opacity.factor});
        }
        flags.write(folder + "/scene.material.npy");
        numbers.write(folder + "/scene.material_reals.npy");
        cover.write(folder + "/scene.material_cover.npy");
        more.write(folder + "/scene.material_more.npy");

        Ints textures(7), texels(1);
        for (const Texture& t : scene.textures) {
            for (const int v : {t.image.width, t.image.height, t.image.channels, static_cast<int>(t.wrap_u),
                                static_cast<int>(t.wrap_v), t.nearest ? 1 : 0, static_cast<int>(texels.count())}) {
                textures.add(v);
            }
            for (int y = 0; y < t.image.height; ++y) {
                for (int x = 0; x < t.image.width; ++x) {
                    std::int32_t word = 0;
                    for (int c = 0; c < std::min(t.image.channels, 4); ++c) {
                        word |= static_cast<std::int32_t>(static_cast<std::uint32_t>(t.image.at(x, y, c)) << (8 * c));
                    }
                    texels.add(word);
                }
            }
        }
        textures.write(folder + "/scene.texture.npy");
        texels.write(folder + "/scene.texel.npy");
    }

    // The tables of the metallic-roughness law, and what each lobe under a coat has left (rough_budgets_coated and
    // lambert_coated_retained of a white base read at the nodes).
    inline void write_law(const std::string& folder) {
        const RoughTableData t = rough_table_data();
        const auto put = [&](const char* name, const Real* from, int rows, int width) {
            Reals out(static_cast<std::size_t>(width));
            out.items.assign(from, from + rows * width);
            out.write(folder + "/law." + name + ".npy");
        };
        put("a1", t.a1, t.nodes, t.nodes);
        put("a5", t.a5, t.nodes, t.nodes);
        put("mean1", t.mean1, t.nodes, 1);
        put("mean5", t.mean5, t.nodes, 1);
        put("cumulative", t.cumulative, t.nodes, t.nodes);
        put("total", t.total, t.nodes, 1);
        const CoatTableData c = coat_table_data();
        put("coat_m1", c.m1, t.nodes * t.nodes, t.nodes);
        put("coat_m5", c.m5, t.nodes * t.nodes, t.nodes);
        put("coat_scatter", c.scatter, t.nodes * t.nodes, t.nodes);
        put("coat_diffuse", c.diffuse, t.nodes * t.nodes, t.nodes);
        put("coat_lambert", c.lambert, t.nodes, t.nodes);
    }

    // Lists one after another, of all cells: where a cell's begin is `written`'s, what they count within the cell
    // stays.
    struct Joined {
        explicit Joined(std::string name) : name_(std::move(name)) {}
        void add(const std::vector<int>& first, const std::vector<int>& list) {
            const int base = static_cast<int>(items_.count());
            for (std::size_t k = 0; k + 1 < first.size(); ++k) {
                first_.add(base + first[k]);
            }
            items_.items.insert(items_.items.end(), list.begin(), list.end());
        }
        void write() {
            first_.add(static_cast<int>(items_.count()));
            first_.write(name_ + "_first.npy");
            items_.write(name_ + ".npy");
        }

    private:
        std::string name_;
        Ints first_{1}, items_{1};
    };

    // By cell what it looks an event up in; none (null) where the frame asked the cell for nothing.
    inline void write_contents(const std::string& folder, const std::vector<std::unique_ptr<FormulaContent>>& of) {
        const std::string at = folder + "/content.";
        Ints cell(4), fragment(3), patch(6);
        Reals plane(4), fragment_reals(6), corners(3), in_face(2), patch_reals(16);
        Ints corner_first(1), in_face_first(1);
        Joined crossing(at + "crossing"), fragments(at + "piece_fragments"), signs(at + "signs"),
            support(at + "support"), parts(at + "parts");
        for (const auto& c : of) {
            cell.add(static_cast<int>(plane.count()));
            cell.add(static_cast<int>(fragment.count()));
            cell.add(static_cast<int>(patch.count()));
            cell.add(c ? static_cast<int>(c->crossing_first.size()) - 1 : 0);
            if (!c) {
                continue;
            }
            for (std::size_t k = 0; k < c->plane_normal.size(); ++k) {
                plane.add(c->plane_normal[k]);
                plane.add(c->plane_offset[k]);
            }
            crossing.add(c->crossing_first, c->crossing);
            fragments.add(c->fragments_first, c->piece_fragments);
            signs.add(c->signs_first, std::vector<int>(c->signs.begin(), c->signs.end()));
            support.add(c->support_first, c->support);
            parts.add(c->parts_first, c->parts);
            const int corner_base = static_cast<int>(corners.count()), face_base = static_cast<int>(in_face.count());
            for (std::size_t f = 0; f < c->fragment_piece.size(); ++f) {
                fragment.add(c->fragment_piece[f]);
                fragment.add(c->fragment_front[f]);
                fragment.add(c->fragment_back[f]);
                fragment_reals.add(c->fragment_centroid[f]);
                fragment_reals.add(c->fragment_normal[f]);
                corner_first.add(corner_base + c->corner_first[f]);
                in_face_first.add(face_base + c->in_face_first[f]);
            }
            for (const Vec3 v : c->corners) {
                corners.add(v);
            }
            for (const Vec2 v : c->in_face) {
                in_face.add(v);
            }
            for (const FormulaContent::Patch& p : c->patches) {
                for (const int v : {p.side, p.material, p.face, p.leaving_first, p.arriving_first, p.uniform ? 1 : 0}) {
                    patch.add(v);
                }
                patch_reals.add(p.area);
                patch_reals.add(p.frame.t1);
                patch_reals.add(p.frame.t2);
                patch_reals.add(p.frame.m);
                patch_reals.add(p.centroid);
                patch_reals.add(p.albedo);
            }
        }
        corner_first.add(static_cast<int>(corners.count()));
        in_face_first.add(static_cast<int>(in_face.count()));
        cell.write(at + "cell.npy");
        plane.write(at + "plane.npy");
        fragment.write(at + "fragment.npy");
        fragment_reals.write(at + "fragment_reals.npy");
        corner_first.write(at + "corner_first.npy");
        corners.write(at + "corner.npy");
        in_face_first.write(at + "in_face_first.npy");
        in_face.write(at + "in_face.npy");
        patch.write(at + "patch.npy");
        patch_reals.write(at + "patch_reals.npy");
        for (Joined* list : {&crossing, &fragments, &signs, &support, &parts}) {
            list->write();
        }
    }

}  // namespace bolt::written
