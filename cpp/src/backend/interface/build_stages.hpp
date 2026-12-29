// The stages of build_interface (docs/implementation/interface.md 3), in the order they run: each
// takes the interface the stages before it made and the cells, and adds its own product.
// Private to backend/interface.
#pragma once

#include <vector>

#include "bolt/backend/interface/interface.hpp"

namespace bolt::interface_build {

    // 1. The cells' counts and placed regions, and where each cell's faces begin in the
    // interface's face index (throws std::invalid_argument for a cell that is not legal).
    void place_cells(Interface& itf, const std::vector<AssemblyCell>& cells);
    // 2. Each face's grid: n_u x n_v cells (the cell's own counts, or the rule of section 3
    // from the cell's n), and the face-indexed tables of parts and pieces made empty.
    void grids(Interface& itf, const std::vector<AssemblyCell>& cells);

    // A face's polygon in its (s, t): the cell's own, or the region's.
    Polygon face_polygon(const Interface& itf, const std::vector<AssemblyCell>& cells, int cell, int face);
    // The part two faces share, `a` of the lower cell: false where there is none.
    bool shared_part(const Interface& itf, const std::vector<AssemblyCell>& cells, CellFace a, CellFace b, Part* p);
    // 3. Shared parts: coplanar faces of opposite normals, their polygons intersected.
    void shared_parts(Interface& itf, const std::vector<AssemblyCell>& cells);
    // 4. Exposed parts: each face minus its shared parts.
    void exposed_parts(Interface& itf, const std::vector<AssemblyCell>& cells);
    // 5. Open supports: each part minus the blocked set of side a's face, its classes (the cuts' sides
    // by a raster of cut_side x cut_side); the parts' areas.
    void open_supports(Interface& itf, const std::vector<AssemblyCell>& cells, int cut_side);
    // The lines that cut a face with these parts: the planes of the touching cells' faces along their
    // contacts, from the first contact to the last.
    std::vector<ContactLine> contact_lines(const Interface& itf, CellFace face, const std::vector<const Part*>& parts);
    // 6. The lines that cut each face, by face index.
    std::vector<std::vector<FaceCut>> cut_lines(const Interface& itf);
    // 7. Pieces: each grid cell of each face intersected with each part's open support, cut by
    // the lines, in connected components.
    // A piece of a shared part is also cut by the other side's grid cells and lines.
    void pieces(Interface& itf, const std::vector<std::vector<FaceCut>>& cuts);
    // 8. Each piece of a shared part is paired with the piece of the
    // other side that is the same piece (itf.twin), and the two have one area. Pieces of one side that are one
    // piece on the other are made one, and a piece too thin for the other side's coordinates is on neither. Throws
    // std::logic_error for any other piece with no twin.
    void twins(Interface& itf);

}  // namespace bolt::interface_build
