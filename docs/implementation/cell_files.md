# The files of the cells

`render_gaze SCENE ... by=fused cells=FOLDER` writes, at the end of its last frame, what another program needs to stand in
for the cells: what the scene and its cells hold, the assets the frame used, and questions the frame asked its cells with
the answers it got. The other program answers the same questions from the same arrays, and the two are compared one by one;
no picture is needed for it. The frame itself is not changed: what listens to a cell hands its answer on as it was.

Everything is a `.npy` array of 32-bit integers or of the type's reals, one row an item. Vectors are three reals and lie in
the cell's own frame unless "world" is said; colours are three. *List of lists*: `NAME_first` holds where each list begins
in `NAME`, with one more row at the end. An index of -1 means none. A handle is 12 integers (its four 64-bit words, low
half first; lines; collision; narrow; lattice) and 3 reals (carried, shift).

| key of `render_gaze` | | |
| --- | --- | --- |
| `cells` | `none` | the folder |
| `cellsasked` | 65536 | the most lines, draws and lists kept of a sort |
| `cellsevents` | 32 | of one event in so many every response is kept |
| `cellstables` | 4 | so many cells, those with the fewest pieces, are written as tables too |
| `cellspixel` | 4 | every so-many-th pixel's line is followed through the world |

**Which questions are kept.** Of a sort (for a line: what it carries, how it starts, how it ends; for a draw: its slot) those
with the lowest numbers, the number a hash of the question alone. So it is the same set whatever the threads do, as far as
the frame asks the same questions. Connections are kept whole.

## What there is

| array | a row |
| --- | --- |
| `world.cell` | role (0 a region's cell, 1 the empty space, 2 a lamp and the like), first face, faces, K |
| `world.placement` | three axes, origin (world) |
| `world.face` | origin, eu, ev, normal; `world.face_end`: where its outline ends in `world.corner` (s, t) |
| `triangles.first` | by region's cell where its pieces begin |
| `triangles.piece` | plane, face, flags (1 two-sided, 2 the other side is the neighbour's, 4 the cover varies), material, triangle of the scene, cell |
| `triangles.corners`, `.in_face`, `.frame`, `.cover` | corners; their (s, t) if it lies in a face; t1, t2, m; the cover |
| `scene.corners`, `.uv`, `.normals`, `.two_sided` | by triangle (world); normals 0: flat |
| `scene.material` | mirror, metallic-roughness, base texture, normal texture, cover's mode, coat, the coat's two textures |
| `scene.material_reals` | rho, emitted, metallic, roughness, transmission, ior, attenuation, the coat's factor and roughness |
| `scene.texture`, `.texel` | width, height, channels, wrap u, wrap v, nearest, first texel; a texel's bytes in one word |
| `law.*` | the tables of the metallic-roughness law and of what a coat leaves of each lobe (`materials.md`), by node |

**What a cell looks an event up in** (`content.*`), for the cells the frame asked for. `content.cell`: where its planes,
fragments and patches begin, and its pieces (0: it was not asked for). Numbers inside a cell's lists are the cell's own;
the lists by piece, fragment and patch run on over all cells written.

| array | a row |
| --- | --- |
| `plane` | normal, offset: a point is above where the product with the normal is not less than the offset |
| `crossing`, `piece_fragments` | by piece: the planes that cross it; its fragments |
| `fragment`, `fragment_reals`, `corner`, `in_face` | piece, patch of the front, of the back; centroid, normal; its outline; the same in (s, t) |
| `signs` | by fragment, in the order of its piece's planes: 1 above, -1 below |
| `patch`, `patch_reals` | side, material, face, first leaving unknown, first arriving one, uniform; area, frame, centroid, albedo |
| `support`, `parts` | by patch: those a beam on it is shared among; its fragments |

A point's patch: of its piece's fragments the one that holds it, in a face by the outline, else by the signs of the planes;
where none does, the one with the fewest signs that differ and of those the nearest.

## The assets

`asset.of_cell`: by region's cell the number of its asset. An asset's unknowns are numbered in one run: in-entries, private
unknowns, out-entries. `asset.header`: how many of each, then where in the other arrays it begins: pieces, receivers of the
operator, places, elements of the arriving light, in-entries.

| array | what it is |
| --- | --- |
| `asset.operator_*`, `.through_*` | by receiver (`_first`) the items: `_sender`, `_value`; the operator without free passage, and free passage |
| `asset.arrival_field_*`, `.arrival_laid_*` | the product `arrival_field` by element: of the field's light, and of what lines laid |
| `asset.in_measure`, `.out` | by in-entry its measure; by out-entry its measure, `phi`, `K nu / nu`, `r`, its own emission |
| `asset.private_measure` | what each private unknown holds under radiance 1 |
| `asset.place`, `.place_reals`, `.place_neighbour`, `.place_triangle` | first unknown, count, surface, first neighbour, first triangle; middle, u, v, normal, longer side, area |
| `asset.face_piece*`, `.face_polygon*` | the pieces of its faces: face, grid cell, first in-entry, first out-entry, first polygon; area; the polygons' corners in (s, t) |

**What an asset was put together from**, beside the cell's own part, and what stands beside its operator:

| array | what it is |
| --- | --- |
| `asset.turned_*`, `.turned_leaving` | the light that sharp surfaces turn, as items by receiver, before closed-in light is taken out and rings are summed; by in-entry the share of it that leaves |
| `asset.laid`, `.laid_out`, `.laid_by_lines` | the cell's own light as it is first laid: by private unknown, and of that what had an event before; by out-entry; by asset whether its lamp's lines laid it (all of it is scattered then) |
| `asset.light`, `.light_out` | the same settled: by private unknown, and of that what had an event since; by out-entry in three parts by history |
| `asset.ring`, `.ring_unknown`, `.ring_sum` | a ring: asset, channel, first unknown, first sum; its unknowns; its sums, row by row |
| `asset.face_neighbour*` | by piece of a face (`_first`) the neighbours, and the length of the edge |

## How a formula cell's part was made

Every asset's cell is expressed once more, on the same entries, and leaves its tables (`FormulaTables`); it is the same making, so the
numbers are the asset's to the bit. Of alike cells it is the one that made the asset: another's place differs by a rounding, some of
its lines pass the other side of an edge, and its operator differs by up to some 1e-4 of its sum.

An *element* is an in-entry, or a leaving state after them; a *destination* an arriving state, or an out-entry after them. All are the
cell's own numbers. `formula.header`, by asset: in-entries, states, then where in the other arrays it begins: elements, parts, pairs,
arrivals, states; the cell that made it.

| array | a row |
| --- | --- |
| `formula.element`, `.element_reals` | how many times as many places and directions a side its lines have in the end (above 1: it asked for more); its part of the table. Its measure, the shares of the sink and of the loss |
| `formula.part` | asset, rounds of the balance |
| `formula.slot_*` | by element (`_first`) its transfers: `_to` the destination; `_reals` the weight of its lines there, the share handed out |
| `formula.pair`, `.pair_weight` | a stretch of a line between two ends: the element whose line found it, the line's number there (-1: it leaves below its own surface), the element, the destination (-1: the sink). Its reverse has the same weight and is not written |
| `formula.arrival`, `.arrival_reals` | what arrives at a surface: found by which element, arriving state, piece, side, patch, the piece it left (-1: none, or it came in by a face), whether from an in-entry; point, direction of travel, length of the stretch, weight |
| `formula.state`, `.state_reals` | by arriving state its patch and the leaving state that is its reverse; the weight that arrived from in-entries and from inside, the share of the former that goes on by lines |
| `formula.matrix_entries_*`, `.matrix_inside_*` | by arriving state (`_first`) the material's matrix for the light from in-entries, and from inside: `_to` the leaving state, `_share` |

## The questions

| question | asked | answered |
| --- | --- | --- |
| `ask.meet`: a line to a cell | `.in`: cell, start (0 enters, 1 inside, 2 leaves), carries (0 light, 1 radiance), face, channel, rows wanted, key (2), handle. `.in_reals`: st, origin, direction, weight, the handle's, the beam's u, v and their growth | `.out`: kind (0 passes, 1 event, 2 emits, 3 ended), face, key of what was met (2), side, lines, patch, place, chart, items of the segment's row, flags (1 value, 2 plain row, 4 directional row, 8 repeats, 16 drawn, 32 front side only), handle. `.out_reals`: distance, st, point, direction, weight, value, radiance, unresolved, geometric and shading normal, the patch's area, the handle's |
| its row | | `ask.meet.row` by line (`_first`): 16 x the set's kind + its number, index, whether it is the light that arrives; `.row_weight` |
| its terms | | `ask.meet.term` by line (`_first`): direction, weight |
| `ask.lines`: an event's line | `.in`: cell, slot, handle. `.in_reals`: the handle's, two numbers | `.out`: origin, direction, weight, density |
| `ask.response`: an event toward a list | `.list`: cell, slot (-1: `kernel`), handle, first target, whether the cell gave one. `.toward`, `.is_point` | `.out`: value, density |
| `ask.respond`: the same by `kernels` | `.list`: cell, handle, first direction. `.toward` | `.out`: value |
| `ask.pass`: a connection | `.in`: the first cell asked, the planes its two ends stand on, how many cells the frame asked. `.in_reals`: origin, direction (world), length | `.out`: the share let through by all regions' cells |
| `ask.reach`: a line through the world to its first event | `.in`: the cell and the piece it leaves (-1: from the eye), key. `.in_reals`: origin, direction (world) | `.out`: kind (0: it left the world), cell, piece, side, cells passed, whether the work budget ended it. `.out_reals`: distance, point |
| `ask.table`: `ask.meet` to the cells taken as tables | the same lines | what `rays_from_field` answers for the cell's operator as the framework builds it |

**A connection.** The read asks only the cells whose answer it does not know from its lamps' maps, so the product of what it
got is not what the world lets through. The segment is therefore asked of every region's cell when it is written. The plane
of an end is that of the piece that holds the point within the length by which a cell's `transmit` takes a piece's plane to
hold the segment's end; the nearest, where several do.

**A table.** `table.cell`: the cell, its in- and out-entries, its first piece, its first column. `table.column_*`: by in-entry the
out-entries it reaches with their values; `table.face_*`: the pieces, as an asset's.

What is not written: a medium's boxes, the charts of the solved light, the lamps and the sky. A region that a medium fills is refused.
