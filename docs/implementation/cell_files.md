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
| `scene.material_cover`, `.material_more` | the texture whose alpha is the cover's; the normal map's scale, the cover's cutoff, the base colour's alpha |
| `scene.tangents` | by triangle three directions, their three signs (0: none given) |
| `scene.texture`, `.texel` | width, height, channels, wrap u, wrap v, nearest, first texel; a texel's bytes in one word |
| `law.*` | the tables of the metallic-roughness law and of what a coat leaves of each lobe (`materials.md`), by node |

**What a cell looks an event up in** (`content.*`), for the cells the frame asked for. Cells that share an asset have the patches of the
cell it was made from. `content.cell`: where its planes,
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

## The sky

`sky.size`, `sky.pixel`: width and height, the radiance by pixel of polar angle and azimuth (an even sky is one pixel);
`sky.sun`: direction, irradiance, half angle.

| array | a row |
| --- | --- |
| `frame.sky_source` | the sky's cell, the sun's (-1), whether that has a disc |
| `frame.sky_part`, `.sky_fine`, `.sky_seen_grid` | the grid the groups ask by, the one they note light on, the one the solve's view is told on (`_size`: rows, columns); a part's share, solid angle, middle, moments (by channel) |
| `frame.sky_square`, `_reals`, `_edge` | a square of the first: rows, columns, the four inside; middle, reach, share, moments; its polygon of directions (world) |
| `frame.group_sky`, `_reals` | asked, the sun (0 part, 1 whole, 2 hidden), its trial, where in the next four the group begins, events; the share in front |
| `frame.group_sky_whole`, `_open`, `_found`, `_looked` | squares; a fine part and its share; a fine part, the lines there, those that came through |
| `frame.group_rest_trial` | beside `group_rest`: 0 not tried, 1 even, 2 few events, 3 beside an edge, 4 an edge |
| `frame.sky_seen_cell`, `_reals` | an event's cell, its lattice of places (3), its first place in `sky_seen_first`; low corner, places a length (3), least open |
| `frame.sky_seen_part`, `_light` | by place the parts, and what comes from each |
| `frame.sky_draw`, `_reals` | event, kind (0 by squares, 1 along its own law, 2 what is left beside the closed form, 3 by the sky's law, 4 through a narrow lobe), whether a line went, whether it was stopped; direction (world), how often draws come there, the light |
| `frame.sky_event`, `_reals` | event, the draws of the first three kinds in their order 0, 2, 1; light in closed form, all |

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
| `asset.turned_incident_*` | by private unknown what they turn onto it before the response, from the in-entries: no unknown holds it, `arrival_laid` reads it |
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

## The blocks of the assets, and what a frame made

Of the fused read (`by=fused`): the last frame's region, what its sources laid, its demand and its light. With these another
program drives the light and the last waves of the demand by itself and holds every wave and every unknown against them.

**Between the blocks of an asset** (`gaze.md` 13). A *tree* is -1 the in-entries, -2 the out-entries, else a private set. A node
has one *square* a direction of its places, numbered on through the tree; a node without parent is a root.

| array | a row |
| --- | --- |
| `asset.level_tree` | asset, tree, then where in the next three it begins |
| `asset.level_node` | level, parent, face or surface, first square, squares, number of its first square among those of its level |
| `asset.level_square` | measure of its unknowns together, the share of each where a channel has no measure; of out-entries what leaves reflected and what passes under radiance 1 |
| `asset.level_unknown` | the unknown of the tree, its place (a node of level 0), its direction |
| `asset.level_table` | asset, tree of the rows, tree of the columns, level of each, first column, 1: free passage |
| `asset.level_column`, `.level_row`, `.level_value` | by column (a square of its level, in their order; one more ends the table) where its items begin; an item's row (a square of the tree) and value |

Only the tables that the region's cells by blocks are put together from are written.

**The region.** Its cells stand in the order they joined, and their unknowns in one run, each cell's as its asset's. Two colours
of a demand or of light: what is reflected (or arrives, or is private) and, of an out-entry, what goes through.

| array | a row |
| --- | --- |
| `frame.header` | cells, waves of demand, the first of the waves that change nothing of the region any more, waves of light, the most waves, whether the history is kept, width, height, the key (2), the events after which a line ends |
| `frame.header_reals` | the price at the start, at the end, at that wave; the share that may be held; B; what was held; the bounds of what was on its way, of demand and of light; `solve_stop`; the angle of a pixel for telling apart; the camera's field of view; the eye; the camera's position, forward, up |
| `frame.open_node` | a node that is open |
| `frame.region_cell` | cell, asset, first unknown, the wave it joined in, whether it goes by unknown, whether sources laid light on it, whether of that only ends of lines read some, whether light reached it |
| `frame.region_cut` | cell's place, tree, a node that stands |
| `frame.region_asked` | cell's place, face |
| `frame.region_row` | cell's place, the first in-entry of its block, how it takes what comes through (0 nothing, 1 lines, 2 the field) |
| `frame.region_item`, `.region_item_weight` | by row (`frame.region_row_first`): the place of the cell it reads, the unknown of it, how: 0 what an out-entry reflects, 1 that and what goes through, 2 the row of a line's end, 3 the same of an in-entry that reads also what crossed it, 4 what sources laid before the response |
| `frame.region_held`, `.region_held_reals` | a cell that is not in the solve: cell, whether it is open, whether it is a node; what came to the whole of it in that wave, what it holds, what closing it costs those who see it in part. An item reads it as -2 - its place, unknown -1, the weight times the unknown's measure |
| `frame.laid` | by unknown: the light laid; of an in-entry what of it passes on in the field; what crossed an in-entry, or lay on a private unknown before the response |
| `frame.laid_apart` | by unknown, for each of the three histories the first two of these |
| `frame.wave`, `.wave_reals` | a wave of demand: cells gone over, joined, faces asked, cells that began again, whether the region changed, the shortest window that proves something (0: none), products (2); price, the window's ratio, what is held with its bound (-1: not asked) |
| `frame.wave_from` | by unknown: what comes in the first of the last waves, and what is held with it, two colours each |
| `frame.wave_own` | by unknown: the demand that the measurement itself lays there |
| `frame.wave_demand` | by unknown: the demand at the end |
| `frame.light_wave`, `.light_wave_reals` | a wave of light: cells, unknowns, of them those still changing, the window that decides (0: none), unknowns closed after it, products (2); the window's ratio, the bound of what is left out |
| `frame.light`, `frame.light_apart` | by unknown: the light at the end; of what arrives its three histories |

*(2)*: a whole number of 64 bits in two columns, its low half first.

**A world without a tree of scales, or a region found all at once** (`apart=all`, as in `quality=fast`): `frame.open_node`,
`frame.wave` and `frame.region_held` have no rows, for no node is open, no wave of demand is told and no state is kept.
`frame.wave_from` is zero, and in the header the first of the last waves is 0 with the price at the end.

## What the read did

Of the fused Flight read (`reader=flight`), its first repetition, whole: every event, line, draw and pixel. From these arrays alone
every pixel's light before the calibration follows, as the sum of `.event_met_light`, the lamps', the scattered light and what the
lines read, each times its share. A *weight's row* `NAME_first`, `NAME`, `NAME_weight` is a list of (16 x the set's kind + its number,
index) with the weights.

**The camera's events**, pixel by pixel.

| array | a row |
| --- | --- |
| `frame.event` | pixel, cell, side, patch, slots, chart, flags (1 nothing stands before it, 2 it reads the scattered light by patch, else the Ray rule serves it, 4 its front side only, 8 a side of squares), answers and events so far, lines of a lobe that it is one of, group, slots whose lamps are asked, the piece's key (2), the handle, the key of its line (2) |
| `frame.event_reals` | the handle's; point (world, then the cell's), weight, share of the camera's line, least density of its slots, geometric and shading normal, the way from the camera, the gain of the branches drawn |
| `frame.event_row` | by event its weights' row |
| `frame.event_scattered` | by event the scattered light read there, for a line of the weight beside it |
| `frame.event_met`, `.event_met_light` | light that a camera's line met itself: the pixel; the light, its share in it |

**What the events of a tile know together** (`readers.md` 7.1).

| array | a row |
| --- | --- |
| `frame.group` | cell, tile, events, where in the next three it begins |
| `frame.group_reals` | point, normal, u, v (world), the rectangle's low and high end along u and v |
| `frame.group_whole`, `.group_rest`, `.group_image` | a lamp's cell; a branch of the index, its lamp's cell (-1: more than one), whether the cell's faces saw it; a mirror and the lamp in it |
| `frame.lamp_root`, `.lamp_branch`, `.lamp_branch_reals` | the index: its root; two branches, the lamp's cell, lamps in it; box, box of what shines itself, power, radiance, what is sent on |
| `frame.lamp_flat`, `.lamp_flat_reals`, `.lamp_flat_corner` | a polygon of a lamp whose polygons are all its light: cell; normal, radiance (world); its corners (`.lamp_flat_first`) |
| `frame.lamp_seen` | cell, a lamp that its faces saw |
| `frame.mirror`, `.mirror_reals`, `.mirror_corner` | a flat mirror's side: cell; normal, reflectance (world); its corners (`.mirror_first`) |
| `world.emitter`, `.emitter_reals` | cell, whether its cover varies; three corners, normal, radiance, in the order its `toward` picks among them |

**The lines and the draws.**

| array | a row |
| --- | --- |
| `frame.t_line` | event, the line it branched from (-1: the event), marks (1 of an event's lattice, 2 it calibrates, 4 past a broad event, 8 it collects what was turned, 16 its event was in doubt), the cell it leaves, its end (0 nothing, 1 an event, 2 emission, 3 the world), there the cell, side, key (2), weights that the cell wrote, weights kept |
| `frame.t_line_reals` | origin, direction (world), weight, the end's point (world), what its share of the line before it is over |
| `frame.t_line_light`, `frame.t_row` | by line the light it met; the row at its end |
| `frame.d_draw`, `.d_draw_reals` | event, kind (0 a near lamp, 1 one in part, 2 the image of one), the lamp's cell or the image's place in the group's list, whether something stood in the way; the point's two numbers, the chance, the light for a weight of 1 |
| `frame.d_lamps`, `.d_lamps_reals` | event, draws, near lamps; the light of the lamps seen whole, of all, the irradiance of the former, the sum of what the drawn may bring, of that at those the faces saw |

**The light where it is read.**

| array | a row |
| --- | --- |
| `frame.value_arriving`, `.value_open` | by cell (`_first`) and arriving state: the scattered light, all light; whether the former is open |
| `frame.unfound_arriving`, `.unfound_leaving` | by the states of `value_arriving` and `value_leaving`: the light that no line of an event finds ([`read_halves.md`](../read_halves.md) 3a), before the material and after it |
| `frame.unfound_first_of_cell`, `.unfound_first`, `.unfound_place`, `_reals` | its places: by cell where its patches begin in the second; by patch (and one more) the first place; by place whether it is a direction, whether it turns; where from, at, turn (3), the part of the patch's strength up to it, its strength |
| `frame.value_leaving` | by cell and leaving state the light that lines laid on a side of squares: what of it had scattered before, and all of it |
| `asset.chart_patch`, `.chart_beside` | by asset (`asset.chart_patch_first`) and patch: chart (-1: none), surface, whether nothing can light it; the patches beside it (`asset.chart_beside_first`) |
| `frame.value_chart`, `.value_chart_reals` | a chart that was read: cell, number, first node, the lattice's low end (3), its size (3); spacing, origin of the polynomials |
| `frame.value_chart_state`, `.value_chart_node` | chart, an arriving state it holds; by node mass, centre, mean, limit (by channel), gradient (by axis and channel) |
| `frame.value_chart_knot`, `_reals` | where a chart is stretched: chart, axis; place, coordinate |
| `frame.value_receiver`, `.value_receiver_reals` | by pixel: cell (-1: it calibrates nothing), chart, whether open; place in the cell, surface it stands for, scattered light by patch and by its line, the pixel's light before and after |
| `frame.value_node`, `.value_node_response` | a node of the calibration: cell, chart, place in the lattice (3); its relative correction |
| `frame.value_pitch`, `.value_stretched`, `.value_stretched_knot` | by cell the spacing of those nodes; a stretched chart: cell, number; its knots: which, axis (`_reals`: place, coordinate) |

A medium's row on a camera's way, and what a line of the Ray rule meets past its first broad event, are not written.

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

What is not written: a medium's boxes; of a frame the lines of its looks and sources, the sky and the emission its rows met. A region that a medium fills is refused.
