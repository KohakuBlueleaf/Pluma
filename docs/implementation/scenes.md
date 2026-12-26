# 10. Scenes, from plain to hard

The scenes that the stages are built and judged on, each made so that one thing is hard in it. The names
to type and what a scene file holds are in [`scenes.md`](../scenes.md). The first set:

1. A closed room (six slab cells), one emitting panel lying in the ceiling's face.
2. A box standing on the floor (its bottom in the floor cell's top face: a sealed contact).
3. A sphere resting on the floor (a tight region; the surface far from the faces in places,
   touching them in others).
4. Two rooms with a wall between and a door.
5. One wall that passes through two cells (clipped content), and a box whose region is turned
   by 30 degrees against the floor's bins.

The second set, the scenes on which faults were hunted (diffuse and emitting only; a room is
slab cells, every object a tight region of its own, a wall with a door or a slit one region a
part): a lamp as large as the ceiling over a box and a ball; a very small bright lamp (hard
shadows); two lamps and a slim pillar; staggered steps under an overhanging slab; a wall with
a floor-to-ceiling slit before a narrow lamp; three rooms in a row lit through two doorways;
an emitting box standing on the floor; a room open to a constant environment with no lamp.

## 10.1 The scene kit's scenes

Scenes of the kit's own descriptions (sizes, colours, lamps and cameras as data), cut as the kit
cuts and made of this repository's parts (`scene/kit/`): a wall, floor or ceiling is a slab, a
closed box that is its own box region; a wall with an opening is cut into slabs around it; an object
is in the box round it grown by 2 cm on every side but its bottom (standing) or on every side
(floating); a lamp is a rectangle 2 mm under the ceiling in a 2 cm box touching it, of radiance
emission / pi where the kit gives an exitance. A kit diffuse surface is a Lambert surface of rho the
base colour; its metal of roughness 0 a mirror of rho the colour; its emitter has rho 0.

Balls are tessellated 96 x 192 and carry the sphere's own normal at every corner (a ball is a smooth
surface: 13.4); a camera's field of view is the kit's vertical one, the horizontal one follows the
picture's aspect.

Scenes: mat_diffuse (the stage with a box, a ball and a drum), contact_stage, cell_contact (blocks
sharing faces), cell_turned (an oriented box region), cell_motion_a and _b, cell_motion_free_a and
_b (the two poses of a move, each a static scene), env_constant, blog_mirror, blog_bleed,
blog_nextroom, blog_swap_room, blog_readout_room.

The scenes of the metallic-roughness surface (13.1) are cut the same way: mat_plastic, mat_metal,
mat_rough_row, cell_instances (and cell_instances_unique: the same surfaces; the kit's two differ in
how the host shares an operator), blog_phen_metal, blog_phen_mixed, blog_ladder; tex_base has the
textures of 1.2's reader on its surfaces; light_rect an emitting rectangle in a cell of its own.

A base colour channel of 1 in the kit's description is taken as 0.99 (a base colour is below 1).

The scenes of opacity, the clear coat and the normal map are written by the kit as glTF files and
read by the reader (1.2), so that what the reader fills is what the scene holds:

- opacity_leaf (a card of alphaMode MASK in front of a ball, its texture an ellipse with a vein and
  alpha 0 outside).
- opacity_pane (a BLEND pane, alpha 0.4, in front of the trio).
- coat_ball (a red base under a coat of factor 1, a blue base under a coat whose factor is a checker
  texture).
- normal_plate (a plate with a normal map of tiles and a TANGENT attribute, and a second without
  tangents).

The four complex scenes (`scene/kit/complex/kit_reading_room.cpp`, `kit_arcade.cpp`,
`kit_workshop.cpp`, `scene/kit/props.cpp`: the shapes are this repository's own, written from the
sizes and profiles of the kit's descriptions, the textures its own patterns with the kit's colours
and scales; a textured material's picture is divided by its largest value a channel and the base
colour factor is that value, so that the albedo bound is the colour's):

- reading_room (two rooms, a window in the west wall and a doorway in the partition cut into slabs;
  a table, five chairs, a glass vase and a metal bowl with fruit, two shelves with books in rows and
  jars, an armchair, a side table, a table lamp whose bulb is the emitter, a rug, two paintings; the
  sun through the window as a directional lamp and a sky map of 512 x 256 pixels; the floor carries
  a plank normal map: its data is read, the kind's event for it is built separately from the scene).
- arcade (a gallery behind nine fluted columns and eight arches, urns on plinths with a coated
  glaze, benches, two glass orbs on pedestals, the low sun and the sky map; 1.39 million triangles
  in 38 regions).
- workshop (a closed room, a bench with tools, a copper pot and green glass bottles with an
  attenuation colour, a pegboard of alphaMode MASK, a wall shelf with jars and bottles and a glowing
  strip, crates, two stools, a pendant, a spot light over the bench, an area lamp as the skylight;
  the brick walls carry a tile normal map; the glass bottles, the strip and the pegboard touch
  exactly what carries them).
- blog_contract_room (the cell contract's toy room; the water is a closed body of glass of index
  1.33 between the basin's boards whose top is a height surface of two sines, a 64 x 64 grid with
  vertex normals from the height's gradient (`Kit::height_body`); the body floats a millimetre off
  the boards on every side, since glass in exact contact with a diffuse board is a contact the path
  tracer does not cross; the fog cell that holds a cube, optical thickness 1 across, albedo .9,
  isotropic, stands between the mirror and the basin).

The exact-contact scenes touch_glass, touch_emit and touch_mask (`touching` in
`scene/kit/glass_contact_scenes.cpp`): a closed room of 1 m with one lamp panel and one pair of
contents that touch or stand a gap apart (a glass block on a diffuse pedestal, an emitting slab
under a diffuse board, a card with an opacity mask in front of the back wall), each with the gap 0
(suffix _g0), 1e-3 (_g3) and 1e-5 (_g5) of the room's unit.

The glass scenes (13.2), in the kit's cutting with clear glass of base colour .99 (a channel of 1 is
refused as a base colour) and index 1.5: mat_glass_solid (a ball, a block and a ball tinted by an
attenuation colour over a striped board), contact_plate (index 1, on the floor) and
contact_plate_lifted (0.05 above it), the gs_ scenes of glass touching glass, a diffuse box or a
mirror in a plane (gs_block, gs_plate, gs_glass_stack, gs_glass_beside, gs_glass_by_box,
gs_mirror_cell, gs_glass_wall), a block lifted off the floor by 1e-5, 1e-3 and 1e-2 of its size
(gs_block_lifted, gs_block_lifted2, gs_block_lifted3), gs_ball_near, blog_spheres and
blog_phen_spheres.

A glass body that rests on a surface in the plane of one of its faces is the settled case (2) of
13.2: its reference shows what the law gives there (a resting plate is dark).

The thin-walled glass of mat_glass_thin (a sheet of no thickness: one interface pair, the line goes
on straight) is an open sheet, which 13.2 refuses until it has its own law.

The fault page's second group, in `scene/rooms/fault_page_rooms.cpp`: glint_ball (a rough metal ball
under a small lamp over a diffuse floor), mirror_patch (a mirror throwing a patch of light onto a
diffuse wall, a screen keeping the lamp's own light off it) and colour_balls_wall (coloured diffuse
balls 5 cm from a wall).

A name ending `.gltf` or `.glb` is that file with its regions file (1.2).

## The toy scenes

They are in `src/scene/toy/`, have `toy_` names and are run by `read_scene` and `read_bench` like
any scene. Each is a few surfaces whose right answer is known in closed form, and the closed form is
written beside the scene that has it and printed by the programs as the expected values (the bench
prints them again above its table).

- `toy_uniform` (a closed box whose every wall emits and reflects: every patch reads e / (1 - rho)).
- `toy_ramp` (a strip whose base colour is a linear texture under a sun: a linear ramp).
- `toy_narrow_beam` and `toy_identity_10` (a spot beam narrower than a patch laid across a patch
  seam, and the same beam through ten empty cells: the flux I 2 pi (1 - cos alpha), the centroid on
  the axis and the mean squared distance d^2 (1 - cos alpha) / cos alpha, unchanged by the identity
  interfaces).
- `toy_corner_layers` (a floor, a wall and a layer behind it: the floor's first-bounce radiance
  rho_F L_B F(s), F the view factor of the finite wall, with no colour of the layer, and an upper
  end first / (1 - rho_B rho_F / 4) for all the bounces).
- `toy_two_sheets` and `toy_two_sheets_mirror` (two partly covered sheets, plain black Lambert
  surfaces that only cover, before a lamp: the direct coefficient (1 - .25)(1 - .5) = .375, exactly
  what the picture holds.

  And in the mirror scene the irradiance at P by a lamp on the floor through a mirror and the sheets
  twice, plus the floor -> mirror -> floor trips, as a series closed by quadrature with the sheets'
  exact crossings: the first term 0.0025188, all trips 0.0026643).
- `toy_occluders_none|slits|overlap|small_lamp` (an area lamp over a floor under plates: the
  irradiance fraction at three named floor points, the lamp's lit part (its area less the union of
  the plates' intervals projected on the lamp's plane) weighted by h^2 / (h^2 + d^2)^2 over the
  whole lamp's, by a written quadrature, with the area fraction beside it).
- `toy_fog_slab` and `toy_fog_sheet` (a fog path with a closed clear glass slab, exp(-sigma (D -
  L)), or a thin sheet, exp(-sigma D)).
- `toy_black_channel` (a wall of base colour (0, x, x) beside an emitting black patch: the red
  channel is exactly 0, the patch exactly its emission).

Every toy scene also MEASURES its expected lines in the picture the read wrote (`toy_measured`):

- A radiance at a named point is the mean of the pixels lying wholly on the measured face (a pixel
  whose footprint reaches outside the face sees something else), each weighted by the share of its
  footprint inside a small window of the point, and a pixel wider than the window is no measure of
  the point (the line is n/a, with the footprint and the window in its note).
- A flux, a centroid and a mean squared distance on a lit face are sums over the pixels that see the
  face of E = pi L / rho times the area each covers (the camera's geometry and a known plane: no ray
  is traced).

`read_scene` and `read_bench` print `measured NAME = value expected value relative difference` and a
last line `toy NAME: worst relative difference X at LINE`: numbers only, no threshold; a band (the
corner's first bounce and all bounces) is judged by whether the measured value lies between its
ends.

The camera of `look_at` looking exactly along the world's y axis (the cross product with +y is
exactly zero) takes -z (looking down) or +z (looking up) as the second reference, so that its right
is +x.

The frame keys `handon=none|bound|point` and `deposit=footprint|hit|weights` (the exits' hand-on
weight; how the formula kind spreads a line's light over the patches) are in the programs' key
table, and every stage of the programs prints one flushed line when it begins, with the seconds
since the program started.
