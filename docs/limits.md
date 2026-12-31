# Limits

What is not built, what is refused by name, and what is known not to work as it should, as the program of this release
stands. The aim of the first version is a
clear, workable rendering and its mathematical meaning: this page says plainly where the pictures
and the code fall short of it. Each item is a plain statement of what is so; a number is from the run named with it, and
a number marked "from a record" was measured on an earlier version of the program and not run again.

## Not built

Each of these is a refusal the code makes where it is met.

- **Materials.** A transmitting surface that is neither the smooth nor the frosted dielectric is refused
  (`cpp/src/frontend/triangles/surface/surface_event.cpp`); a clear coat over a mirror or over a dielectric is refused (the
  same file). Of the reference tracers `render_control` renders the frosted dielectric (`frosted_control` measures it);
  its realisation on NVIDIA GPUs (`render_control_optix`) refuses it, and so does the traced estimator through the cells
  (`render_traced`, `render_reference`).
- **Media.** A medium that emits is refused by the formula kind (`formula_cell.cpp`: "the medium emits"); the
  line-built kind has it, in the picture's lines and in the solve (`implementation/unified_cell.md` 5.2, "The medium's emission").
  Three things are without it: the gaze refuses the scene (a collision of the line-built kind writes no row), the kind
  of cell that is a medium alone (`frontend/medium`, made by the program `fog_kind`) has no source, and the reference
  path tracer's light particles do not start in an emitting medium. In the line-built kind the read's paths go on
  through the medium by lines, so a cap on its events (`me`) takes light where glass stands in a fog: with 8 of them 4 to
  10 % through a glass ball, by colour, and .7 % at the most without one, the default.
  In the formula kind a box of the medium that an open surface cuts (a plate, a thin sheet: no closed solid) has one
  state on both sides of it, so light collided above a plate is scattered under it too. In a cell 2.45 high with .05 of
  fog under its plate and a sun above, the picture is 1.5 % too dark at 8 to 32 bins; with .001 under it, .05 % at 8
  bins and .6 % at 16. More bins remove it only once a box is thinner than the gap. The fog's light also arrives in the
  squares of direction: under an area lamp above such a cell 5 to 8 % are missing at `K=4`, 1 % at `K=8`.
- **Content shared between cells.** Stored sides inside a cell and their look-up, and instances sharing one operator
  beyond what the builder's cache shares by the equal numbers of the cell in its own frame; each would enter as one
  kind of cell or one module behind the contract, with its own identity.
- **Cutting found scenes.** A scene comes with its regions; cutting a found scene into cells is not part of the
  algorithm.
  What the cut must not do: let a cell, or a face that two cells share, lie on both sides of a thin wall that has sun or
  sky on one side and shade on the other. A face knows the light by the squares it is divided into, and a square that the
  wall crosses gives what falls on its outer part to its inner part too. It shows as an even, sky-coloured brightness in
  dark rooms, strongest at the wall's foot; more squares lessen it and do not remove it. In the scene Sponza without its
  outer walls the floor of the dark arcade was 2.0 to 3.7 times too bright by colour channel, and with squares half as
  wide still 1.2 to 1.9 times. The walls of a building that stands in the open therefore lie on the borders of cells.
- **A parallel source's lines.** The aim: the flux that every receiving face bin gets from a parallel source
  approaches the integral of the bin's projected measure, independent of any common rotation of the source's lattice.
  The first version only turns the lattice's two axes by a fixed irrational slope ([`transport_binding.md`](implementation/transport_binding.md)), which
  decorrelates a finite lattice from aligned thin strips and guarantees neither isotropy nor cover. The two forms that
  do not rest on an angle are not built: the beam cut against each bin's first visible support and shared by the
  measure of the intersection; and, where no geometry is lent, a uniformly random phase and azimuth per beam, which
  is invariant under rotation in distribution.

## Refused at load

- **glTF.** Sparse accessors, morph targets, vertex colours, skins, a required extension that is not read, a textured
  material on a primitive without texture coordinates, a file with no regions file. See `scenes.md`.
- **A surface the regions do not enclose.** A surface that lies in a region's face and looks into the region with no
  region across it has no owner, and the scene is refused at load ("owned by no cell: a surface in the empty space, or
  lying in a region's face and looking into the region with no region across"). The regions of a scene must enclose its
  content.
- **Surfaces given twice, regions that overlap.** Two surfaces in one plane that face the same way and overlap, and
  two regions that overlap in a volume, are refused by the ownership check (`cpp/src/frontend/triangles/pieces/ownership.cpp`).

## What is known not to work as it should

- **Pictures against the reference.** The table of `results.md` (the eighteen at 1920 x 1080 against 4096 samples of
  path tracing) is the account. Four are visibly off in the mean: the slit is 4.5 % too bright, the four spheres are 3.1 % too dark, the three
  rooms 2.4 % and the row of mirror balls 2.2 %. The slit, the four spheres and the row of
  mirror balls also have the largest block errors. At native pixels the rest is grain: the penumbra of an area lamp's shadow is
  speckle with a harder edge where the reference is smooth. The slit is as bright with Ray and with Field, so its cause is in
  the field; it is not located.
- **Glass.** The chain of events inside a glass body has no weight to derive its cut from: a reflection beyond the
  critical angle carries 1, and a line trapped in glass ends by a named work budget with its weight booked as
  unresolved (`implementation/materials.md` 13.2, "The budget of a trapped line"). The camera's walk and the read thin sharp
  branches of low weight with compensation (a survivor carries 1/p): the rule is in [`transport_binding.md`](implementation/transport_binding.md), "Direction
  continuity and sampled branches"; it is a compensation relative to the finite, cut walk.
  A proof that a closed class of events cannot reach its exit, or a periodic sum over it, is not
  built. In the pictures, the plate of glass lying on a floor (`gs_plate` at 240 x 135, `read_scene` at its defaults)
  shows a dense grain on the plate's top where the glass touches the surface under it (seen in the run of this page).
- **Glossy metal that faces a pane or a mirror and is itself lit by a sun.** In one test (metal of base .8 and roughness .2, a pane over half
  of it, the camera on the flank of the lobe) Ray is 113.2 +- 1.0 % of the first light, the mean of twelve streams, where a sum by hand gives
  about 109.4 % and a little more for further round trips: some 3 % too bright, in specks. The light no line finds (`read_halves.md` 3a) agrees
  there with the sum by hand; what is left lies with the camera's own lines, from the metal by the pane to the metal and from there to the sun. Whether they
  count something twice or the sum lacks a path is open.
- **The shared reflectance tables.** The metallic-roughness law's budgets are read from tables shared by all materials,
  with nodes at `cos = (i/47)^2` and `roughness = (j/47)^2`, interpolated. Against a fine quadrature of the law's own
  integral (`breport=1 bfine=512` on `coat_ball`, `mat_metal`, `blog_phen_metal`, `mat_plastic`, run for this page) a
  lobe's budget differs by up to 2.1e-3 absolute (a ratio of 0.9997 to 1.0026). This is a stated limit of the first
  version; it is not refined.
- **The texture of a side with a law.** A patch that reflects evenly takes its reflectance from points of its own; one whose
  response depends on the direction (a varnish, a gloss) still takes its base colour where the lines meet it, so with
  one line a side a coarse texture is met at few places: the polished floor of `reading_room` reflects 2.3 % less
  and the ground of `arcade` 2.5 % less than with four lines a side. The law is linear in the base colour, so its two
  parts could be summed apart and the patch's own mean put in at the end, for twice the sums at every arrival; that is not built.
- **Light lost where a cell's lines are few.** Most of the light that a cell's tables still lose after their balance (85 to
  98 % of it in five scenes, 73 % in `blog_spheres`) is the lines' and not the balance's: only more lines bring it back.
- **Under a coat.** The base's budgets under a clear coat are capped where the tables' interpolation passes the law's
  bound: the interpolation put the sum of the coat's lobe and the base's budgets above 1 by up to 4e-5 where the base
  albedo is 1 (a white metal under a full coat at a grazing arrival), so the base's budgets are scaled to the room the
  coat leaves (`cpp/src/material/gltf.cpp`, in the code's own comment). It is the one place a budget is the table's
  estimate capped.
- **The diffuse-point certificate.** The certificate that an event is a plain diffuse surface point
  (`DIFFUSE_SURFACE_POINT`, key `certify`) is given only where the law's normal is the side's: a smooth-shaded
  (interpolated-normal) surface gets none, and neither does a mirror, a glossy or metallic or glass surface, a coat, a
  partial coverage, an emitter, a texture, a normal map or the back of a one-sided surface
  (`cpp/src/frontend/formula/formula_certificate.hpp`, the reasons listed there). The scenes `cert_mixed`, `cert_sheet`,
  `cert_zero` and `cert_close` hold one class each. The ability `DIFFUSE_SUPPORT`, which `gather=angular` uses,
  is given the same way: untextured uniform opaque diffuse surfaces only.
- **The solved light against particles** (`solve_truth`, the total flux leaving the cells' faces, the model over light
  particles; run for this page). Within 1.1 % in the scenes run for this page (`two_boxes` 1.0001, `slit` 1.0011,
  `blog_bleed` 0.9896) except `toy_two_sheets` 0.971, `toy_two_sheets_mirror` 0.963, `toy_occluders_small_lamp` 0.984
  and `mat_glass_solid` 0.989 (the ratio over the faces' out-flux, the row `TOTAL, field + rays`). `arcade` was 0.973
  (from a record; too long to run again here). The ratio is 1 in the total; how it is divided differs: for `slit` the
  flux-weighted deviation over the faces is 3.1 % while the total agrees to 0.1 %.
- **The toy scenes against their closed forms** (`results.md`). At the defaults every row is within 3 % of its closed form, except in two
  scenes. The floor of `toy_corner_layers` is longer than its bins can follow at `n = 8`, and reads one average where the
  light falls off; at `n = 16` its red rows lie within their bounds and the others within 5 % of them. In
  `toy_two_sheets_mirror` the light comes by way of a small mirror that few continuations find at `g = 2`, and the value is far
  too low; it approaches the closed form as `g` and `reps` grow.
- **Sources as rays.** `sources=rays` (the comparison setting, every source carried as rays) does not finish on
  `big_lamp` within 2400 s (from a record), and on `slit` it ends out of memory at the lamp end under a
  25 GB limit (from a record).
- **The edge of a surface that lies in a cell's face.** A line of the tables that starts exactly on such an edge, or on
  the border of the piece of the face that the surface is cut by, is given to the surface or to the opening beside it by
  the rounding of a half-open test, and the cell's own answer to the same line can say the other. Given to the other owner
  these lines move the light of the picture by at most 5e-5 of itself (`workshop` and `reading_room` at 480 x 270).
- **Slivers of a cell's face.** Where rounding leaves a sliver between the polygons that a face is cut into, it gets an
  entry point of its own although it weighs nothing: 14 % of the entry points of `workshop` and 8 % of those of
  `reading_room` weigh under 1e-4 of the largest of their entry. Their lines cost .5 and 1 % of the first frame's wall
  clock time (2 % of the processors' seconds); without them the light of the picture moves by 3e-5 of itself. They stay.
- **Single precision.** Single precision is the type of use: a program runs in it with no option and no numerics file,
  and the thresholds that guard rounding are formulas of the type's epsilon (`cpp/src/core/numerics.cpp`;
  `cpp/configs/numerics_fp32.txt` is them as a file). Every sum of the algorithm is single too; a long one, or one whose
  terms differ widely in size, keeps its rounding error beside it (`cpp/include/bolt/core/sum.hpp`), and a difference is
  taken term by term before it is summed. The thresholds are not tuned for a scene: a scene whose cutting or ownership
  check is refused at single precision is reported as refused, and nothing moves to double precision by itself (double
  precision is the research type, built only with `-DBOLT_RESEARCH_FP64=ON` and run with `--dtype=fp64`). The
  plane-grouping tolerances (two surfaces in one plane), the tolerance of a surface lying in a region's face and the
  tolerances of a polygon's vertices (merged, on a line) are the rounding bounds of the quantities they test; the other
  thresholds that guard rounding are a stated convention (the square root of epsilon for the tolerances of geometric
  tests), supported only by the scenes that run with them. Run for this page at 160 x 90: single and double precision
  agree in the mean to 0.1 % on `blog_bleed` (0.04631 against 0.04636) and on `two_lamps` (0.11492 in both); the
  eighteen pictures of the gallery are the evidence that the scenes of the gallery run to the end in single precision.
  In a narrow rough lobe the law itself loses digits: a metal of roughness 0.15 has the albedo 0.8990 in single
  precision where double precision has 0.8995 (0.06 % darker), and its density adds up to 0.0005 less than it should
  (0.99891 against 0.99940, `rough_law` at the cosine 0.75), so that check fails there; at roughness 0.3 it passes.
- **Reproducibility.** The programs are not bit-reproducible from run to run: parallel sums are added in the threads'
  order. Two runs of `room` at 96 x 54 in single precision differ in the mean over the pixels by 3e-8 relative and in a
  pixel by at most 3e-7; 65 % of the values are equal. A comparison is within that, never bit for bit.

## The read-out

The read takes one solution and makes a picture of it; what the solution does not hold, no reader adds.

- **The default, Flight.** Its three shares leave three kinds of error. The first flight is grain in a penumbra, since
  a connection takes few samples of a lamp. The turned light is sparse bright points where a glass or a mirror focuses a lamp,
  since a continuation has to find that path; `g` and `reps` close both. The complement is smooth and can be too bright or too
  dark over a whole surface; the calibration by the lines corrects the mean over a node, and a soft shadow narrower than
  a node stays missing (the wall beside the vases of `arcade`). Where the complement is joined across patches it smooths a
  contact shadow too: the floor under the sofa of `reading_room` is too light at its edge.
- **A dark strip beside a cut.** Light that crosses a cut between two cells is handed over by piece of the face, even over the piece, so what a ledge
  just below the cut sends up the pillar on it arrives spread out: in the court of Sponza a strip of .14 m on a shaded pillar has a third of its scattered
  light at n 8 and two thirds at n 32. The calibration does not mend it, for it corrects the mean over a node, and that is nearly right there.
- **Clear glass at one line a side.** The table that a cell of the formula kind states for its first events loses light
  behind clear glass with one line a side (`lp`, `ld`): a pane that takes nothing gives out .990 of what arrives at n 4,
  K 4, .982 at n 8, K 4, .959 at n 4, K 8, and .973 where it is thick. With two lines a side it is .9999 or more in all
  four; the full solve and the gaze have the same table.
- **Where the calibration is weak.** It uses the receivers the camera sees directly. A narrow surface, or a surface seen
  only in a mirror, gives few samples or none, and keeps the field's own answer.
- **Patches of light and dark on small surfaces.** A surface that few of the builder's lines reach carries their scatter in its
  field (the box of `blog_mirror`). More samples of the read do not remove it; more builder directions do (`ld=2`).
- **The sky through an opening, by a full solve.** The gaze tells the read where the sky stands open, and the draws go
  there. A full solve knows it by whole direction squares only, so its read draws the sky by the sky's brightness
  alone: in a room with a window nearly all draws end on a wall, and the few that pass are bright points until `skyn`
  or `reps` is large.
- **The floor.** With more samples the error of 8 x 8 blocks settles at the precision of the field. Ray ends its lines one
  expansion later and settles a little lower; path tracing has no such floor.
- **The direction integrals** (`gather=rank`, `gather=angular`) integrate the whole hemisphere at every event. Neighbouring
  pixels repeat the same broad integral, so they cost many times Flight's segments for the same smooth light.
- **What it does not repair.** The scenes that are too bright or too dark in the mean (above) are so with every reader.
  The grain where glass touches a surface, and the unsteady value where few lines meet a small mirrored lamp, remain.

## The gaze

- **Whole areas flicker when the camera moves.** Every frame is solved from nothing, so its error is drawn anew. In an
  arcade of the scene Sponza lit by six lanterns, a camera that goes 2.2 mm a frame changes the error of areas wider
  than some 12 pixels by .085 levels of 255 with Quill (root mean square, the mean of 23 steps), .9 levels at the most
  in one place, and by .19 with Flight, 2.7 at the most. What is left with Quill comes from its places, which are chosen
  anew from the grid of the pixels, and from the solve. (These numbers are from before the lines to the
  lamps got numbers of their own, `gaze.md` 7: one connection more then gave nearly all of a face's another lamp.) Flight's comes nearly all from its calibration: a node of a surface is corrected by the lines of the
  pixels that see it, so other pixels give the whole node another correction. Without it .07 to .12 are left, but the
  error of the picture itself is more than twice as large. Correcting the nodes at fixed points of the surfaces instead,
  by 128 lines a node's box, was tried and is not built: in the arcade a step of 2.2 mm then moves the areas by .08 to
  .16 in place of .20 to .24. But in rooms where the light changes strongly within a node the picture gets worse
  (`reading_room` 1.6 levels in place of 1.2, `workshop` 1.5 in place of 1.3), and the error scatters twice as much from
  draw to draw.
- **A lamp that nothing met.** The solve takes the lamps that the looks and lines of its region came to or that are near a piece
  (`gaze.md` 7); any other gives no light in a frame that misses it. In a district that is .001 % of what the lamps' lines bring, in one 8
  times as large .021 % and at most .034 %. It would be more where a lamp lies behind a hole that is much smaller than the looks tell apart
  and is strong enough to matter there.
- **A bright thing that is small and no lamp.** Every piece has lines to every lamp met, and to nothing else: what a face gets from
  another lit surface comes by the lines of its looks, which go by direction and know nothing of what is bright. What these lines of one
  frame miss beside the lamps is .02 to .24 % of the light in five scenes (Sponza in the sun and by lanterns, the reading room, the
  arcade, a hall), under 1 % of the variance of a face's light. It would be as bad as it was with a small lamp where a surface is both small as seen from the face and far
  brighter than all else there: a sunlit room through a crack of a door. That case has not been measured.
- **Quill behind a board with holes.** A surface seen through small holes is .91 as bright as it should be (`workshop`, eight frames).
- **The scattered light is too dim in Sponza.** Many of its walls are not closed: behind their surfaces they are open. Measured in its
  arcade lit by six lanterns, 480 x 270, against the path tracer's scattered light, which is 1; the same four streams of random numbers in
  every row. "By patch" is what the solve brings to a surface itself, "one surface further" what lines from the pixel's surface find
  on the next one, then the picture as Quill and as Flight show it. "Whole" are faces that are not divided at the cuts
  (`implementation/interface.md`), 24 and 96 the squares a side of the raster that divides them: `quality=fast` and `normal` take 24,
  `fine` 96. All were made with the other counts of `normal`.

  | | | by patch | one surface further | Quill | Flight |
  |---|---|---|---|---|---|
  | grey copy | whole | .825 | .957 | .951 | .905 |
  | | 24 | .878 | .963 | .955 | .919 |
  | | 96 | .887 | .970 | .961 | .927 |
  | real colours | whole | .811 | .924 | .923 | .888 |
  | | 24 | .880 | .939 | .942 | .912 |
  | | 96 | .888 | .947 | .949 | .920 |

  The gain over whole faces is known to .3 to .5 points of 100. So 24 gives up .7 to .9 points of what 96 shows. With all their own
  counts, one stream in the real colours, `fast` goes from .918 to .936 with Quill and from .883 to .905 with Flight, `fine` from .926 to
  .960 and from .890 to .934.

  The prices of the two rasters in that scene, wall clock time on 48 threads for the same picture with a standing camera, Quill in the
  real colours and the other counts of `normal`:

  | | first frame | later frame | entries | most memory held |
  |---|---|---|---|---|
  | whole | 16.6 s | 4.1 s | 1.21 million | 9.4 GB |
  | 24 | +10 % | +5.5 % | +27 % | 10.5 GB |
  | 96 | +33 % | +11 % | +35 % | 11.8 GB |

  In `reading_room` the memory is 4.8 GB whole, and 3 % more at 24 and 4 % more at 96.

  What is left is 12 points by patch, and in the picture 6 with Quill and 9 with Flight in the real colours at 24. The faces are
  divided and the patches are not: a patch that lies partly in a wall still counts whole. Counting each patch by its open part, with
  every wall of the scene known, would bring only about .6 points of 100 with Quill in the real colours (8 streams), and cuts know less
  than that, so the patches are not divided.

- **What the cuts do not find.** Counted by the winding number of the one-sided surfaces (over 1/2 is inside), the cuts mark 44 % of
  the area of Sponza's faces that lies in walls that are not closed (a raster of 32 squares a side). Another 44 % lies on parts that
  no surface crosses: such a part stays one class, and there is nothing in it to divide. The remaining 12 % lies on parts that are
  crossed and is taken for the front, where it still dilutes the light of the bins it lies in. Of the area outside the walls 1.6 % is
  marked as behind; it keeps its light and costs unknowns.

- **Where the light by patch is lost** in the grey copy, with whole faces, in points of 100, each loss counted once along the light's
  way (12 streams, Flight). The first row is what the cuts act on; the table was not made again with them:

  | cause | points |
  |---|---|
  | bins that lie partly inside walls: light goes into the wall | 6.0 +- .4 |
  | a patch sends even light, also from its part behind another surface (that part is 2.6 to 2.9 of it) | 2.9 +- .4 |
  | a patch receives as a whole, and its hidden part gets nothing but counts in its area | 2.7 +- .4 |
  | bins of finite size | 2.4 +- .3 |
  | the read | 1.4 +- .4 |
  | the lamps' light as it is laid on the patches | 1.2 +- .8 |
  | the same losses again on later flights | .4 |
  | the rest of the tables | -.2 +- .4 |
  | sum; measured beside it | 16.8 +- 1.1; 16.2 +- .4 |

  Of all the light that the patches send there, 7.0 % ends in walls. In `arcade` nothing is lost to the bins, and the hidden parts and the
  read take .1 (sending), .5 +- .8 (receiving) and .5 +- .7 points; the lamps' light was not measured there.

  Bins half as large (`n=16` for 8; the patches are cut finer with them) change it so, in points, the same streams, with whole faces:

  | | by patch | one surface further | as shown |
  |---|---|---|---|
  | grey | +7.0 +- 1.0 | +1.2 +- 1.7 | -2.9 +- .9 |
  | real colours | +7.5 +- .7 | +4.1 +- .5 | +.9 +- .5 |

  With them 4.0 % ends in walls. Little of the gain reaches the picture: the nodes of the correction lie at the pitch of
  the bins, and with smaller bins each has about a quarter of the samples. With the nodes held at the pitch of `n=8` (a
  trial, not in the code) as shown is -.6 +- 1.5 in grey and +2.9 +- .5 in the real colours. The price, wall clock time
  on 48 threads for the same picture with a standing camera, and the peak of the memory:

  | | first frame | later frame | memory |
  |---|---|---|---|
  | grey | 17.0 s to 36.0 s | 3.5 s to 7.2 s | 8 GB to 19 GB |
  | real colours | 16.5 s to 38.2 s | 3.8 s to 8.1 s | 8 GB to 18 GB |
  | `arcade` | 6.3 s to 11.3 s | 2.7 s to 4.4 s | 7 GB to 7 GB (at 960 x 540) |
- **Dim corners are too dark**, in the same arcade by 9 to 16 % with Quill and 9 to 21 % with Flight, the same in every
  frame, so what they miss is missing in the solve. They are lit by scattered light
  alone, and the losses of the entries above fall there; their share at these corners was not measured apart. Measured with whole faces.
- **The sky through a narrow slit** is met by few lines, and the floor that it lights is strewn with white dots (the
  sun's arcade of Sponza, below the gap over the curtains; both readers: of the 12 lines an event sends one comes
  through in most of the dots, and it is the whole answer). To aim at the very point where a line came through halves
  them, but makes the floors behind wide openings grainier; it is not built.
- **Quill and what is small and bright.** Half of a place's lines go to patches with light. What is smaller than one of
  the others stands for and is seen by a turn only (in a mirror, through glass), or is mostly hidden, is printed on the
  surface as a faint spot or streak. Where a patch is lit by the sun in part, a place close to it reads the mean of the
  whole patch, so the shaded thing beside it comes out too bright (a vault behind a sunlit curtain up to 2.2 times, in
  spots of some pixels).
- **Single bright dots.** A dot is here a pixel that lies over its own mean of eight frames by more than a quarter of
  the light around it, by itself and not with its neighbours. A frame by Quill at 960 x 540 has 4,436 in `reading_room`,
  1,324 in `arcade`, 699 in `workshop` and 9,280 in Sponza's arcade in the sun; by Flight 4,036, 1,672, 538 and 8,678.
  What could be mended later, with what is won at best (in the order of the four scenes; not built):
  - *The straight light of the sky*, the largest kind (48, 17, 0, 57 % of the dots by Quill): in the room, on the floor
    before the window, the scatter of 14 lines of which 5 or 6 come through; in Sponza the slit above. With 256 lines an
    event in place of 16: 48, 16, 0 and 44 % fewer dots.
  - *The light of the places* (24, 8, 40, 42 %, by Quill alone): a place has few lines to a small bright thing. With
    4,096 lines a place in place of 256: 24, 9, 37 and 39 % fewer.
  - *The sky and the sun behind a gloss or a mirror*, found by the one line that goes on from a pixel (63 % in `arcade`,
    beside the vases; 8 % in the room): if every line that finds them brought the usual light and only finding them were
    left to chance, 58 % fewer in `arcade`, none in the room. Lamps by such ways come from their own side already
    (`carry/turned/turned_light`); the sky does not, and of the sun's ways in `arcade` none passes the test for it.
- **Quill weighs every patch with light for every place.** The time grows with places times patches of the solve: 16,000 places and 88,000 patches
  take .12 s on 56 threads, so 1 million patches would take some 1.4 s a frame. Nothing is built for that.
- **A little too dark where light comes by reflection alone.** `arcade` by Quill has .975 of the light of the reference
  and Sponza's arcade in the sun .963, `hall` .995, `reading_room`, `workshop` and `blog_spheres` .999 (eight frames;
  the hall three, the spheres one). Two causes are known and not mended: the solve's direction squares spread the light
  a little at every cell that it crosses, and the mean reflectance of a textured patch is taken at the few points where
  the builder's lines meet it (the floor of `reading_room` reflects 2.3 % too little so).
- **`apart=rule` where light comes smoothly from many squares.** The side of the crate at the lower right of `workshop`
  (pixels 410 to 440, 250 to 270 of 480 x 270) gets .92 of the path tracer's light at the worst place, 1.01 with
  `apart=all`: at most 3.6 levels of 255, even and without an edge. A little more than half of it comes from the squares
  that are merged where light comes in; where the rest comes from is not known. A lower price does not help.
- **`apart=rule` where nothing is worth merging** takes up to 5 % more time for a later frame (`hall`, .1 s of 2.0 s) ([`gaze.md`](gaze.md) 13).
- **A rare draw of a lamp** can leave one small surface several times too bright in all the frames of a stream but a few
  (a panel of 5 x 4 pixels at (591, 52) of `district`, 960 x 540: 1 stream in 42, 5 times; the mean of the streams is
  right). In Sponza by lanterns it is the dark underside of an arch, a strip of 240 pixels at the same size: 8 streams in 72, 4 to 7
  times, the same eight streams with whole faces and with divided ones; the mean of the 72 is 1.2 +- .2.
- **Faint coloured stains in Sponza's arcade by the sun**, on the vaults and the right wall (Quill, `normal`, 960 x 540): about eight
  places on the vaults in a frame, 500 pixels each, their colour 6 levels of 255 off the path tracer's and 14 at the most. Most of it
  stands from frame to frame and from stream to stream, and the rest is drawn anew in every frame, which a slow walk shows
  as a weak flicker of tint. Whole and divided faces have as many, of the same size; with divided faces they change by about a sixth less from
  frame to frame.
- **The first frame of a scene** makes the matrices of the objects that it meets, and takes 1.4 to 1.9 times a later one in the
  five rooms.

## The implementation

- **CPU only, but for one optional module.** The C++ has no GPU code except the OptiX realisation of the reference path
  tracer (`cpp/src/pathtracer/optix`, `BOLT_WITH_OPTIX`, off by default); the renderer for GPUs is a separate repository.
- **The OptiX realisation.** It refuses a medium, a transmitting surface other than the smooth dielectric, and more than 8
  lamps without geometry. Its rate on one RTX 3090 (segments a second, 960 x 540; from a record, not run for this page) is
  1.4e9 to 1.7e9 in the scenes of the lean variant (no law, no sharp events, no coverage), 1.0e9 to 1.3e9 with plane-mates,
  4.9e8 to 5.0e8 with the law (`blog_bleed`), 3.7e8 to 4.6e8 with sharp events (`blog_spheres`, `blog_mirror`) and 1.9e8 in
  `workshop`, `reading_room` and `arcade` (the table is in `cpp/README.md`). Two ways to raise the rate of the general body are
  known and not taken: lines of different length brought together by a continuation queue (a body that follows each line in a
  loop of its own ran 1.1 to 3 times slower on the scenes with glass, mirrors and coverage, because the lanes of a warp wait
  for the longest line), and the path state of the one-segment body held as scalars instead of structs (the body spends
  about 180 local-memory thread operations a ray on it in `blog_spheres`).
- **Speed.** Every stage has one realisation, the plainest that is exact or converges to the exact value; speed is
  whatever that costs. The first version is judged by its pictures and counts (`results.md`). `read_scene room 160 90`
  takes about 3 seconds with 9 threads in single precision; the largest pictures of the gallery take
  minutes on a machine with many cores.
- **The repository's own rules, and where the code departs from them.** Every real is a `Real`, and every threshold
  that exists because of rounding is a named member of the numerics table (`../CLAUDE.md`). `double` is still written in the
  printing of counts and times (casts for `printf`, `std::chrono::duration<double>`), in the cost bookkeeping
  (`cpp/src/backend/lamp/lamp_side.cpp`, `cpp/src/backend/frame/`) and in the sums of the
  statistics programs (`cpp/apps/common/accum.hpp`), and some thresholds are written as literals (for example in
  `cpp/src/backend/empty/second_order.cpp`, `cpp/src/backend/lamp/lamp_side.cpp`, `cpp/src/frontend/triangles/pieces/ownership.cpp`) or as
  constants of a module (`cpp/include/bolt/frontend/formula/formula_constants.hpp`) instead of as named members of the
  numerics table. They are known and left for repair.

## Tried and taken out

What was built or tried, failed, and still teaches something. None of it is in the code.

- **Tables in the basis of the read** (the nodal weights at both ends of a line): on a flat wall the lines do not meet the wall
  on a lattice of the wall, and sample a smooth bump with an error where a count by patch was exact.
- **A read that blends the neighbours' means** does not keep a patch's own mean: it was .76 to 1.58 of it, patch by patch.
- **Taking the first ring off the dark set before the charts are found** cut a lit corridor narrower than two rings into two
  charts, and the picture had a seam that no light made.
- **Three ways to read**, in the code up to commit `cb101155`: the gather by raster (`gather=raster`, one layered raster for each of a
  fixed set of directions), the shared sites (`gather=shared`, the indirect light at sparse points and interpolated) and the
  direct reader (`reader=direct`, the first diffuse integral from recorded landings). They were dearer than what stayed or no
  better, and nothing used them.
- **An event counted as four entries of `w/4`**, one a direction quarter, made `n_eff` four times too large.
- **The bias estimated from the curvature of the solved light** integrated by parts as if the response were smooth inside an
  entry, and dropped the first-order term: the corners, the parts' edges and the jumps.

## Directions

The directions that follow are the ones the list above names: the missing materials and media, the glass cut, sharing
operators between cells, the numerics table's remaining literals, the choice and the text of the read-out (the angular
read's review above all), the two speed-ups of the OptiX realisation's general body, and the GPU renderer built on this
algorithm.
