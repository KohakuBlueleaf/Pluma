# 7. The read

The read turns the solved light into a picture: for each pixel, the light that arrives along its
lines. This section gives the equation of the read, what is said of a picture's error, and the read
by lines. 7.1 is the read on unified cells, 7.1.1 its expansion through further events (the gather),
7.2 the visibility map of a pencil of lines and 7.3 what is proven of the sky's beams for many events
at once. What each reader (`rank`, `field`, `ray`, `hybrid`, `flight`, `quill`) takes is in
[`readers.md`](readers.md).

## What the read computes

The read is (READ2) of the formulation (9.3), written as code: `y = s + R H y + F H u_F + F H u_R`.

A camera line is constant in free flight, so it asks the first cell it meets, and the cell ANSWERS
(5.1): its emission (`s`), the lines that go on (`R H y`: the same question to the next cell) and a
ROW (`F`).

The row reads the arrival at the point from the solved field, which holds all the light (every light
of a source enters the solve exactly once, 6.6), so a row read from the field misses none and counts
none twice:

| term | what it is | who computes it |
| --- | --- | --- |
| `s` | the emission the answer gives (`value`, or an `EMIT`) | the cell; the read adds it by the classical rule (a line that is connected and meets a source with `toward` counts none) |
| `R H y` | each line the answer gives goes on as a line (a mirror, a refraction, a pass that turns): the existing walk | the cell's `line(h, i, u)`; the read follows it as a camera line |
| `F H u_F` | the FIELD-carried arrival: the row's weights times the solution (a look-up) | the cell writes the row; the read multiplies it by the solved field (`xu` at an in-entry through the reconstruction, `u` at the out-entry of a face the line ends on, a named product or a private unknown as the cell wrote it) |
| the sources' emission term at a PUSHED event | by `arrival=`: `map` (a source that declares a pencil: the lamp end's visibility map looked up at the event's point, exact edges, no line), `connect` (connections from the camera's side), a source with no `toward` by the lines; nothing at an event whose arrival is read from the solved field, which holds all the light | the lamp end's maps (`product::LIGHT_MAPS`) or the read's own connections |

The default is the read by look-up (7.1); **the read by lines** below is the fallback and the
comparison. A camera event whose answer has no row (a cell that gives rays only) is read by lines,
and the output says which cells were read by which path.

## The error of a picture, and what is read of it

The error of a picture is the terms of 8.2 seen: a fixed bias (the field's) plus the random
deviation of the lines that are drawn, so a range: a centre (by refinement) and, with the runs of a
configuration, a width; the test is statistical (formulation 9.4).

- **(a) the reconstruction's own term** (an image), from the look-up's reconstruction, a FIRST-ORDER
  ESTIMATE and not a bound.

  For an in-entry `j` of the row (weight `w_j`) the reading line of the entry is reconstructed over
  the entries `s` around it (convex weights `c_s`, 7.1): `delta = sum_j w_j (sum_s c_s v_s - v_j)`
  (signed, with `v` the radiance times the entry's own measure: the reconstructed read less the read
  of one value an entry) and `span = sum_j |w_j| max_s |v_s - v_j|` (the weights times the largest
  difference between the neighbouring values the row combines). For a row on a named product or a
  private unknown the cell reconstructs itself and `span` is the row's total weight times half the
  range of the values it combines.

  `span` is the term reported (the size of what the one-value read can differ from the continuous
  field by, at first order); it assumes nothing of the sign.
- **The drawn lines' width in one run**: the standard error of the pixel's mean over `reps`
  repetitions, each with other keys, of the parts made by lines with a random number (a connection's
  lattice, the draws of a chain, the reader lines of an event with no row; `read=lines`: the
  samples' standard error). A pixel none of whose parts is drawn has 0.
- **The fixed bias, by refinement.** The error of a picture is a FIXED bias (what the bins cannot
  hold) plus the RANDOM deviation of the lines that are drawn: a centre and a width. The centre is
  estimated by refinement: the same scene at bins twice as fine, `centre = f x (picture at n -
  picture at 2n)` with `f` = 2 (the first-order factor; 4/3 the second-order one), `read_stats
  finer=`.
- **The width and the test (9.4, (Z)).** The width is the standard deviation, by pixel, of R runs of
  one configuration with different `batch=` keys (the lamp's lines, the lattices' shifts, the
  pixel's samples); the reference has its batches and its standard error.

  `read_stats` gives by pixel `z = (m - r - centre) / sqrt(v/R + sigma_r^2)` and `z0` without the
  centre, the shares of pixels with `|z|` below 1, 2 and 3 beside Student's of R - 1 degrees of
  freedom, and the slope and the correlation of `m - r` against the centre. The in-run `error` of
  one picture (`reps` repetitions) is that run's own width only.

### The instruments of the acceptance (`read_stats`, `read_table`; each prints one line and writes its maps)

- (a) THE ERROR BY SCALE: `m - r` split into its Gaussian low-pass part (`lowpass=` pixels, default
  4: what no filter repairs) and the rest, the rms of each over the mean (`SCALES`, `_lowpass`,
  `_rest`).
- (b) WHAT MOVES WITH THE DISCRETISATION, with no reference: two pictures of the same scene at
  slightly different discretisations (`other=`: n and n + 1, a pencil count and the next): the
  low-pass rms of their difference over the mean (`_moves`): structure of ours moves, the scene's
  does not.
- (b2) THE PERIODIC PART (`band=`, `cols=`, `other=`): along a wall the profile of the picture at n
  and at n + 1: its strongest period and amplitude; the structure of ours has the period of the
  elements, which moves with n (`PERIODIC`).
- (c) THE ORDER: the low-pass error at n and 2n and its ratio (2 first order, 4 second), for the
  pixels within `edge_px` of a change of the cell met first (a part's edge) and the rest (`ORDER`).
- (e) ERROR AGAINST COST BESIDE PATH TRACING (`read_table`): per picture its cost (`_cost.txt`: line
  segments of the frame and of the read, geometric operations, multiply-adds, their combined count)
  and its low-pass and high-pass error against the reference; path tracing is `read=lines share=rays
  e=0 g=1 gd=1` at 1, 4, 16 samples a pixel (as a reference without a cap on the events of a path,
  `me=0`, the default).

What the read does not see: a jump of the light inside an entry (a shadow's edge across a piece),
the light that turned after a mirror or a refraction (`map` and `connect` take the lamps' direct
light; the field holds the rest). With a reference the program writes the signed difference.

## The read by lines (the fallback)

A camera ray is followed through the cells by the contract's question (the hand-over is the
identity on rays: at a face the ray continues into the cell on the other side with nothing
changed) to its first surface event at `p`, in cell `c`. The pixel is

    L = Le(p) + (rho / pi) (E_dir + E_ind)                                      (READ, EIND)

- `E_dir` (class 1): next-event estimation. A lattice of points on every emitter, each connected to
  `p` by a shadow ray followed through the cells; the emitter's own radiance.

  The points are drawn uniform in the SOLID ANGLE the emitter's triangle subtends at `p` (the
  area-preserving map of the unit square onto a spherical triangle), not uniform in its area: a
  point then carries `Le x cos x solid angle`, bounded however close the emitter is, where a point
  drawn by area carries `1 / r^2` and has no finite variance at an emitter that touches the surface
  it lights. This is the cell's answer to "a point of your emitter as seen from `p`" (the contract),
  so every reader has it.

  **A two-sided emitter** (a surface of a double-sided material that emits) is an emitter seen from
  both sides: its radiance `Le` leaves by its back as by its front. The connection therefore draws a
  point of it for a receiver BEHIND it as it does for one in front (the same map on the triangle
  with its front turned to the receiver), with the same density and the same choice of the emitter;
  a shadow line that reaches the emitter's plane at its back, with the emitter first met there, ends
  on it (it is the one met from behind first, section 2), and the walk's own hit of the emitter's
  back weighs against the connection's density from that side. Without this the light of a two-sided
  emitter toward its back is counted by the walk and by no connection, and a furnace that holds one
  (a perforated plate of the room's own material) reads dark.

  **A surface in the plane of the receiver, facing the other way** (the back of a partly covered
  plate and the wall it lies on: the two surfaces of section 2 at two depths) is seen from the
  receiver over a whole hemisphere at no distance: the connection has no solid angle for it (the
  receiver is in the triangle's plane). Its emission is the walk's own hit: a line that leaves a
  smoothing event and meets first a surface of the event's plane counts that surface's emission as
  the walk's form does, and the connection draws nothing there, so the light is counted once.
- `E_ind` (classes 2 and up): a lattice of `g x g` directions about the normal, uniform in
  projected solid angle. Each is followed inside `c`; at a surface event `q` the walk adds
  `(rho_q / pi) E_dir(q)` (one emitter point) and continues with weight `rho_q`; when the ray
  exits `c` through a face it **reads the field**: the mean radiance of `xu` at the in-entry
  that holds the exit (the same rays, seen from the other side: the out-entry of the neighbour
  handed over; unreflected light is never read from a table: it is the direct light already
  taken at the last event).
- **The boundary between field and rays, one number `e >= 0`.** Bins decide only WHERE a line stops
  being a ray and reads the field; they never decide what the picture is. Coarse or badly cut bins
  mean that more lines go on as rays (a cost), never a picture with the bins in it. The rule is the
  identity of a field read: an entry `E` holds the mean of the light over it, and a reader of weight
  `w` that reads the mean instead of the light errs by

      I - I_field = sum over E of  integral over E of (w - mean_E w)(L - mean_E L)

  exactly: the covariance of reader and light INSIDE each entry, zero when either is uniform there.
  That error is a bias with the entry's outline (neighbouring pixels read the same entry with the
  same sign), so it is not traded against noise: a line reads an entry only where its bias stays
  below `e`, the fraction at which an outline is seen, and goes on as a ray otherwise: through the
  face into the next cell, by the same walk, reading where the rule next allows. `e` is a QUALITY
  KNOB of this fallback (not part of the definition: the look-up has none), and `D_pos`, `D_dir` are
  first-order ESTIMATES of the covariance (COV), not bounds (6.2). For a line that would read
  in-entry `E` after a last segment `d`:

      w ( b_pos(t) D_pos(E) + D_dir(E) ) <= e L(p),     t = d / sqrt(area of E's piece)

  channel by channel (a line reads only if every channel allows it).

  - `b_pos(t) = 1 - (t^2 / (t^2 + 1/2))^(3/2)` is what the piece cannot hold of the READER
    in position: the fall of a point reader's density from the centre to the corner of a
    square piece seen head-on at `t` sides (1 at the face itself, 0.46 at one side, 0.16 at
    two, 0.05 at four). In direction a point reader is never uniform in a square (from one
    point every position of the piece is seen in one direction), so the direction term
    carries no such factor.
  - `D_pos(E)` and `D_dir(E)` are what the entry cannot hold of the LIGHT, in position and
    in direction, as radiances: products of the solve (6.2), looked up by the read.
  - `w` is the line's weight: 1 for a line of the lattice at `p`, times the albedo of every
    event the walk has passed since.
  - `L(p)` is the reader's own light, the thing the bias is a fraction of:
    `(E_dir(p) + E_ind(p) of the bare field) / pi`, the second term being what `e = inf`
    gives for the same lines (each read at its first face: a look-up along segments the
    walk makes anyway). A pixel in a dark place is therefore held to the same fraction of
    its own value as a pixel in a bright one, and no scale belongs to a cell or a face.
  - `e = 0` never reads: path tracing with next-event estimation, followed through the
    cells. `e = inf` reads at the first face: the bare field, a diagnostic and not a
    read-out. There is no other number: no distance in bin widths is given by hand.
  - The lattice of directions is shifted for each pixel by a keyed offset, so that the place
    where lines change from reading to going on is never the same line for a row of pixels.

### The control's walk ends by an unbiased roulette

This is the rule of the cell-free reference tracer. After every event, a smoothing one or a sharp
one, let `w` be the largest channel of the weight the path carries after it. The first `N` events of
a path never end by the roulette (`N` is the argument `--roulette-from`, default 3: the best of N =
3, 4, 5 by the time for 1 % a pixel in the measured table); the largest channel of the weight after
event `N` is `w_N` (1 for `N = 0`, the weight a path starts with). From event `N + 1` on the path
goes on with probability `q = min(1, w / w_N)`, decided by one more keyed number of the sample (its
event and purpose), and with the weight `weight / q`, so that after a roulette the weight's largest
channel is `w_N` and it never falls below it; a path whose weight is 0 ends (it adds nothing).

The events are counted in the order the path meets them: every smoothing event and every sharp event
of a passage (a mirror, a smooth dielectric's branch) is one, a free passage through a partly
covered surface is none. For `N = 0` this is the rule with `w_N = 1`: the weight never falls below
1.

The expectation of everything the path adds afterwards is unchanged (what it would have added with
weight `w` is `q` times what it adds with weight `w / q`): the picture's mean is the integral with
nothing cut, and the cost of a path is its expected number of events, `1 / (1 - rho)` for a diffuse
walk, not the `N` below. There is no cut by `rho_max` and no cut by weight in the control. Two
things end a path otherwise.

- `--events=N` is an option, a cap of `N` surface vertices, off by default (0). The camera's hit is
  event 1, the last event still takes its direct light and nothing goes on from it, except that a
  surface of the glTF law follows its line once more for the straight hit of an emitter, the sky or
  a disc, weighted against the connection as in 13.1; the weight it cut is reported. It is off
  because a path of the control counts every scattering, so a cap of 8 loses 0.4 to 1.8 % of the
  light in the six scenes, and the reference must be the truth.
- The stop of a chain of sharp events: a line whose weight does not fall (a drawn dielectric branch
  keeps 1; a line trapped by total reflection inside a body) cannot be ended by the roulette.

  It is absorbed at the `N`-th sharp event of a passage, `N` the least number with `rho_max^N <=
  sharp_chain_cut_weight` for the scene's largest albedo, and the weight it absorbs is TALLIED: the
  sum of the largest channel of the weight absorbed by the stop over the sum of the samples' camera
  weight (1 a sample), printed with the batch and kept beside it.

  A line trapped carries nothing out, so ending it is exact; a long chain that would have escaped is
  the only bias, and the tally bounds it.

### The walk's cut

This is the rule of the traced estimator, through the cells. A path is cut after `N` events, `N` the
least number with `rho_max^N <= 1e-9` (`walk_cut_weight`) for the scene's largest albedo `rho_max`
(the law's largest albedo for a surface of the metallic-roughness law, 13.1): what the cut leaves
out of a path is at most its carried weight, `rho_max^N <= 1e-9`, times the largest radiance a line
can bring over `1 - rho_max`.

In a scene with no such surface that is the whole rule: the cut is the number of events alone (so a
mirror's weight `k` leaves a picture and its twin scaled by `k` equal to rounding). In a scene with
one, `rho_max` is the surface's (0.996 of a metal, against 0.7 of a wall: 2,000 events against 60),
and a path also ends the moment the weight it carries is at most `1e-9`: what it could add after
that is bounded by the same quantity, the weight times the largest radiance over `1 - rho_max`, that
the cut by events leaves out. Both report the weight they cut.

### The walk's own form of the direct light (for checks)

The same integral without next-event estimation: the emitted radiance is counted wherever the walk
meets it, at every event, and no emitter point is drawn. It is the control's and the traced
estimator's second form and is used by checks only: in the furnace every path is then `Le (1 + rho +
rho^2 + ...)` exactly, with no variance, whereas next-event estimation by area has no finite
variance where emitter and receiver meet at an edge; and on the scenes the two forms must agree
within their noise.

Three pictures are made of every scene, by one program:
1. **path tracing**: one list of all surfaces, no cell (the control);
2. **traced**: the same estimator with every ray followed through the cells by the contract
   (`e = 0`); with the same random numbers it must equal 1 path by path;
3. **field**: `e` in {0.01, 0.02, 0.05}, and `e = inf` as the diagnostic.

## 7.1 The read on unified cells

### The read by look-up (the default, `read=lookup`)

The read (`backend/read/`: `camera_read`, `reader`, `reconstruct`, `lights`) sees a cell only as a
unified cell. It is given the assembly, the solution (`u`, `xu`, the cells' named products), the
lamp end's light maps (`product::LIGHT_MAPS`), the carrier of every source, and, when it is made,
the predicted error.

#### 1. The camera is a pencil (7.2)

The pixels' lines are the regular lines of one origin: a fixed lattice of `lat x lat` positions in
each pixel, no random number (the camera at `lat` times the pixels, its pixel centres).

Their first meeting is found ONCE by the pencil's map for all cells that lend triangles and pass
unchanged (`PASSES_UNCHANGED`); a cell that does not is a MEETING AT ITS FACE: met where the line
enters its region, it answers the line itself; a cell with no ray part, or that gives the field
only, is where the line ends (its region is its visibility). The line is resumed from the meeting
(the entering face of the map's crossings, or by the region's planes for a meeting at a face); no
cell before it is walked.

The crossings are kept of the cells that some line meets first and of no other, and what overlaps
each lattice cell (which only the proof of the sky asks) where it is asked for; without it a tile of
the lattice is drawn from the nearest triangle on and ends where the rest lies behind all that its
points have met.

A line the map has no entry for is walked from the camera and counted (`walked from the camera`). By
lines the map is the comparison (equal entry by entry, 7.2).

#### 2. The cell answers and the read follows the answer and nothing else

The value is added by the classical rule; each line the answer gives (`line(h, i, u)`) goes on as a
camera line; the row is read:
- the unknowns of a named product or a private set: weight times the value as the cell wrote them;
- an in-entry (or, at a cell the line ends on, the out-entry of its face): through the
  RECONSTRUCTION (below), or as one value an entry with `recon=0` (the comparison).
An event whose answer has no row is read by lines (the fallback below), for that event only.

The read by look-up asks every cell with `Line::rows` true (5.1): a cell whose row stands for what a
line does at random (a medium's collisions) answers the camera's line with no draw, the weight
`e^{-sigma_t L}` and the collided part in the row; the read by lines asks with it false and is given
the collisions as lines.

A camera line is repeated (`reps`) while a number was drawn for it, by the read itself or inside a
cell's answer (`Answer::drawn`, 5.1). Without the second a repetition that flew through a medium and
met nothing random behind it would stand for all the others.

#### 3. The sources' emission term at an event the weight is pushed through (`arrival=`)

The solved field holds ALL the light, the sources' first flight too (an area lamp and the sky as
field; a point, a spot, a directional light by their rows of the lamp end).

An event whose arrival is READ from the field (the camera's event at `push=0`, the
end of a pushed line) takes nothing besides the row times the
solution: no map, no connection, no deposit.

An event the weight is PUSHED through (formulation 9.3.1, (PUSH): the camera's event at `push >= 1`,
a reader's event on a pushed line) takes the emission term itself:

- `map` (the default) for every source cell all of whose pencils have a light map: the kernel toward
  the source (`kernel`), the source's declared strength and law (`Source::pencils`), and the map's
  SEEN or HIDDEN at the event's point (`visible_exact`: a point the map is not sure of is resolved
  by one line of the general path, so the answer is exact); no line.

Every other source that has `toward` is taken by connections (a lattice of `gd x gd` points a source
at the camera's event, one point at a reader's event, by a keyed offset, the event's kernel, the
segment's `transmit`); `connect` takes every source so.

The lattice of the points of a source is the Kronecker lattice of the pair `(1/rho, 1/rho^2)`, `rho`
the plastic number (`lattice_point`): its steps are irrational, so that no run of points repeats one
phase of the order a source lists its triangles in (equal steps of one quarter pick four turned
copies of one triangle of a mesh with a four-fold symmetric list, and the 16 points of `gd` 4 were
four triangles), and the first points are evenly spread for every count; point 0 is the shift
itself, so one point is the keyed draw.

A source with no `toward` is taken by the lines: its emission is counted where a line meets it
(`Reader::counted`: not when the line left an event that took the sources and has not been turned
since; a turning pass clears that, with `mapped_taken`).

The light the relation landed on a side of squares is leaving light, read as a row item on the
kind's product `leaving_landed` (5.5): ONE VALUE A SQUARE; the read evaluates it as any named
product's item.

##### A closed solid displaces the medium

The medium does not exist inside a closed solid that transmits (glass): the optical length of a
segment is its length less the intervals inside such a solid, the same for the tables, the lines,
the connections and the gather.

Along a segment the formula kind finds them as the tables do (`State::solid_intervals`: the entering
and leaving crossings of the same closed mesh, a tree over the pieces of those meshes; a mesh whose
first crossing along the segment is from behind began inside).

A segment that starts on a surface of such a solid has a hit on that surface's own piece at the
rounding of the point's distance from its plane (the tables' lines exclude it by the plane of the
start piece, which the connections' and the gather's segments, starting at an event whose piece they
do not carry, cannot do, and no tolerance is written for it): a segment that leaves the solid meets
that hit from behind and the interval it opens, because the segment began inside by the rule above,
is closed by it at once, a length of the rounding (about 1e-17 in double); a segment that goes into
the solid has it from the front and opens the interval where it should.

The connection's `transmit` takes `exp(-sigma x optical length)` of the chord inside the region;
the row of a segment (`FormulaState::write_medium_row`) leaves the pieces inside a solid out and counts each box piece's collided part
by the optical depth at its ends; an answer's own row also cuts by them (a line that leaves a piece
of a solid toward its back began inside). `displaced_medium` holds it to closed forms.

##### Lines a cell ended by its work budget

A line trapped in glass (`Answer::unresolved`) is ended. Such lines are counted (`unresolved_lines`)
and their flux is booked: the pixel's share of the line times the weight the answer says it still
carried (`unresolved_weight`, a channel each), printed beside the count, so that the picture's
missing light is a number.

##### The emission of a source is counted once, path class by path class

The classes are these.

- (1) The camera's own line meets an emitter (`connected` false): the emitter's value, once.
- (2) A pushed event `x` and a line of its gather that reaches an emitting surface `y`: the event took the
  source's emission by its map or connection (`D = T E`: only a source with `toward`, from a cell
  with a kernel), and the gather reads from `y` its light WITHOUT that emission, `U = L - E`; an emitting and reflecting
  surface gives its reflection `U`, never the whole `L`, never nothing; the lines of an event with no kernel
  (nothing connects from it) are not `connected` and count the emission, so it is counted once there too.
- (3) A source with no `toward` (nothing connects to it) has no `D`: the line that
  meets it counts its emission; so does a line that collides in a medium that emits, whatever its
  cell's `toward` gives (`Source::volume`, 5.1).
- (4) A point light, a spot, a directional light have no surface: `D` only.
- (5) After a mirror or a refraction (a change of direction) the connection did not cover the turned
  path: `connected` is decided anew and the source met there is counted; a straight null pass (a
  partly covered surface's pass line, weight `1 - a`) keeps it, and the product of `1 - cover` is
  the connection's own (`transmit`) and the map's SEEN.
- (6) In a medium the connection carries the extinction and the scattering is a new event that
  takes the sources' term itself, its lines as in (2); the in-scatter along a line is the boxes' SOLVED value, the field's, which holds the first flight,
  and no emission is added to it.
- (7) A line of the gather that leaves the scene: the environment's radiance only where no source term takes
  it (a source with no `toward`).

The mark `connected` means "on this straight chain the emitting end points were already taken by the
connection": it suppresses only the emission (`Reader::counted`), never a surface's reflection.

##### The row of an answer that is not an event

This is a medium's in-scatter along the segment a line crosses (formulation 9.5, "the read"). The
rows of PASS, EMIT and ENDED answers are read like an event's (row times the solution,
`segment_rows`), along the camera's segment, along every reader line and along a pushed line; at an
event the weight is pushed through, the first `Answer::segment_row_items` items of its row are the
segment's and are read, the rest is the event's own and is not.

##### The medium on a line of the read

A medium's collision is an integrating event over the whole sphere, the phase function its kernel. Between an event and the
surface that its line meets the medium attenuates and in-scatters: what the line reads at its end is multiplied by the
transmittance of the cells crossed, and each box crossed adds its row weight times the box's SOLVED value (the solution's
product). The line gets the boxes from the cell's answer (`segment_row_items`), through the cell's row for the segment
(the cell's walk over its box lattice, with its phase function).

**A source with a rest** (the part of an emitter that is no pencil, `Source::emit_rest`,
`rest_power`) is not MAPPED: the maps carry the pencils only, so such a cell is taken by its own
connection (the whole source), and every light of a source is taken once.

#### 4. The reconstruction (9.3), with linear precision

The value of a field at a reading line is `u(x) = sum_q phi_q(x) (u_q + g_q . (x - c_q))`, `phi_q =
psi_q / sum psi`. The sum goes over the entry's piece and the pieces of the same part near it (its
neighbours and theirs, `CellEntries::neighbours`, and across a part's border `CellEntries::across`,
the pieces of the same face and another part that share an edge, unless one of the two is
STRUCTURALLY DARK (6.4: nothing can ever put light on it; a piece is dark when all its entries are):
light is continuous across a part's border where both sides can be lit and discontinuous where one
cannot, and the read follows that, not the parts).

The weight is `psi_q = max(0, 1 - d_q / h_q)` (`d_q` the distance of the point to the piece `q`,
`h_q` half the side of the square of the mean of the area of `q` and of the piece the point is read
in: the weight one piece gives the other is the weight the other gives it), `c_q` the piece's centre
and `u_q` the entry's radiance.

`g_q` is its slope, per axis of the face from the neighbours found along it (the centres' line, the
longest shared edge): centred where both exist, one-sided where one is missing (a part's EDGE: a
room's corner, an object's edge), 0 where none, LIMITED MONOTONE (`monotone_scale`,
`core/slope_limit.hpp`: the one limiter of the empty table's correction, the formula kind's slopes
and this): along each axis the linear light about `u_q` over the reach of `psi_q` stays within the
range of `u_q` and its neighbours' values along the axis, so a plateau beside a jump (`u_q` at an
end of the range) has slope 0 and nothing overshoots; the axes together stay within `u_q`
(non-negative).

The weights alone (a convex combination) read an exactly linear field with an error that is periodic
with the pieces (0.083 of the difference of two neighbours at a quarter of a piece with this `psi`):
a FIRST-order ripple over every surface with a gradient; the nodal form is exact for every linear
field (`sum phi = 1`), continuous, second order, non-negative, and a jump is cut by the limiter; the
one-sided slope is what continues the field linearly at a part's edge, where the held nearest value
was first order exactly where the light varies fastest.

In direction the bilinear tent between the squares' centres has linear precision and is kept (the
product of the two); at the hemisphere's edge it continues linearly from the two nearest squares,
limited the same way.

`recon=` is 1 (this, the default), 0 (one value an entry) or 2 (convex weights with the edge held,
for comparison).

It serves the in-entry rows, the out-field of a cell a line ends on and the direction squares; it
does NOT serve the formula kind's rows (their reconstruction over patches is the kind's own and
carries its own ripple: the camera's receiver adds weight x value for ANY named product's unknowns,
so the kind's `slopes` product, with the weights `phi_r (x - c_r)`, is read by the same row) nor a
medium's boxes (the kind's). The reconstruction changes the read's own term only.

#### 5. No random number of the pencil

In the default path the lines walked a pixel are the chains' (the lines an answer gives), the
connections of a source with no map, and, for an event with no row, the fallback's lattice; the
output counts each, per pixel, beside the row entries a pixel.

#### 6. The direct term of an area lamp (`dform=`, `dm=`)

A bin as a finite measure, its visibility and its penumbra are in
[`finite_bins.md`](finite_bins.md).

An area lamp's pencils are its BINS (the centres of the `p^2` congruent triangles of a piece's edge
subdivision, one pencil and one map a bin, 7.2); the lamp's light at a pushed event `x` is the sum
`E(x) = sum_k L_k G(x, y_k) a_k v_k(x)` over the bins, the kernel, the strength and `1 / r^2` at the
bin's centre `y_k`, and `v_k(x)` the share of the bin that `x` sees.

A point sees part of the lamp: bins wholly seen (`v = 1`), wholly hidden (`v = 0`) and the bins that
an occluder's edge cuts as seen from `x` (`0 < v < 1`).

The five forms differ only in `v_k`; `dform=` names one (`point`, `ramp`, `share`, `march`, `lines`;
the default is `ramp`), each is tested apart, and in each `v_k` is in `[0, 1]`; in `march` and
`lines` a bin that no neighbouring bin's map disagrees with is its centre's 1 or 0 with no work
beyond the look-up (`share` reads the edge in the bin's own map for every hard bin and asks no
neighbour).

The statistics line prints per pixel the bins summed, the bins cut, the bins undecided and the lines
sent, counted alike in every form: a bin resolved by lines (the form `lines`, or the undecided bin
of another) is undecided, its lines are sent, and it is cut when the share that arrives is
fractional; a bin resolved by the form's geometry is cut when its share is fractional.

Only the pencils of an emitter group are bins: a sky's node, a point and a spot are read as before.

A bin that a near blocker clips, where no certificate of its visible part holds, is taken by draws:
each is a pair of points of the bin's visible part and one visibility query that chooses one of the
pair, and the term is the mean of `dq` draws (the key `dq`, default 1), each with a key of its own,
so that the mean is unbiased whatever `dq`. The queries made are counted with the lines of the other
forms.
- `point`: `v_k` is the centre's map, 0 or 1 (a point the map is not sure of is resolved by one
  line, 7.2). The sum is `K` hard shadows, order one in the bins' pitch: the penumbra is a staircase
  of `K` steps of the lamp's share `a_k / A`, the bins' outline.
- `ramp`: the edge ramp of 7.2 (the share by the nearest change of the map, the span from the
  point's own depth).
- `share`: the bin's exposed share by the edge's position.

  In the map of bin `k` the nearest boundary between the lattice cells that are lit for `x` and
  those that are shadow for it is the shadow's edge, found as 7.2 says and fitted by a straight line
  through the boundary pieces within two and a half cells of the nearest (the staircase of the cells
  averages out).

  The signed angle `theta` from the direction of `x` to it (positive on the lit side, along the unit
  vector `n` perpendicular to the direction, toward the lit cells; the edge's normal in the lattice
  goes to the angular plane by the inverse transpose of the lattice's map `J` (index step to angular
  displacement), `n' = J (J^T J)^-1 n`, so that `n' . (J t) = 0` for a tangent `t` of the edge, and
  `theta` is the distance in cells over `|n'|`, never `J n`) and the blocker's distance `d_b`, that
  of the shadow cell next to the edge, belong to the EDGE: nothing of the point's own depth or the
  receiver's enters them, so both sides of an edge find the same one (the ramp's one-sided penumbra
  and its span from each point's own depth are gone).

  Moving the lamp point by `delta` along `n` turns the direction to `x` by `delta / d_x` and the
  direction to the blocker's edge by `delta / d_b` (`d_x` the distance from `y_k` to `x`), so the
  angle becomes `theta + kappa delta`, `kappa = 1 / d_b - 1 / d_x`: the shadow edge on the receiver
  moves by `delta (d_x - d_b) / d_b` and the bin sees `x` where `(y - y_k) . n > -theta / kappa`.
  `v_k` is the share of the bin's triangle on that side, exact (a half plane cutting a triangle);
  for a bin whose width across the edge is uniform it is `clamp(1/2 + theta d_b d_x / ((d_x - d_b)
  a), 0, 1)` with `a` the width, the form of (PEN).

  It is ANTISYMMETRIC about the edge as a sum (the same edge and blocker from both sides), and the
  sum over the bins of `a_k v_k` is the lamp's exposed area for ONE STRAIGHT EDGE (a straight
  blocker edge, a planar lamp) exactly; the errors are the edge's curvature and the change of `d_b`
  across the bin (second order in `a / d_b`) and the position of the edge read from a lattice (a
  fraction of a cell, of mean zero over the keyed shifts).

  The first-order law needs the blocker farther than `edge_first_order` spacings; where a blocker is
  nearer, where a second change of state lies within the band (the cells along the edge's normal
  through the point change state twice: a slit, a thin blocker) or where the band leaves the view
  that holds the point, the bin is UNDECIDED and goes to `lines`.
- `march`: the border of the lamp's exposed part, as seen from `x`, between the bins' centres, with
  no blocker's depth. Where a neighbouring bin's centre map disagrees about `x` (one sees it, one
  does not), take each centre's signed angle to its map's edge (the `share` form's `theta`, positive
  where that map sees `x`, negative where not) and, in the bin's own plane, the linear field through
  its centre and its neighbours' centres (the least-squares slope of the differences, of at least
  two neighbours that span the plane); the bin's `v_k` is the area of its triangle where that field
  is positive over its area.

  Where a centre's angle is the same linear function of the lamp point, as it is for one straight
  edge (it is `theta + kappa delta` above), the border is the true one: EXACT for one straight edge
  across a bin and its neighbours, whatever the blocker's depth. The model is one linear field a bin
  (not continuous across bins); its error is the edge's curvature over the bins and the quantisation
  of the angles (as `share`); a bin with a neighbour that disagrees and no edge in the neighbour's
  band is undecided and goes to `lines`.

  The model has two unknowns (the gradient): a bin with fewer than two usable neighbours, or
  neighbours whose centres lie on one line with its own, is undecided and goes to `lines`, never
  fitted by the minimum-norm slope (which knows one projection of the gradient only: on the triangle
  (0,0),(1,0),(0,1) with the complement's centre as the one neighbour and the value `x - 1/2` it
  gives `(x + y - 1)/2`, a positive share of 0 where the truth is 1/4).
- `lines`: a bin whose centre map disagrees with a neighbouring bin's about `x` sends `m x m`
  regular lines (`dm`, default 2) from `x` to the centres of the `m^2` congruent triangles of the
  bin's own subdivision, each resolved by the general path (a connection's transmittance of the
  segment, as a look-up's unsure point is resolved), `v` the share that arrive; the other bins are
  their centre's. Any occluder, any number of edges, a curved edge: the error of a cut bin is the
  share of its sub-triangles that the edge crosses, first order in `1 / m`, of no sign in the mean
  of many points, and the cost is `m^2` lines a cut bin.

### The read by lines on unified cells (the fallback, `read=lines`)

Section 7 gives the mathematics of this read; this is its form on unified cells (5.1). The read
(`backend/read/`) sees a cell only as a unified cell: it never reads a triangle, a material or an
albedo, never asks what kind a cell is and never refuses a legal operator. It is given the assembly
(the global numbering, each cell's entries) and the solve's solution (`u`, `xu`, `d_pos`, `d_dir` by
entry, the cells' products), after `prepare_operators` has bound every cell to the assembly's
entries. `xu` holds the FIELD-carried light only (formulation 9.1: light that a cell's answer has
written in a row), never light that is still carried by lines; its radiance at an in-entry is its
flux over the measure.

A pixel is one sample of the following, the mean of its samples (each with its own keyed shift of
every lattice) and the standard error of that mean.

With `e=0` nothing is read and it is path tracing by the cells, an independent reference beside
`render_control`, but only with `me=0`, the default: a cap on the read's events (`me`,
`ReadOptions::max_read_events`) holds for its paths too and takes light away (one of 8 events,
through a glass ball in a white fog, 4 to 10 %). `read_scene` prints the weight that was cut.

- **The camera line** carries radiance and is carried from cell to cell (a pass keeps or
  turns it; the empty space is crossed to the next region; a line that has left every region
  is the empty space's, whose answer is the environment's emission). It never reads.
- **An event** of handle `h` met by a camera line takes (i) its emission, by the classical rule
  (counted unless the line is connected and the cell's source has `toward`).

  (ii) the direct light by connection: every cell with a source and `toward`, a lattice of `gd x gd`
  points a source shifted by a keyed offset, the event's kernel, the transmittance of the straight
  segment through every cell it crosses (the product of their `transmit`), over the density in the
  source's measure.

  (iii) each of its `n` ray lines goes on as a camera line (the sharp chain: weight by the draw, not
  connected, a new event of its own later).

  (iv) its field-law response: the lattice of `g x g` draws of
  the response drawn as one line by the cell's own law, `line(h, n, u)`, `u` shifted by a keyed
  offset, each a **reader line**: connected where the event has a kernel, weight by the draw,
  standing for `1/g^2` of the event (a draw of weight 0 is not carried).

  **The work along one path is bounded by its length.** A lattice is drawn only at an event met by a
  CAMERA line, and a camera line is the camera's own line and the ray lines (iii) of the events of
  that chain: so there is at most one lattice an event of the camera's own chain (a mirror seen by
  the camera, then a wall: the wall's event is the first event with a field law and gets the lattice
  that integrates the pixel's light).

  Every line of a lattice and every line that descends from one, ray lines of its events included,
  is a reader line of that lattice's tree and takes ONE draw an event (an event of a reader's line
  never starts a lattice, whatever its kind: a medium that scatters every line along a ray line, a
  glass ball).

  The estimator is the same sum (each line of the walk's tree is followed, each with its weight by
  the draw); only the lines spent differ: along one path the work is the number of events of its
  chain times `g^2`, plus one draw an event in each tree, and it does not grow with the events a
  path may take.
- **A reader line** may read only while it is connected (its unreflected light was taken by
  connection at its last event and nothing has turned it since; a pass that changes the direction
  turns it; the read also needs every source of the scene to have `toward`, else no line reads).

  Where it leaves a cell by a face it asks the rule of section 7 for the in-entry of that cell that
  holds (the point, the reverse direction): `w (b_pos(t) D_pos + D_dir) <= e L(p)`, channel by
  channel, `w` the line's weight relative to its event's, `t` the path length since the last event
  over the root of the entry's piece area, `L(p)` the reader's own light per unit weight.

  If it allows, the line adds weight times the radiance of `xu` (the mixed light that arrives along
  it) and goes on as a **ray-only line** (below): the never-mixed light that arrives along it is not
  in the field. Otherwise it goes on as a ray: through the next cells to its next event or emitter.

  At an event of a reader line the direct light is taken by ONE connection, its ray lines go on in
  the same reader's tree (one draw an event: a lattice at each would multiply at every sharp event),
  and the line continues by ONE draw `line(h, n, u)` (a new last event: `t` restarts; `w` and `L(p)`
  stay those of the reader's first event).

  At `e = 0` it never reads: path tracing through the cells, which equals the rays-only walk in
  expectation. At `e = inf` it reads at the first face (the bare field).
- **A ray-only line** is a reader's line after a read. It goes on from the face it read through the
  cells: through passes (a pass that turns it makes it not connected) and the ray lines of the
  events it meets (each a ray-only line of its weight by the draw, not connected).

  It takes nothing from a field law: no connection, no lattice, no field read at an event (that
  light is mixed and has been read).

  It counts the emission of a source it meets by the classical rule: after a turning pass or a ray
  line the line is not connected and the emission counts; a source met with no ray line before it
  (the line still connected) stays the connection's, taken at the reader's event, so the two are
  exclusive. An environment's emission at the sink counts by the same rule.

  It ends at an event with no ray line, at a cell with no ray part (what it would take there is in
  the field it has read), at the cut the walk has (weight, events, answers), at an answer that ends.

  The counters: the answers of ray-only lines and their share of all answers (`tail_steps`), and by
  global in-entry the light they found (`tail_light`: where never-mixed light lands).
- **The form a source's light enters the solve by** is given to the read by the lamp side (6.6:
  every light of a source enters the solve exactly once, as field on the exits where it emits or as
  its rows by lines; the read never derives it: `ReadInputs::source_in_field`, by cell).

  A source carried by RAYS (a point, a spot, a directional light; every source in the comparison
  setting): everything as above.

  A source carried by FIELD (an area lamp, the sky): its light is in the solved field from its
  emission (the lamp side laid it on its own exits as `S`): no connection is made to it at any
  event; the emission term at an event the weight is pushed through is the maps' of its pencils
  (7.1), and the arrival read from the solved field holds all of its light, so a line that has read
  the field counts no emission of it again, also after ray lines (that light went through the bins);
  the camera's own line that sees the emitter counts its emission as always.

  The read may read only if every RAYS-carried source can be connected to.
- **The short cut** (off by default, `ReadOptions::skip_ray_only`): where the lamp side's
  sequences (6.6) say that no never-mixed light that took a ray line lands on the in-entry the
  line read (`ReadInputs::never_mixed_landed`, by global in-entry, empty when not given), the
  ray-only line is left out (`tail_skipped`). The picture equals the general path within noise
  (measured on mirror_wall and room_glass with the lamp side's sequences).
- **`L(p)`**, the reader's own light, is the event's direct light by connection per unit
  weight plus the mean of the same lattice's lines read at `e = inf` (each line's value, its
  later events' direct light included, per unit weight): made for `0 < e < inf` only, by a
  pass of the same lines that has its own count (`bare_steps`).
- **A camera line that reaches a cell with no ray part** (it has no edges) reads that cell's
  out-field: the radiance of `u` at the out-entry that holds (the point, the direction back
  toward the camera), and ends. Its picture is the bins' mean: constant over an out-entry's
  piece and direction square, so a bin's outline shows in it wherever the light is not
  uniform there; that is the cell's declaration (a cell that wants no outline gives rays).
- **A cell that gives the field part only** (`Gives::FIELD_ONLY`) has declared that its light is its
  bins (the same statement as a field-carried source: its light enters the solve as field), whatever
  stand-in ray part the framework bound to it (the table ray part, 5.1).

  At any finite `e` a camera line or a reader's line that meets it is read as a cell with no ray
  part: it reads the out-field at the entry it would leave by, reversed, and ends; the rule of
  section 7 is not asked (the declaration is the premise: its bins are its resolution), and its
  ray-only continuation does not exist (a cell that gives the field only has no never-mixed light:
  what the lamp side lays there is field). At `e = 0` nothing changes: every line is a ray and the
  stand-in ray part is walked (the rays-only equivalent).
- **Cuts.** A line is cut when the largest channel of its weight is at most `walk_cut_weight`, or
  after `max_events` events or `max_steps` answers.

  A path of the read can be given a cap of its own (the key `me`, counted from the camera's event;
  0, the default: only the scene's bound): the last event is read as any other and what it would
  have spawned is lost. The cap is the read's alone; `max_events` is the scene's and the solve's
  walks keep it.

  A glass vessel takes four events each way through, so a cap of 8 ends every path behind it: over a
  whole picture that is less than .1 % of the light, but it is all of it where two bottles stand one
  behind the other, a black line in place of a green glow. Without it the reads follow 3 to 10 %
  more segments in scenes with glass (Flight, `workshop`, `reading_room`, `blog_spheres` at 960 x
  540), for a path that has lost its light ends by itself.
- **Determinism.** Every random number is keyed by (pixel, sample, line's key, purpose).

A closed-form example: in a closed room of diffuse slabs with a constant in-field `L0`
and no source, the expected pixel radiance is `rho L0`. For `e = 0`, compare the read by
blocks with the rays-only walk on the same cells and camera.

## 7.1.1 The expanded read and its gather (`push`, `gather`)

The read by look-up is expanded `push` times (formulation 9.3.1, (PUSH)): the pixel's weight goes
through `push` integrating events before a solved value is read. The sum over the directions at such
an event is the GATHER. `push=0` is the row of the camera's own event. The options are
`ReadOptions::push` and `gather`. The lines after a mirror, glass or a narrow lobe stay lines until their first integrating
event; there the same gather applies.

`gather=` names the realisation. The default of `read_scene` is `push=1` with `gather=split`.

| `gather=` | what it is |
| --- | --- |
| `lines` | a `g x g` lattice of the event's own draws: the reference |
| `rank` | `g^2` shifted rank-one points of the sample square |
| `angular` | finite angular domains, two pushes |
| `split` | the lines of the cell's own sample square, with the field read at their ends: what Ray, Hybrid and Flight go by; the default |

The default CLI lookup uses `reader=flight` with `gather=split g=2 gd=1 reps=1 leaves=0 lobes=1
shell=1` (`shell=2` for Ray and Hybrid); `gather=split` without a reader retains
`leaves=1024 gd=4 shell=1`.

Explicit settings take precedence. `push=0`, `read=lines` and explicit `gather=lines` have defaults of
their own.

### The reference realisation (`gather=lines`)

At the camera's integrating event a `g x g` lattice of the event's own field-law draws, each
followed by the carrier to its next event, where the row is read (look-up).

### Shifted rank-one gather (`gather=rank`)

The settings are `read=lookup push=1 gather=rank g=8 lat=1 reps=1`. Like `lines`, but use `N=g^2`
points in the cell's own sample square. Point `j` is `((j+1/2)/N, ((j*a mod N)+1/2)/N)` plus a
common keyed shift, modulo one. The stride `a` is 3 for `g=2,4`, 27 for `g=8,16` and `g+1`
otherwise. Each projection visits every stratum before the shift.

For the growing family `a=g+1`, no fixed nonzero integer frequency `(u,v)` satisfies `u+a*v=0 mod N`
for all large `g`; each fixed nonconstant Fourier mode eventually integrates to zero. This concerns
the sample square, not convergence of the solved field.

Each draw still calls the event's own law and has share `1/N`. No neighbouring radiance or
visibility is reused. This requires expansion (`push >= 1`).

Use `g=16` for a higher quality still with rare reflected lamp hits. With `reps>1` each shifted
gather is repeated even if its first draws all have zero weight. Repetitions can resample direct
lighting too; `g=8 reps=4` is therefore not the same work or the same point set as `g=16 reps=1`.
The reported standard error concerns repetitions only, not bias or field discretisation; one
repetition gives no estimate.

Count real carried lines including fallback and repeated work, not just lattice positions. Bright
outliers can remain; this is not a denoiser.

### Finite angular domains (`gather=angular`)

The settings are `read=lookup gather=angular push=2 g=2 leaves=1024`. The same camera functional
(PUSH, formulation 9.3.1); the expansion count and its quadrature are separate choices. Before the
loop record the public product names. After the loop bind their fields from the retained solution,
never a trial solve. A camera event keeps the ordinary emission, connection and discrete slots. Only
the continuous term below changes.

* General path. Integrate the field law on the cell's own sample square with its weights, not
  uniform solid angle.

  At two pushes use `(2g)^2` equal-weight shifted rank points. The next wide draws use a digitally
  shifted 2-D net per next cell, in order of arrival, independent of the first shift. Slots keep
  their own keys. At other positive expansion counts probe two halves of each of `g^2` tiles, split
  the half of the tiles with greatest squared RGB contrast into three strips each, and draw
  independently on every final domain with its area weight. Probes count as work, not light.

  A table ends the line by its boundary values. The usual line, source and segment rules apply.
* Optional finite-domain quadrature, two pushes only. `leaves=0` disables it. DIFFUSE_SUPPORT
  certifies an opaque Lambert reflection law with the geometric normal and a constant albedo per
  lent triangle, including reflection on emitting surfaces. It does **not** certify constant
  lighting. Only use complete supports with unchanged passes and complete analytic surface emission,
  no participating medium. The formula kind certifies untextured uniform surfaces with `certify=1`.
  A point certificate alone cannot certify the intervening area.

  Before the loop split at contacts and refine the largest areas up to half the requested leaf
  count. After the loop sample a public RADIANCE reflection row on each support.

  For each new point integrate these reflected values and the separately declared emitters with
  their visible projected solid angles divided by pi, times the local albedo. Split where two
  children of areas A,B and values u,v remove the most integrated squared variation, `AB/(A+B)
  |u-v|^2`. At a certified camera point integrate the resulting piecewise constant reflection, again
  with projected solid angle.

  A shared candidate list only excludes geometrically impossible pairs; individual visibility and
  light are evaluated at the pixel. Eligibility failure takes the entire general integral, not a
  second point-sampled complement. The two paths are different finite approximations, not identical
  finite pictures.

  Compare with `gather=rank push=2 g=4` at the same first draw count as angular `g=2` without
  projection; the shipping rank setting has one push. Count the post-loop projection and the printed
  pixel geometric units as well as the lines. The raw combined count alone is not a work comparison.

### Split Gather (`gather=split`)

The one-push lookup separates two representations of the **same incident term**. In the general
case use the cell's own sample square and rank lattice. No private geometry is required. Stratify
the first narrow lattice (below), including the next discrete response in the selected path;
keep distinct delta branches. Direct connections, emission and the receiver's segment remain local.
This is a checkpoint of an approximate quadrature, not a new transport equation.

A first lattice of narrow slots is divided into at most `lobes` strata (`0`: full lattice), and one
slot goes on for each (of an undivided lattice 8 where the lobes are over half of a camera event's
response in a channel, 7.1). Ray and Flight pick it by its weight and divide by that chance.
Whichever it is, it brings the weight of the whole stratum.

The slots of one lobe weigh very differently, for at a flat view most of them stand at angles the
lobe hardly reflects to, or under the surface: picked evenly, one in four to five would carry four
times the lobe's weight, a bright pixel, and the others next to nothing, a dark one. The same holds
for the one slot that goes on where a path has met a lobe before.

The surface lamps seen through the lobe are asked through a slot picked evenly (`p / (p + b)`,
`readers.md` 7.1): the slots share the lobe's response equally, so that one stands for all of it.

The other readers pick one slot uniformly within each stratum and multiply by its size. The selected
path also estimates its next discrete response, without spawning the other slots again. This changes
the variance.

**The optional projection** (`leaves` > 0). Use the angular plan and after-loop public reflection
rows, with a distinct split product bound to this solution. Eligible opaque axial diffuse supports
use a partition with centroid radiance. Bound other eligible unchanged-passage triangle sets by
their world boxes (up to eight); an unsupported layout or row leaves the general path.

For a certified diffuse receiver let M be the union of the boxes' angular footprints and dμ = cos θ
dω/π. Compute ρ ∫_{outside M} L_h dμ by polygon clipping, including M among the clipping cones.
Compute ρ ∫_M L dμ by tracing only in M.

A box is **not** an opacity test. Project its facing sides onto the cosine disk, subtracting
previous boxes in both mass and sampling. Draw n = max(1, nearest integer to μ(M) g²) conditional
samples with weight ρ μ(M)/n. A bounded rejection batch either succeeds before any traversal or is
discarded; the independent rank fallback uses indicator(M) with the original 1/g² weight.

If projection fails, discard both parts and use the whole domain.

Share clipping plans in world tiles (side 2/5 of the source extent per square root of leaf count).
At eighth-tile spacing solve for the deterministic complement with unit reflectance on demand;
assign boundary nodes to their floor tile. Multiply by the actual receiver reflectance once.

Use point integration within three steps of another wall's bounds or a box, blending to bilinear
weights with a cubic smoothstep by five steps. Missing weights go to point integration. Nothing
random is interpolated.

All plans and nodes expire with the projection; charge even first use. Increasing g or repetitions
alone cannot remove source and interpolation errors. In particular this is not an exact shortcut for
arbitrary cell laws. Use leaves=0 for the general path.

#### Shell control on split samples

`shell` bounds the inverse survival weight (integer 1–16, default 1: no thinning).

For `shell>1` the four-point fallback rule uses a shifted base-two net instead of the rank-one rule:
j/4 on the first axis and (1+bit_reverse_2(j)) mod 4 divided by four on the second. Before the
common random shift each half-by-half quadrant gets one point and each quarter strip gets one. Each
shifted sample still has uniform marginal law on the public sample square.

No change to conditional proposals, other sample counts or `shell=1`. Thus compare the two
estimators in expectation, not by matching individual directions at this budget.

After the cell has answered a gather sample with a straight PASS and its segment has been accounted
for, use the incoming entry (`xu` per measure) before crossing the gap. If not selected for control,
try the actual destination's outgoing entry (`u` per measure) on entry, excluding sources and
field-only destinations. Only the first crossing of a sampled field direction qualifies.

Do not predict internal passage, change the camera's direct term, or replace any mandatory sharp
branch. The projected complement, if present, is separate; this applies only to the remaining
samples.

For a valid entry, let b be the radiance and d the sum of its position and direction differences,
both weighted by the current packet's channel weights. Exclude tails already at the walk limit.

Use p=max(1/shell, min(1, 2 max(d)/max(b))). This relative variation is a proxy, not a bound.
Missing differences, invalid or dark entries and unresolved controls continue without thinning.

At most one control is used. If p<1, B is b times the estimator share; return B on rejection and
otherwise add (1−1/p)B and continue with the share divided by p. The physical weight and all
subsequent sample keys stay unchanged. Thus B+Z(F−B)/p targets the same continuation F even when the
field contains light also sampled by connection. The finite sample can be signed.

The shell lookup and coin are additional operations, not free saved segments. This is an
approximation of the original read in expectation, not a correction of errors already in the solved
field.

## 7.2 A pencil of regular lines: its visibility, once, for all the cells that lend triangles

A line asked alone is "where does this line go?", and the walk (5.1, carry) answers it by going from
cell to cell. A **pencil** is a whole set of REGULAR lines that share one origin (a point light, a
spot, the camera) or one direction (a directional light), laid on a regular lattice.

Its visibility is not many independent questions: it is ONE MAP from the lattice to what each line
meets first, and for the cells whose content is triangles it can be made at once, by rasterisation.

The result is a picture that is kept and looked up (an identity and a distance a lattice point), its
error is the lattice's resolution (never noise) and its cost is known before it runs (triangles
times the lattice points they cover). This is what the ability `LENDS_TRIANGLES` (5.1) is for: a
cell whose content is triangles lends them with their pose and their keys, and the short cut across
its boundary is this map; the general path (the walk) stays, and every use of the map has the
identity below against it.

### The pencil

A pencil is a list of VIEWS, each a lattice of `W x H` lines. A frustum (the camera, a spot) is one
view, a full sphere about an origin six (the faces of a cube, each a frustum of 90 degrees),
parallel lines (a directional light) one view.

The lattice point `(i, j)` has the coordinates `a = -1 + h_a (i + 1/2) + s_a`, `b = b_lo + h_b (j +
1/2) + s_b` (rows from the top; `h_a = 2 / W`, `h_b = (b_hi - b_lo) / H` the steps, the FACE `a in
[-1, 1]`, `b in [b_lo, b_hi]` with `[-1, 1]` for a whole face, `[-1, 0]` for the half face of a
hemisphere's cube, and `s_a, s_b` the offset of the pencil, below), and its line starts at the
origin `O` along `D = f + a A_x + b A_y` (perspective) or at `C + a A_x + b A_y` along `f`
(parallel), with `f`, `A_x`, `A_y` mutually orthogonal (a perspective view's `A_x`, `A_y` are the
tangent-plane vectors at unit distance, so that the camera's pencil is exactly the camera's
pixel-centre lines).

A lattice point stands for a solid angle (perspective: the exact solid angle of its lattice cell cut
to the face, which sums to `4 pi` over a cube) or an area across the lines (parallel).

A HEMISPHERE's cube is oriented about its axis: ONE WHOLE FACE (the face about the axis, `W x W`)
and FOUR HALF FACES (the four side faces cut at the horizon, `W x W/2`, `b in [-1, 0]`, the cells
square): every direction above the horizon is on one view and none below it, and the cells' solid
angles sum to `2 pi`.

Every pencil is offset by a key: the lamp end shifts each pencil's lattice along both coordinates by
`s_a, s_b` in `[-1/W, 1/W)` (half a cell either way), keyed by (stream, cell, pencil), and adds one
border row and column (`W + 1` points, the first at the face's edge) so that the cells' union covers
the face whatever the offset; the points' coordinates, the lines' starts and directions, the exact
solid angles and the disc overlaps (a border cell's part outside the face carries nothing), the
raster's coordinate arrays, the map's look-up and the read's ramp all go by these coordinates, so no
two pencils alias an edge the same way.

### The map

For every lattice point the first thing its line meets, and nothing else: no light is computed from
it. It is one of these.

- `SURFACE`: an event of a cell (the cell, the cell's key of what was met (`Visibility::key`: the
  lent triangle), the distance along the line (perspective: the distance along the line from the
  origin, not the depth of a projection), the side met and the unit normal of that side).
- `ABSORBED`: the cell took the line: the back of a one-sided surface, or a cell with no ray part.
- `TURNED`: a cell's pass that turns the line; the pencil ends there, for the lines after it share
  no origin or direction.
- `EMITTER`.
- `UNRESOLVED`: the cell ended the line by a work budget, a line trapped in glass:
  `Answer::unresolved`, the weight it still carried, counted apart and neither absorbed nor lost.
- `NONE`: the line leaves every region.

One interface, `make_map(carrier, pencil, mode)`, two realisations of the same object:

- **BY LINES** is the carrier's walk of every lattice line (the general path, every cell): from the
  cell that holds the origin or from the empty space, to the first answer that is not a pass that
  keeps the direction. It is what a camera line does in `carry/walk` stopped at its first meeting.
- **BY RASTER** takes the lent triangles of every cell with `LENDS_TRIANGLES`, placed by the cell's
  pose, and rasterises them into the lattice.

  For a triangle `p_0 p_1 p_2` with `n = (p_1 - p_0) x (p_2 - p_0)` the line of direction `D` from
  `O` meets it ahead of `O` exactly when the three edge functions `E_k(D) = D . ((p_k - O) x
  (p_{k+1} - O))` all have the sign of `V = n . (p_0 - O)`. Each `E_k` is affine in `(a, b)` (its
  coefficients are three dot products), `S = n . D = E_0 + E_1 + E_2`, `E_k / S` are the barycentric
  coordinates and the distance along the line is `|D| V / S`, exact: the intersection of the line
  with the triangle's plane.

  For parallel lines the same with `E_k(o) = f . ((p_k - o) x (p_{k+1} - o))` (affine in the lattice
  coordinates too), the sign of `n . f`, and the distance `n . (p_0 - o) / (n . f)`, which must be
  positive.

  Nothing is clipped: the signs say where the triangle is ahead of the origin, so a triangle that
  crosses the plane through the origin across the axis is simply tested on the whole lattice and one
  that lies wholly behind it is set aside. Of the lattice only the box of the triangle's projection
  is tested (widened by one point, so that no rounding of the bound decides a point).
  - *One tie rule.* The edge function of the edge `(q, p)` is exactly the negative of that of `(p,
    q)` (the cross product, the dot products and the affine form are antisymmetric in rounding), so
    of two triangles that share an edge the gradients of the edge functions over `(a, b)` are
    opposite, and a lattice point on the edge (an edge function exactly 0) belongs to the triangle
    whose gradient increases along `a` (along `b` where it does not move along `a`): to exactly one
    of the two, never to both and never to neither (a half-open fill rule).

    Of two hits at the same distance (a line through a seam, two surfaces in contact in one plane)
    the back side wins, because the line reaches it from inside the cell it travels in before it
    reaches the cell behind, then the lower cell and key; so the result does not depend on the order
    of the triangles.
  - *The cells that do not lend* (an analytic sphere, a medium, the hand-written cells:
    `holds_unlent_content`) are answered by lines for the lattice lines that cross their region (a
    test on the region's planes) and merged by distance: the cell's answer depends only on the line
    and the cell, so it is what the walk would meet in that cell. The map of the two realisations is
    the same object.

### The identity of the two realisations (9)

Raster against lines on the same lattice: the same kind, cell and key (where both know it: an
`ENDED` answer carries no record, so the back of a one-sided surface has no key by lines), the same
side and the distance to rounding (`pencil_distance_round`), at every lattice point except those on
an edge. A lattice point of another class is counted.

- TIED: the same distance, another piece (a seam shared by two pieces, where the two realisations'
  tie rules differ).
- BAND: different, and a lattice point within one step of it holds another piece, in either map (the
  line passes within the lattice's spacing of an edge as the lattice sees it).
- UNEXPLAINED: a fault; there is none.

Because both realisations ask the same question of the same lattice lines, the classes TIED and BAND
hold only the lines that pass exactly through an edge or a vertex (rounding decides there; the
walk's strict test can pass through the crack between two triangles where the raster, which owns
every edge point, hits one): their share is 0 on most scenes, 1.5e-4 on dining's camera lattice and
6.9e-4 on the light cube of `two_boxes`, whose edges lie on rational planes through the light
(below).

Measured (`pencil_camera`, `pencil_light`, `pencil_lamp_end`; `room`, `steps` and the glass-ball
arrangement), a lattice point is AGREE, TIED, BAND or UNEXPLAINED. The camera's lattice is 480 x 300
(dining 960 x 540), the light's cube `6 x n x n`, the lamp end's `6 x 128 x 128`; the sides agree
wherever the distances do (0 sides wrong), the worst relative difference of two distances is about
1e-14 (fp64; 1e-6 under fp32 with the fp32 numerics file).

`room + glass ball` is the arrangement that mixes cells that lend with one that does not (a
hand-written glass ball on the floor: the raster answered the 21 438 camera lines and 694 light
lines that cross its region by lines and merged them).

| scene | camera lattice: points, agree, tied, band | light cube 6 x n x n: points, agree, tied, band | lamp lattice 6 x 128 x 128: points, agree, tied, band |
| --- | --- | --- | --- |
| room | 480 x 300: 144 000, 144 000, 0, 0 | n = 64: 24 576, 24 576, 0, 0 | 98 304, 98 304, 0, 0 |
| steps | 480 x 300: 144 000, 144 000, 0, 0 | n = 96: 55 296, 55 295, 1, 0 | 98 304, 98 304, 0, 0 |
| slit | 480 x 300: 144 000, 144 000, 0, 0 | n = 64: 24 576, 24 576, 0, 0 | 98 304, 98 304, 0, 0 |
| two_boxes | 480 x 300: 144 000, 144 000, 0, 0 | n = 64: 24 576, 24 559, 1, 16 | 98 304, 98 300, 1, 3 |
| mirror_wall | 480 x 300: 144 000, 144 000, 0, 0 | n = 64: 24 576, 24 576, 0, 0 | 98 304, 98 304, 0, 0 |
| rough_row (10 balls) | 480 x 300: 144 000, 144 000, 0, 0 | n = 64: 24 576, 24 576, 0, 0 | 98 304, 98 304, 0, 0 |
| dining | 960 x 540: 518 400, 518 322, 78, 0 | n = 64: 24 576, 24 576, 0, 0 | 98 304, 98 304, 0, 0 |
| room + glass ball | 480 x 300: 144 000, 144 000, 0, 0 | n = 64: 24 576, 24 576, 0, 0 | 98 304, 98 304, 0, 0 |

The classes are as empty on the other lattices the check runs.

- The floor's two triangles under parallel lines whose lattice falls on the floor's diagonals (8 x
  8, dyadic numbers: 3 points exactly on the shared edge are TIED, the other 61 AGREE, no point
  falls in a crack and each is covered by exactly one of the two triangles).
- A point light inside a closed mesh (6 144 lines start inside the cell and are absorbed by back
  faces: all AGREE).
- The camera of `steps` at widths 64, 128 and 256 (no edge point at all).

The edge share is therefore a property of the scene's coincidences: `two_boxes` (whose edges lie on
rational planes through the light) has 17 of 24 576 at `n = 64` and 4 of 98 304 at `n = 128`;
dining's 78 are in 518 400.

### The look-up (the stored channel of a pencil): three values and a resolve

`visible(map, carrier, point)`: is the point seen from the pencil's origin (along its direction)?
The map answers SEEN, HIDDEN or UNSURE, and `visible_exact` resolves an UNSURE point by ONE line of
the general path (the transmittance of the segment from the point's own cell to the origin, as a
connection takes it; counted).

The map with its resolve is therefore exact: an identity against lines on every point, not a premise
that falls with the size; the lattice's size is only a cost knob, since a finer map leaves fewer
points to resolve.

What lets the map say "not sure" is that the raster keeps more than the line of each lattice point.
For every lattice CELL (the rectangle `(a, b) +- (1 / W, 1 / H)` about a lattice point, in the
lattice coordinates) it records what ALL the lines through the cell may meet among the lent
triangles.

A triangle overlaps the cell when its three edge functions, each taken at its extreme over the cell
(the centre value plus the reach of its gradient, plus a rounding slack of `pencil_distance_round`),
are not all negative: a test that never misses an overlap.

The cell keeps two summaries of the triangles that overlap it, the point's lattice cell being the
one that holds its projection. Every triangle that the segment from the origin to the point crosses
projects into that cell, so it is among them.

#### By plane

The planes of the triangles (coplanar to rounding, either way up; up to `PENCIL_CELL_PLANES` = 8,
then `overflow`), and for each plane whether ONE triangle of it has the four corners of the cell
strictly inside (then every line through the cell crosses that triangle).

For each plane: if the point is not behind it (the origin's side holds the point, or the point is on
it: it is on that surface) the segment from the origin to the point does not cross the plane and the
plane does not matter; if it is behind, the segment crosses the plane, which blocks when one
triangle covers the cell and may when none does.

#### By surface

A facet edge inside a smooth surface is not an edge of visibility. For one pencil the lent triangles
are joined across the edges that two of them share EXACTLY (every coordinate of the two corners
equal, the two triangles running the edge in opposite directions) when they face the origin alike
(the side of its plane the origin or, for parallel lines, the direction is on): the CONNECTED
SAME-FACING COMPONENTS, the surfaces the pencil sees.

An edge of a component that has no neighbour (a boundary), a neighbour that faces the other way (a
silhouette) or a neighbour edge-on to the origin is CUT.

The adjacency is found once for a cell and once for the edges between cells ("What is made once"
below), the components once for an origin, in the cells that its views meet and those that hang
together with them by such edges, so that a surface has the same number whichever of its ends a view
meets.

For each surface that reaches the cell the raster keeps (up to `PENCIL_CELL_GROUPS` = 6):

- `open`, a cut edge of the surface crosses the cell (the line of its plane through the origin
  passes within the cell's reach: a bound that never misses).
- `sheets`, how many times the line through the centre of the cell meets the surface (0, 1, 2 for
  two or more).
- Bounds, never narrower than the truth, on the distance at which the lines through the cell meet
  the planes of its triangles there (the nearest and the farthest of the four corner lines' meeting
  points, the nearest point of the quadrangle they make to the origin if the foot of the plane's
  perpendicular lies outside it; for parallel lines the distance is linear and the corners give it
  exactly).

#### Why the surface rule is sound

Take a surface with no cut edge across the cell. Seen from the origin all its triangles face alike,
so the projection of the surface onto the lines through the cell is a local one-to-one map
(orientation-preserving, with every fan around a corner closing, since all its edges are shared),
and the part of the surface inside the cone of the cell is compact with its boundary on the cone's
sides (no boundary or silhouette edge inside). Such a map onto the cone, a disc, has one degree:
every line of the cone meets the surface as many times as the centre's line does, `sheets`.

When that is once, the map is one to one, and the line from the origin to a point of the surface
that lies in the cell meets the surface first, and only, at that point: a connected patch that faces
the origin without a silhouette cannot hide a point of itself. (A surface met twice, such as the
turns of a spiral ramp seen along its axis, can: that is `sheets` = 2, and the rule says UNSURE.)

Then, for the point `x` at the distance `d` and its own triangle given (the cell's key of what the
point lies on):

- SEEN when its own surface has no cut edge across the cell, is met once, and every other surface
  that reaches the cell is wholly beyond `x` (its nearest bound is at least `d`).
- HIDDEN when another surface that has no cut edge across the cell, and is met at least once, is
  wholly nearer than `x` (its farthest bound is below `d`: it covers every line of the cell, so the
  segment crosses it).
- UNSURE otherwise.

HIDDEN needs no key. The plane rule is the case of a component that is one plane; each rule is sound
alone and the answer is the first that is SEEN or HIDDEN.

#### Else UNSURE, by reason

- `silhouette` (the point's own surface is cut in the cell, or by plane: a plane is crossed and no
  triangle covers the cell).
- `other surface` (another surface may stand between).
- `overflow` (more planes or surfaces than the cell keeps).
- `fold` (the own surface is met more than once).
- `no key` (the point's triangle is not given or is not a lent one).
- `unlent` (the segment crosses the region of a cell that holds content and does not lend: the map
  carries their list, and the segment is tested against their regions).
- Uncovered (no view holds the point).
- `no cells` (a map by lines knows the lines of the lattice points, not the cells between them).

#### What it assumes

It assumes three things.

- A cell of the kind that lends answers a line with the first of its lent triangles it meets (what
  `LENDS_TRIANGLES` states: the identity of the two realisations, above, and the table below check
  it).
- Triangles which share an edge share the two corners exactly (a mesh clipped by the regions' planes
  has its clip points computed apart, so its pieces do not match across a clip and the clip is a
  boundary: more UNSURE, never a wrong answer).
- A lent triangle edge-on to the origin has zero projected area from it: the lines that meet it are
  a null set of the lattice's lines (A5), so the raster skips it and its neighbours' edges are cut.

A feature thinner than the lattice is no way to be wrong: a rod between the lines of the lattice
still overlaps a cell and makes it `other surface`, `silhouette` or `overflow`.

#### Measured

By `pencil_light`: the camera's first hits of each scene, asked of the map of a light's pencil at
three sizes (`n x n` a view; the point light's cube six views; a point the spot does not reach is
not asked).

"Wrong sure" are SEEN or HIDDEN answers that differ from the general path's, "wrong exact" the
look-up with its resolve against the general path. The share resolved by a line is given as it is by
the surface rule and, in brackets, as it is by the plane rule alone. Over the 45 rows both are 0.

| scene, light | n | asked | SEEN | HIDDEN | UNSURE: resolved by a line | share (by the plane rule alone) | share x n | why UNSURE | wrong sure | wrong exact |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| steps, point | 32 | 144 000 | 115 168 | 1 551 | 27 281 | 1.89e-01 (1.97e-01) | 6.06 | overflow 4232, silhouette 13950, other surface 9099 | 0 | 0 |
| steps, point | 64 | 144 000 | 135 024 | 2 484 | 6 492 | 4.51e-02 (8.49e-02) | 2.88 | overflow 1348, silhouette 1316, other surface 3828 | 0 | 0 |
| steps, point | 128 | 144 000 | 137 821 | 3 081 | 3 098 | 2.15e-02 (3.41e-02) | 2.75 | overflow 659, silhouette 745, other surface 1694 | 0 | 0 |
| steps, spot | 48 | 77 409 | 67 532 | 1 191 | 8 686 | 1.12e-01 (2.12e-01) | 5.39 | overflow 3216, silhouette 1967, other surface 3503 | 0 | 0 |
| steps, spot | 96 | 77 409 | 71 788 | 1 897 | 3 724 | 4.81e-02 (1.03e-01) | 4.62 | overflow 1250, silhouette 761, other surface 1713 | 0 | 0 |
| steps, spot | 192 | 77 409 | 73 210 | 2 419 | 1 780 | 2.30e-02 (5.14e-02) | 4.42 | overflow 561, silhouette 449, other surface 770 | 0 | 0 |
| steps, directional | 48 | 144 000 | 45 591 | 84 090 | 14 319 | 9.94e-02 (2.24e-01) | 4.77 | overflow 7087, silhouette 1263, other surface 5969 | 0 | 0 |
| steps, directional | 96 | 144 000 | 46 891 | 92 577 | 4 532 | 3.15e-02 (1.08e-01) | 3.02 | overflow 1539, silhouette 563, other surface 2430 | 0 | 0 |
| steps, directional | 192 | 144 000 | 46 891 | 95 193 | 1 916 | 1.33e-02 (4.37e-02) | 2.56 | overflow 416, silhouette 371, other surface 1129 | 0 | 0 |
| slit, point | 32 | 144 000 | 3 542 | 131 752 | 8 706 | 6.05e-02 (1.46e-01) | 1.94 | silhouette 2783, other surface 5923 | 0 | 0 |
| slit, point | 64 | 144 000 | 5 293 | 134 279 | 4 428 | 3.07e-02 (7.20e-02) | 1.97 | silhouette 1523, other surface 2905 | 0 | 0 |
| slit, point | 128 | 144 000 | 6 469 | 135 019 | 2 512 | 1.74e-02 (3.74e-02) | 2.23 | silhouette 1044, other surface 1468 | 0 | 0 |
| two_boxes, point | 32 | 144 000 | 115 454 | 19 876 | 8 670 | 6.02e-02 (8.69e-02) | 1.93 | silhouette 4341, other surface 4329 | 0 | 0 |
| two_boxes, point | 64 | 144 000 | 118 765 | 21 513 | 3 722 | 2.58e-02 (4.73e-02) | 1.65 | silhouette 1778, other surface 1944 | 0 | 0 |
| two_boxes, point | 128 | 144 000 | 119 493 | 21 845 | 2 662 | 1.85e-02 (3.00e-02) | 2.37 | silhouette 1458, other surface 1204 | 0 | 0 |
| rough_row (10 balls), point | 32 | 144 000 | 82 813 | 6 201 | 54 986 | 3.82e-01 (5.21e-01) | 12.22 | silhouette 24237, other surface 30749 | 0 | 0 |
| rough_row (10 balls), point | 64 | 144 000 | 104 089 | 9 590 | 30 321 | 2.11e-01 (4.23e-01) | 13.48 | silhouette 17597, other surface 12724 | 0 | 0 |
| rough_row (10 balls), point | 128 | 144 000 | 113 383 | 11 633 | 18 984 | 1.32e-01 (3.83e-01) | 16.88 | silhouette 13506, other surface 5478 | 0 | 0 |
| open_sky, point | 48 | 144 000 | 116 382 | 24 818 | 2 800 | 1.94e-02 (5.02e-02) | 0.93 | silhouette 2135, other surface 665 | 0 | 0 |
| open_sky, point | 96 | 144 000 | 116 684 | 25 975 | 1 341 | 9.31e-03 (2.41e-02) | 0.89 | silhouette 1022, other surface 319 | 0 | 0 |
| open_sky, point | 192 | 144 000 | 116 716 | 26 651 | 633 | 4.40e-03 (1.18e-02) | 0.84 | silhouette 476, other surface 157 | 0 | 0 |
| open_sky, spot | 48 | 8 282 | 7 238 | 712 | 332 | 4.01e-02 (4.01e-02) | 1.92 | silhouette 332 | 0 | 0 |
| open_sky, spot | 96 | 8 282 | 7 238 | 843 | 201 | 2.43e-02 (2.43e-02) | 2.33 | silhouette 201 | 0 | 0 |
| open_sky, spot | 192 | 8 282 | 7 238 | 940 | 104 | 1.26e-02 (1.26e-02) | 2.41 | silhouette 104 | 0 | 0 |
| open_sky, directional | 48 | 144 000 | 112 544 | 13 094 | 18 362 | 1.28e-01 (1.70e-01) | 6.12 | silhouette 15527, other surface 2835 | 0 | 0 |
| open_sky, directional | 96 | 144 000 | 113 643 | 22 820 | 7 537 | 5.23e-02 (8.57e-02) | 5.03 | silhouette 6073, other surface 1464 | 0 | 0 |
| open_sky, directional | 192 | 144 000 | 114 389 | 24 581 | 5 030 | 3.49e-02 (5.64e-02) | 6.71 | silhouette 4307, other surface 723 | 0 | 0 |
| room + glass ball, point | 32 | 144 000 | 126 146 | 0 | 17 854 | 1.24e-01 (1.24e-01) | 3.97 | unlent 17854 | 0 | 0 |
| room + glass ball, point | 64 | 144 000 | 126 146 | 0 | 17 854 | 1.24e-01 (1.24e-01) | 7.93 | unlent 17854 | 0 | 0 |
| room + glass ball, point | 128 | 144 000 | 126 146 | 0 | 17 854 | 1.24e-01 (1.24e-01) | 15.87 | unlent 17854 | 0 | 0 |
| room + glass ball, spot | 32 | 22 011 | 18 067 | 0 | 3 944 | 1.79e-01 (1.79e-01) | 5.73 | unlent 3944 | 0 | 0 |
| room + glass ball, spot | 64 | 22 011 | 18 067 | 0 | 3 944 | 1.79e-01 (1.79e-01) | 11.47 | unlent 3944 | 0 | 0 |
| room + glass ball, spot | 128 | 22 011 | 18 067 | 0 | 3 944 | 1.79e-01 (1.79e-01) | 22.93 | unlent 3944 | 0 | 0 |
| room + glass ball, directional | 32 | 144 000 | 80 039 | 43 422 | 20 539 | 1.43e-01 (2.66e-01) | 4.56 | unlent 4645, silhouette 7175, other surface 498, no key 8221 | 0 | 0 |
| room + glass ball, directional | 64 | 144 000 | 82 148 | 46 328 | 15 524 | 1.08e-01 (1.79e-01) | 6.90 | unlent 9143, silhouette 2249, other surface 175, no key 3957 | 0 | 0 |
| room + glass ball, directional | 128 | 144 000 | 82 781 | 47 394 | 13 825 | 9.60e-02 (1.38e-01) | 12.29 | unlent 11534, silhouette 550, other surface 81, no key 1660 | 0 | 0 |
| dining, point | 64 | 99 705 | 59 128 | 5 435 | 35 142 | 3.52e-01 (3.98e-01) | 22.56 | overflow 20178, silhouette 2401, other surface 12563 | 0 | 0 |
| dining, point | 128 | 99 705 | 67 988 | 11 463 | 20 254 | 2.03e-01 (3.20e-01) | 26.00 | overflow 10206, silhouette 1513, other surface 8535 | 0 | 0 |
| dining, point | 256 | 99 705 | 73 759 | 15 694 | 10 252 | 1.03e-01 (2.80e-01) | 26.32 | overflow 5064, silhouette 1171, other surface 4017 | 0 | 0 |
| dining, spot | 64 | 51 439 | 18 906 | 6 146 | 26 387 | 5.13e-01 (6.12e-01) | 32.83 | overflow 16421, silhouette 1118, other surface 8848 | 0 | 0 |
| dining, spot | 128 | 51 439 | 25 105 | 11 217 | 15 117 | 2.94e-01 (5.11e-01) | 37.62 | overflow 8542, silhouette 1190, other surface 5385 | 0 | 0 |
| dining, spot | 256 | 51 439 | 28 824 | 14 744 | 7 871 | 1.53e-01 (4.65e-01) | 39.17 | overflow 4393, silhouette 933, other surface 2545 | 0 | 0 |
| dining, directional | 64 | 99 705 | 55 770 | 5 123 | 38 812 | 3.89e-01 (4.19e-01) | 24.91 | overflow 26289, silhouette 1837, other surface 10686 | 0 | 0 |
| dining, directional | 128 | 99 705 | 68 230 | 9 432 | 22 043 | 2.21e-01 (2.63e-01) | 28.30 | overflow 14386, silhouette 1618, other surface 6039 | 0 | 0 |
| dining, directional | 256 | 99 705 | 73 315 | 12 703 | 13 687 | 1.37e-01 (2.12e-01) | 35.14 | overflow 7391, silhouette 2134, fold 222, other surface 3940 | 0 | 0 |

The cost of a row is the map made once (its triangles submitted and lattice points tested, which the
table of counts below gives) plus the look-ups, which cost no line where the map answers, plus one
line of the general path for each UNSURE point, against one line a point (the `asked` column).

`steps` with a point light at `n = 128` resolves 3 098 of 144 000 (2.2 percent) by a line,
`open_sky` at 192 633 (0.4 percent), `rough_row` 18 984 (13 percent) and dining at 256 10 252 of 99
705 (10 percent).

The adjacency costs once a map: dining's 1 380 096 edges are looked up for a neighbour and 1 373 224
of them (99.5 percent) found one with the opposite direction, the 5 040 components (summed over the
six faces of the cube; 917 in the camera's view) once a view; `rough_row`'s 1 094 580 edges 1 094
546; `steps`'s 210 edges 156 (the others have no neighbour: boundaries).

The points that a line still resolves are, by reason, these.

- For `rough_row` the silhouette of each ball (a curve: the cells that its outline crosses, 24 237,
  17 597, 13 506) and the surface behind it where it is thin along the line (`other surface`, 30
  749, 12 724, 5 478): the sum falls by 2.9 for four times the lattice, not yet by four (share times
  `n` 12.2, 13.5, 16.9), so the premise "a curve" is only approached at these sizes.
- For dining it is `overflow` (the chairs' rods and frames put more than six surfaces, or eight
  planes, in a cell: 20 178, 10 206, 5 064 of the point light's 35 142, 20 254, 10 252, about half)
  and the share falls by 3.4 for four times the lattice (times `n` 22.6, 26.0, 26.3). Raising
  `PENCIL_CELL_GROUPS` is the known way to take part of that; it is not done.
- `fold` is rare (222 of 13 687 for dining's directional light at 256).
- The glass ball (a cell that does not lend) stays resolved by a line at any `n`, 12.4 percent of
  the `room + glass ball`'s first hits.

### Where it is used

*Once before the solve, for the lights.* A point light's pencil is the cube about it, a spot's the
square lattice that holds its cone, a directional light's the square across its direction on the
scene's sphere; the lamp end's first segment (6.6) of every source line is the map's entry at its
lattice point, with the power a point carries (the intensity times the exact solid angle of its
cell, times the spot's law; the irradiance times the cell's area) laid on the piece it names, and
the lines go on from that piece by the walk.

The power laid on each piece by the map equals that by lines to the edge band (`pencil_lamp_end`).

The same map answers the connection toward the light at a camera event: `visible_exact` replaces the
walk of the shadow segment (a point, a spot and a directional light are delta sources: one pencil
each): the map answers where it can and one line of the walk resolves the rest.

The lamp end also takes from the map the faces a lattice line crosses before its first meeting
(`crossings`: by lines the walk's record, by raster the faces' polygons rasterised as fans of
triangles; the same lattice, entry by entry equal but at a lattice point on a face's edge, 6.6), and
the rule's pilots are made by lines on a coarse lattice, one map by raster being made of the final
lattice.

*The read, for the camera*: the camera's pencil gives each pixel's first event (the cell, the key,
the distance) at once; the camera's lines are the pixel centres.

### What it is not used for

It is not used for these.

- The builder's lines inside a cell (they start at points drawn on each in-entry and go in drawn
  directions: no shared origin or direction, and the cell's content may not lend).
- Area lamps (every point of the emitter is an origin: a family of pencils, not one).
- Lines after a curved sharp surface (a sphere's reflection has no common origin or direction: a
  caustic).
- Lines after a turning pass.

### The image source of a plane mirror is the next pencil of a channel

This is built for perfect flat mirror pieces. The lines of a pencil that meet a plane mirror of a
cell leave it as the lines of ANOTHER pencil: those from the image of the origin in the mirror's
plane (perspective), or parallel along the reflected direction (the rectangle and the axis
reflected), carrying the mirror's reflectance times the strength; it is again a regular lattice, so
its visibility is the same map.

A cell declares its perfect flat mirror pieces by the ability `FLAT_MIRRORS` (a triangle with no
shading normal whose material is a perfect mirror: one reflected line, no spread, the weight of its
reflectance; `Abilities::mirrors`).

The lamp end makes, for every pencil and every such piece that its lines meet from the front, the
IMAGE pencil: the lattice points that carry light are those whose line crosses the piece's triangle
ahead of its start at a point the original pencil sees (the original map's exact look-up of the
point), its raster leaves out the geometry on the far side of the plane (the triangles with no
corner strictly in front of it: `PencilClip`) and its crossings of faces before the plane are
dropped; the original pencil's lines that meet the piece are not followed (the image's carry what it
reflects), so the light the mirror lands is laid by a regular lattice, not by lines landing where
they fall.

#### What has no image

These are kept as lines.

- Curved (smooth-shaded) and rough mirrors.
- The image of an image (a line of an image pencil that meets a mirror is followed).
- A pencil whose origin lies in the mirror's plane.
- A map by lines.
- The lattice cell of an image pencil (its corner lines would be started at the image's origin,
  behind the plane, and meet the mirror from behind: a sun by a mirror onto a second mirror or onto
  a narrow lobe lost all its light; its centre line goes on from the map's first meeting beyond the
  plane, as a point).
- A mirror whose image lines first meet something in the mirror's own cell: such a line enters no
  face of that cell after the plane, its start would be the cell's entry face before the plane, in
  the image space, where it meets the mirror from behind (a sun, a mirror and a floor in one cell
  would give no light at all); that mirror has no image, and the original lines follow it by the
  cell's answers.

#### The ledger of an image

The image's lattice declares the power `rho x` (the sum of what the original's lines that meet the
piece carried), so its lattice carries exactly that (the points' powers are scaled to it) and the
emitted power is the source's exactly, not in expectation; each original line that meets the piece
is booked at its skip, its emission and its absorption the share `1 - rho` the mirror takes.

### A lattice cell whose lines turn is laid over the image of the cell (A5)

Where a pencil's lattice meets a ray line that turns (a mirror branch of a curved or smooth-shaded
mirror, a refraction, any pass that turns) and is followed on (a flat mirror piece with an image
pencil is the case above and stays), the lamp end does not lay each lattice point's light at the one
point its centre line lands.

The CELL is the rectangle of lattice coordinates about the point, cut to the face, its power the
cell's exact measure times the pencil's radiance (the lattice point's power).

The centre line is probed first (followed through its turning events to its first event that writes
a row, nothing booked): a line that does not turn, or does not land, is followed as a point.

Otherwise the four corner lines of the cell are probed the same way: they share the cell's key, so
at an event with several lines they draw the same ONE line (drawn in proportion to the weights,
carrying their sum), and a landing is the cell, the piece (`Visibility::key`), the point, the
normal, the arriving direction and weight.

When the four land on one piece of one cell by one sequence of turns (the sequence of turning cells,
the count of events) and the quad of the landing points is not FOLDED (its two triangles, in corner
order, turn the same way about the piece's normal; a degenerate quad, a point or a line, is not
folded), the cell's power, exactly the corners' mean arriving weight, is laid by a `k x k` lattice
of bilinear points of the quad, each a line arriving along the bilinear direction with weight (that
power) / `k^2`, started inside the landing cell ahead of the event by half the least flight the
corners had in it, and followed as any line (the landing cell's own answer writes the row, and goes
on as it does for a line); `k` is the quad's extent over the landing piece's side over
`quad_points_per_piece` (4), at least 1 and at most `quad_k_max` (16), so that a cell that spreads
lands spread and a cell that focuses lands as one.

No light is made at a caustic: the quad's area says only where.

When the four do not land together (another piece, another cell, another sequence, a folded quad,
one lost) the cell is SPLIT in four (its power shared in proportion to the density of the cell's
measure at the sub-cells' centres) and tried again, down to `quad_split_depth` (2) splits, and below
that the part's centre line is laid as one point.

The lamp end's ledger counts the cells laid over quads, the splits and the parts laid as points (the
cost table's note).

Covered: one or several turning events followed corner by corner as long as the four stay on one
sequence and one piece; at an event with several lines (a refraction and its reflection) the drawn
line is the one the four share, so the cell goes by one branch (unbiased over cells; a cell whose
corners draw different branches is split).

Not covered: a cell with no ray part or a landing that writes no row (the lines are followed as
points), the crossings of faces by the corner lines (only the centre line's first segment is
counted), a quad that straddles two pieces (split, then points), the landing event's own further
lines (they follow the sub-lines as any line's).

### A partly covered surface in a map (13.5)

The visibility along a segment is the product of `1 - a_k` over the surfaces it crosses, `a_k` the
coverage at the crossing. A lent triangle carries its coverage (`LentTriangle::cover`, the constant
of a BLEND surface with no texture that passes straight; `cover_varies` for an alpha-tested one, a
textured alpha or a surface that does not pass straight).

A partly covered triangle is NEVER a covering plane of a lattice cell: its plane is kept apart from
the opaque planes (triangles of one plane share an entry only when covered alike) with its coverage.

- Where a triangle of a constant-coverage plane covers the cell and the segment crosses it, the
  look-up multiplies the transmittance by `1 - cover` (`LookupResult::factor`, `visible_exact`'s
  transmittance).
- Where the coverage varies, or the plane does not cover the cell, the cell is not decidable and the
  one line of the general path resolves it.

A cell with a partly covered plane does not take the surfaces' rule, which takes every lent triangle
for an opaque blocker.

### The beam of a lamp end's line

A line of a pencil's lattice carries the footprint it stands for (the contract's `Line::beam_u`,
`beam_v`, `beam_growth_u`, `beam_growth_v`: the parallelogram perpendicular to the direction and
centred on the line, of the cross-section at the line's start in the cell it is asked of, and its
change per unit length): the CELL of the lattice the line stands for, cut to the face.

A parallel pencil's is the two half sides across the lines, constant; a point pencil's (a cone, a
hemisphere, a cube) is nothing at its origin and grows with the distance by the angular cell, the
change of the unit direction across the cell taken perpendicular to its central direction. It is the
same for the raster's map and the walked one, for it is the lattice cell's and not the map's.

The packet carries it from the first segment to the cell the map resumes the line in (advanced by
the length flown), through every straight pass from cell to cell (the next cell's start section is
the section at the crossing), and drops it (zero) at any event and after any turn: a continued line
has no footprint.

A lattice cell laid over the quad of its corners (A5) or split (its parts' centre lines) has the
part's cell as its beam. The cell's own ordinary lines (a source's `emit`) have none.

### An undecided shadow of a parallel source

For a parallel source, an unresolved overflowing
visibility cell may still prove a shadow. A retained plane with constant opaque coverage over the
whole cell blocks the segment if its endpoints are strictly on opposite sides beyond the map's
roundoff allowance. Other planes may be missing, so this cannot establish visibility. Keep the
ordinary ramp after the centre test and the exact transmission fallback for undecided segments. This
changes only the read.

### Local shadows behind a parallel map's first layer

When a finite-width parallel pencil has a blocked centre recorded in another cell, its map may still
open a fraction of the node. For a receiver lending triangles and passing unchanged, the map's
visible directions are cut by the opaque shadows in the receiver cell.

Each triangle projects from the receiver onto the same linearized square of directions as the map
footprint: with `L` the direction toward the light and `U`, `V` the footprint's axes (each of the
footprint's width), the directions are `L + u U + v V`, `u, v` in `[-1/2, 1/2]`, and a triangle seen
from the point `x` is the intersection of three half spaces through the point, each linear in `(u,
v, 1)`. The cone of a triangle is those three and the half space of the receiver's front geometric
hemisphere (`n . d > 0`, `n` the event's geometric normal): only directions above the receiver's
surface are subtracted, and a beam whose centre is not above it keeps the map's estimate.

The triangles are the opaque ones (constant cover 1) other than the receiving triangle itself (by
identity, even when round-off moves the point off its plane) and other than those the point lies in
the plane of (to within `gather_in_face`), which subtend no area.

Classification probes retain the original ramp; only the actual event subtracts cones. The far map
still uses one edge depth; neighbouring samples may already contain a projection of a local blocker
at another depth. No additional transmission lines are launched. Cells without the geometry contract
keep the original estimate, and so does a receiver with more triangles than the view has lattice
points.

The subtraction is made in two steps, the first a proof that there is nothing to subtract.

A pencil of width 0 (a directional light that is a single direction) has no footprint and no
penumbra, takes neither step, and is read from its map.

1. *The support plane.* If every vertex `v` of every triangle that can make a cone satisfies `n . (v
   - x) <= -s sum_i |(v - x)_i n_i|`, where `s` is the threshold `support_round`, the triangles lie
   on or below the plane of the point `x`, and so does every convex combination of their vertices.

   The computed dot product differs from the exact one by at most about `2 eps` of the sum of the
   absolute values of its products (one rounding in each of the three differences, the three
   products and the two sums), and `s` is `8 eps`, four times that.

   A direction `d` with `n . d > 0` and a distance `t > 0` has `n . (t d) > 0`, so no direction of
   the front hemisphere meets those triangles: every cone is empty there, and the map's share is
   returned.

   The triangles are those that can make a cone, as above: a triangle that the point lies in the
   plane of does not count against the proof, because it makes none.

   The test is made at most once for an event, by the first of its beams that needs it, and is kept
   for the others; a beam whose centre is not above the horizon does not need it, and its answer,
   the map's, is the same with or without it.

   The proof is about the numbers that a finite scene of normal scale computes, as the proofs of 7.3
   are; it does not cover an extreme scaling or a degenerate triangle. Where it is not made (some
   triangle rises above the plane) the cones are made.
2. *The union by a mask.* The cones that remain are united in a mask of `16 x 16` samples at the
   centres of the squares of the footprint's directions.

   Sixteen is a convention of the mask's resolution: a row is one word of 16 bits, the interval that
   a cone leaves in a row is made by two shifts, and the work of a beam is bounded by 16 rows times
   4 half spaces for each cone and by 256 samples; an edge of a cone is placed to one sixteenth of
   the footprint.

   A cone sets in each row the one interval of columns that its half spaces leave (the intersection
   of intervals is an interval), and the mask is the OR of the cones. Each cone is put into the mask
   as it is made, so that no list of cones is kept (the mask is 16 words, 32 bytes) and no polygon
   is cut.

   - Where the map's first meeting of the footprint's own cell is another cell's, the share is
     `share - (lit and blocked) / 256`: the map is read only at the blocked samples, at the lattice
     cell that each falls in, and what the map's integral over its squares gives for the rest of the
     footprint is kept exactly; only the part that the cones take is sampled.
   - Where the map's first meeting is the receiver itself, the map has that layer in its share
     already, and the share is the smaller of itself and `1 - blocked / 256`, the part of the
     footprint that the receiver's own geometry leaves open (a displaced mask is not intersected, so
     that no shadow is counted twice).

   An area is not negative: the share is the exact integral over the map's squares and the part
   taken is sampled at 256 places, so the two can disagree where a small share meets samples that
   fall on lit cells; the share is then 0 and the event is counted (`floored`, with the sum of what
   was taken beyond the share, `floor_excess`, in shares of the footprint).

   The shadow of a thin triangle can fall between the samples and is then not subtracted. The
   estimate has the resolution of the map's lattice and the mask; it states no more, and it is not
   unbiased.

The work of the first step (the triangles read, the events it is made for and clears), the cones and
the mask's rows and map reads are counted in the read's statistics and printed (`OWN`, `OWN_WORK`).

### A pencil's power, its lattice and its edge

(1) The lattice holds exactly the power its pencil
declares: the points' powers (the solid angle or area times the strength and the law) are scaled, a
channel each, by declared / sum, so a lattice too coarse for the law (a cosine cone near the
horizon) never mis-integrates it; the lamp end's first hits and the read's look-up are the same
light.

(2) The lattice's size follows what the map must resolve: a lattice cell across the lines about the
median area `A` of the exposed pieces (the receivers' bins), so a PARALLEL pencil needs `pi R^2 / A`
points over the disc of the scene's sphere, a point's sphere `4 pi R^2 / A`, never fewer than
`pencil_lattice_side_min` (8) squared nor more than `pencil_lattice_side_max` (192) squared a view
(named numbers, set by `--numerics=FILE`; ONE cap, the side a view, so a pencil's points are at most
the views' worth of it), and never fewer than its share of the line count gives.

This lower bound and the doubling that follows are the comparison setting's (6.6). By default a
pencil's lattice has the rule's `N` times the source's share of the power as its point count, and
nothing else (one raster for a point, a spot, a directional light).

In the comparison setting this side is the LOWER BOUND, and the side is then DOUBLED from the map of
that side while the share of BOUNDARY cells among the lit cells (a lit cell with an unlit neighbour
or a neighbour that is not one continuous surface with it) is above `pencil_boundary_share` (0.03: a
ratio of cell counts, of the order of the edges' length times the cell side over the lit area, so 3
% bounds the cells an edge can alias to a few in a hundred lit cells, each wrong by at most one cell
and, the lattice being offset by a key, by zero on average), up to the maximum (a slit narrower than
a few cells aliases the fixed lattice and lands light that is not there; the doubling and the offset
are for that); the maps are always by raster (a pilot's maps by lines are made again by raster).

A look-up is unsure only where a silhouette or a boundary crosses its lattice cell or more surfaces
than the cell keeps meet it.

(3) The penumbra by the edge's position (order 1 to 2): a soft shadow is `K` hard shadows laid over
one another, and interpolating brightness changes nothing; what is interpolated is the edge's
position inside the node.

The count follows the geometry (the comparison setting; by default an emitting piece is one bin of
its lamp, one pencil at its centroid, for the read's map): the points of an emitter are chosen so
that the spacing `a` stays within `join` (0.08) of the distance `d_b` to the nearest BLOCKER
the emitter sees, `p = ceil(longest edge / (join d_b))` between the declared least count (4)
and `max_points` (16; both in `EmitterPointCounts`), keys `ejoin` and `emax`.

The blocker is read where it is seen: the back end makes a PILOT raster of the piece's centre (a
hemisphere pencil of `pilot_size` 48, by the carrier's map, before the stages:
`refine_emitter_points`), and `d_b` is the nearer side of the nearest DEPTH DISCONTINUITY above the
horizon, a pair of neighbouring lattice points that meet nothing and something, or whose hits are
not on one plane (each off the other's by more than `plane_steps` 2 lattice steps at its distance: a
silhouette edge; a floor, a wall meeting a floor and a contact are none); no discontinuity keeps the
least count.

The cell then replaces the piece's points by its generator's at `p`. The first-order law joins the
copies only while `a / d_b` is small (the slit's wedges stand at p 4 and 8 and are gone at 16).

A pencil declares the width it stands for (`SourcePencil::width`, the node's angular extent for a
PARALLEL pencil of a lattice of directions; `spacing`, the lattice's spacing on the emitter, for a
point; none: a true point, spot or sun, whose shadow is hard in truth).

Turning the direction by `delta` moves a shadow's edge on the receiver by `d_b delta` (`d_b` the
blocker's distance from the point), so a point at the signed distance `t` from the map's edge
(across it, lit positive, in the lattice plane) sees the share `clamp(1/2 + t / (d_b width), 0, 1)`
of the node; for a point of spacing `a` on an emitter the ramp's angular width is `a (1 / d_b - 1 /
d_x)` (`d_x` the point's distance from the emitter's point), valid while the blocker is farther than
two spacings.

For a PARALLEL pencil the edge is found by the point's own STATE: a lattice cell is lit for the
point when what its line first meets is not nearer than the point, shadow when nearer, and the edge
is the nearest cell whose state is not the point's own, searched by rings outward from the point's
cell as far as the most a ramp can reach (the distance transform of the cells whose first meeting
differs only bounds where to look: the nearest change of any kind need not be an edge of light for
this point).

The map gives, once, for each lattice cell the distance (a distance transform) to the nearest cell
whose first meeting differs (another cell of the scene) and that meeting's depth;
`LightMaps::direct` returns the share; the program key `edge=1|0` (default 1) turns it off to
compare.

It is exact for one straight edge with the light uniform in the node (error `O(width^2)`: the edge's
curvature, the change of `d_b`); where a blocker is thinner than the ramp or a corner is rounded the
shape is plausible and inexact; a shadow between two parts of one cell (a self-shadow) keeps its
hard edge.

For a PARALLEL pencil the edge is ONE object found the same from both sides: the boundary between a
lit and a shadowed lattice cell (lit against the plane of the receiver's triangle through the
point), half way between their centres, and the span is the SHADOWED side's blocker gap times the
width, used from both sides, the share `clamp(1/2 + t / span, 0, 1)` with `t` the signed distance to
that boundary.

#### The per-patch list

The list is `ReadInputs::patch_split` (key `patch`, default 16; 0: none). The receiver's triangle is
cut into `split^2` patches (its barycentric lattice) and, once for each patch and pencil, from one
look-up at the patch's centre and the map's own cells (no look-up) at its corners and edge middles,
the pencil is classified WHOLLY LIT, WHOLLY IN SHADOW or MIXED: wholly when no cell of the map
changes (the distance transform of the cells whose first meeting differs) within the patch's
footprint in the lattice, the ramp's reach and a cell and a half, and the corners hold the centre's
state against the triangle's plane.

A pencil that is constant over the patch is taken ONCE a patch (its transmittance 1, or skipped);
the law (the kernel, the strength, `1 / r^2`) is still evaluated at the pixel's own point; only a
MIXED pencil is looked up for the pixel. The look-ups of the list's own classification are counted
beside the pixels'. The lamp end's first hits (the rows of the solve's source) stay as they are.

### What the lamp end says before it makes the maps

One flushed line: the number of maps, their sides, the lattice points and the bytes they will hold
(a hit and a cell record a point, an upper bound), the largest map and, in the comparison setting
where the side is doubled, the old and the new map of the largest pencil held together; the read's
maps are said the same way. No resolution is lowered.

### The emission's own crossing, the memory of a map and its work

A pencil source that lies on a face of its own cell leaves it at its origin: the emission is the
crossing of that face's out-entry at distance 0, counted by `emission_crossing` as the cell's own
lines count it, and the map's crossing list leaves it out.

The crossings of a map are used point by point and released with the lamp end (a map keeps what the
read looks up: the hits, the lattice cells' records and the components; the walk's lists of
crossings are moved into one list and released at once).

The lattice cells' records are made in bands of rows, in parallel, only for the bands a triangle
reaches; the empty band answers the empty record.

What does not depend on the pencil is made once, as the next section says; the faces' crossings are
made only for a map the lamp end uses, and the boundary-share pass runs in parallel (the comparison
setting).

### What is made once, and what a map touches

*With a cell* are kept what its lent triangles decide among themselves (`LentMesh`,
`unified/lent_triangles.hpp`): which of them share an edge, the place of the triangle of a key, and
the RIM, the edges that lie in a face of its region. They are made at the first question and are the
same for every copy of the cell, so a frame after the first finds them.

*Between cells* an edge can be shared only where it lies in a face of both regions, for their
interiors are disjoint: the rims are compared in the world, once for a `PencilWork` or for a map
without one (`LentCells`). Such an edge is a joint by the rule of the surfaces above, counted over
all cells: two triangles that run it in opposite directions and no third, so a third one in another
cell undoes the joint of a cell alone.

With them go the edges without a neighbour of a cell that is another's copy elsewhere (an asset
shared by alike cells): a seam whose sides differ in their last digits where the triangles were made
can be closed where the copy stands.

A map then takes only the cells whose region the view meets, and none of their triangles before that
is known; no step goes over the triangles of the world.

### The threads

The triangles of the cells a view meets are made ready in portions; the lattice is drawn in tiles of
16 rows and 32 columns, each by one thread with the triangles that reach it, in the order of the
cells and of their triangles. The faces' crossings are found in bands of 4 rows and stay in them
(`PencilCrossings`). What stands in a tile or a band depends on that order alone, never on the
threads, and the counts are added over them. Several maps made at once (a lamp's, 7.2 above) are a
thread each.

### Counts

There is a table for each use, and no timing. By lines the cost is the segments walked (the answers
of cells asked, and the stretches through the empty space, each a search for the next region) and
the cells crossed.

By raster it is the triangles submitted (the lent triangles, once a view), set aside (behind the
origin, outside the lattice, edge-on), the lattice points tested (the sum of the boxes) and the
lattice points covered (the sum over triangles: the lattice points plus the overdraw), and for the
cells that do not lend the lattice lines that crossed them. They are known before the map is made,
from the triangles' projected boxes.

Camera's pencil (A), a point light's cube `6 x 64 x 64` (B; `steps` 96) and the lamp end's lattice
`6 x 128 x 128` (C). In the tables "segments walked" is the answers of cells plus the stretches
through the empty space (each a search for the next region); "triangles submitted" is the lent
triangles once a view (a cube six times), "points tested" the sum of the boxes of their projections,
"points covered" the sum over triangles of the lattice points inside (the lattice points plus the
overdraw).

Dining's 460 032 triangles are the pieces its 458 853 triangles are cut into by the regions.

A, the camera:

| scene | lines | segments walked (answers + empty stretches) | cells crossed | triangles submitted (set aside) | points tested | points covered | merged lines |
| --- | --- | --- | --- | --- | --- | --- | --- |
| room | 144 000 | 288 000 (144 000 + 144 000) | 144 000 | 20 (8) | 1 355 961 | 144 000 | 0 |
| steps | 144 000 | 288 000 (144 000 + 144 000) | 144 000 | 70 (13) | 1 953 063 | 214 035 | 0 |
| slit | 144 000 | 288 000 (144 000 + 144 000) | 144 000 | 40 (16) | 1 629 244 | 279 263 | 0 |
| two_boxes | 144 000 | 288 000 (144 000 + 144 000) | 144 000 | 48 (12) | 2 099 049 | 205 476 | 0 |
| mirror_wall | 144 000 | 288 000 (144 000 + 144 000) | 144 000 | 28 (8) | 1 362 115 | 144 000 | 0 |
| rough_row (10 balls) | 144 000 | 347 146 (179 370 + 167 776) | 179 370 | 364 860 (40) | 11 128 232 | 226 612 | 0 |
| dining | 518 400 | 1 416 698 (561 998 + 854 700) | 561 998 | 460 032 (187) | 15 337 586 | 324 939 | 0 |
| room + glass ball | 144 000 | 307 925 (154 775 + 153 150) | 154 775 | 20 (8) | 1 355 961 | 144 000 | 21 438 |

B, the point light:

| scene | lines | segments walked (answers + empty stretches) | cells crossed | triangles submitted (set aside) | points tested | points covered | merged lines |
| --- | --- | --- | --- | --- | --- | --- | --- |
| room | 24 576 | 49 152 (24 576 + 24 576) | 24 576 | 120 (28) | 311 444 | 24 576 | 0 |
| steps | 55 296 | 110 592 (55 296 + 55 296) | 55 296 | 420 (204) | 846 962 | 61 598 | 0 |
| slit | 24 576 | 49 152 (24 576 + 24 576) | 24 576 | 240 (93) | 426 635 | 34 382 | 0 |
| two_boxes | 24 576 | 49 152 (24 576 + 24 576) | 24 576 | 288 (132) | 374 904 | 27 316 | 0 |
| mirror_wall | 24 576 | 49 152 (24 576 + 24 576) | 24 576 | 168 (58) | 345 700 | 24 576 | 0 |
| rough_row (10 balls) | 24 576 | 50 915 (25 563 + 25 352) | 25 563 | 2 189 160 (1 805 428) | 31 017 465 | 26 580 | 0 |
| dining | 24 576 | 70 063 (25 517 + 44 546) | 25 517 | 2 760 192 (2 292 491) | 29 979 238 | 8 190 | 0 |
| room + glass ball | 24 576 | 49 993 (25 019 + 24 974) | 25 019 | 120 (28) | 311 444 | 24 576 | 694 |

C, the lamp end's lattice:

| scene | lines | segments walked (answers + empty stretches) | cells crossed | triangles submitted (set aside) | points tested | points covered | merged lines |
| --- | --- | --- | --- | --- | --- | --- | --- |
| room | 98 304 | 196 608 (98 304 + 98 304) | 98 304 | 120 (28) | 1 234 594 | 98 304 | 0 |
| steps | 98 304 | 196 608 (98 304 + 98 304) | 98 304 | 420 (204) | 1 497 098 | 109 406 | 0 |
| slit | 98 304 | 196 608 (98 304 + 98 304) | 98 304 | 240 (93) | 1 688 613 | 137 790 | 0 |
| two_boxes | 98 304 | 196 608 (98 304 + 98 304) | 98 304 | 288 (132) | 1 480 998 | 109 413 | 0 |
| mirror_wall | 98 304 | 196 608 (98 304 + 98 304) | 98 304 | 168 (58) | 1 368 512 | 98 304 | 0 |
| rough_row (10 balls) | 98 304 | 203 504 (102 165 + 101 339) | 102 165 | 2 189 160 (1 811 464) | 105 771 667 | 106 460 | 0 |
| dining | 98 304 | 280 542 (102 039 + 178 503) | 102 039 | 2 760 192 (2 292 856) | 96 998 982 | 32 254 | 0 |
| room + glass ball | 98 304 | 199 940 (100 075 + 99 865) | 100 075 | 120 (28) | 1 234 594 | 98 304 | 2 767 |

The lamp end's tables (`pencil_lamp_end`: the power the lattice lays on each piece its lines meet
first, a point light of intensity 1: `4 pi`; a spot: its law's integral over the lattice; a
directional light of irradiance 1: the area of the square): the power by the map and by lines differ
only by the power of the lattice points on which the two hits differ (the sum of the absolute
differences over pieces is at most twice that power, which the program checks), 0 on every scene but
`two_boxes` and `open_sky` and dining's spot, and the totals agree to rounding (1e-13 of the
source's power):

| scene, light | lattice | total power | on pieces (number, power) | absorbed | escaped | sum of absolute differences | power of the points whose hits differ | difference / total |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| room, point | 128 | 12.5664 | 20 pieces 12.566 | 0 | 0 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| steps, point | 128 | 12.5664 | 45 pieces 12.566 | 0 | 0 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| steps, spot | 128 | 0.980297 | 14 pieces 0.9803 | 0 | 0 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| steps, directional | 128 | 39.29 | 0 pieces 0 | 16.21 | 23.084 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| slit, point | 128 | 12.5664 | 36 pieces 12.566 | 0 | 0 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| two_boxes, point | 128 | 12.5664 | 38 pieces 12.566 | 0 | 0 | 1.70e-03 | 8.49e-04 | 1.351e-04 |
| mirror_wall, point | 128 | 12.5664 | 28 pieces 12.566 | 0 | 0 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| rough_row (10 balls), point | 128 | 12.5664 | 4134 pieces 12.566 | 0 | 0 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| open_sky, point | 128 | 12.5664 | 14 pieces 9.6916 | 0 | 2.8748 | 8.44e-03 | 4.22e-03 | 6.714e-04 |
| open_sky, spot | 128 | 0.980297 | 5 pieces 0.9803 | 0 | 0 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| open_sky, directional | 128 | 58.76 | 12 pieces 18.847 | 6.527 | 33.386 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| room + glass ball, point | 128 | 12.5664 | 21 pieces 12.566 | 0 | 0 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| dining, point | 128 | 12.5664 | 1816 pieces 3.0918 | 0.003961 | 9.4706 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| dining, spot | 128 | 0.980297 | 2597 pieces 0.77344 | 0.001514 | 0.20535 | 3.46e-05 | 1.73e-05 | 3.528e-05 |
| dining, directional | 128 | 29.4649 | 709 pieces 8.3446 | 1.797 | 19.324 | 0.00e+00 | 0.00e+00 | 0.000e+00 |
| box_inside, point | 64 | 12.5664 | 0 pieces 0 | 12.57 | 0 | 0.00e+00 | 0.00e+00 | 0.000e+00 |

## 7.3 The sky's beams at the camera's first events: what is proven for all of them at once

A beam of the sky is a PARALLEL pencil that declares a width and is in the field (7.2). At an event
the direct term asks, for each beam that faces the surface and that the per-patch list leaves
undecided, the transmittance `t`: the map's look-up of the point (the centre), 1 or 0, and then the
penumbra's ramp, which returns that `t` again unless a change of what the lines meet lies within the
ramp's reach of the point.

Both are queries of a point. This section proves, for many (event, beam) pairs together, three
facts, each of which fixes the value the query would give:

- **L** (lit centre): the look-up answers SEEN with `factor` 1, so the centre is 1.
- **D** (dark centre): the look-up answers HIDDEN, or it is UNSURE and `opaque_crossing` (7.2)
  holds, so the centre is 0.
- **H** (no penumbra): the ramp returns the `t` it was given.

Where (L or D) and H hold the transmittance is 1 or 0 and nothing is asked. Where L or D holds alone
only the ramp is made, where H holds alone only the centre.

Where nothing is proven the pair is asked. The read asks the per-patch list first, except for a beam
proven dark (below): a proof is used only where the list leaves the pair to the look-up. The answer
is the same to the bit; what is saved is the queries.

#### Dark before the material

Where D and H both hold (the centre is dark and no penumbra reaches it) the transmittance of the
pair is 0 whatever the beam's term is: the beam is a sky beam, so it is no finite light and has no
draw to make, and its term is multiplied by 0. The beam is then skipped before its kernel is
evaluated and before the per-patch list is asked for it (counted, `dark_skipped`).

Where the list would have called the patch wholly lit for such a pair, the two proofs differ by the
rounding of the numbers they compute, and the dark one is taken.

The proofs are about the numbers the queries compute, in single precision, not about the continuous
sky.

### Which events, which pairs

The stage is a function of its inputs: for each event (its cell, its world point, its world
geometric normal) and the beams that are entered for it, three bit sets over the beams.

An event is taken only if its normal is exactly a unit vector of an axis (a slanted or curved
surface is read by the queries). A beam is entered for an event when it faces the surface (the
direction toward the light is on the side of the geometric normal) and the per-patch list leaves it
undecided.

The events are the camera's first events: before the picture is read, the walk of every camera line
is made to its first event, with the keyed numbers the read itself uses, the beams are entered, the
stage runs for all events in parallel, and the read, when it reaches the same event (the same cell,
point and triangle), takes the pair's bits. An event further along a path is read by the queries.

### The groups

For one beam the entered events are grouped by (receiver cell, axis of the normal, its sign).

A group is proven only if the map has one view of the beam's own kind, holds no cell that lends
nothing, has its cell records, and the cosine of the lines to the normal exceeds
`edge_normal_usable`.

A group with fewer events than the shorter side of the map's lattice is left to the queries: it
would not pay for the scan of the lattice below (a choice of work; it changes no answer).

An event whose projection does not fall inside one lattice cell for both the look-up (the nearest
cell) and the ramp (the cell that contains the point), or whose line is not ahead of the lattice, is
left out too. The events of a group that share a lattice cell form a bucket.

### The centre

The look-up of a point reads the planes of its cell's record, `n_k . x = o_k`, in order, and the
segment from `x` to its foot `y` on the lattice's plane. With `eps` = `pencil_distance_round`, the
scale of plane `k` is `s_k = eps (|x| + |y|) + eps |o_k|`. If `|n_k . y - o_k| <= s_k` the answer is
UNSURE (the origin on the plane).

- Otherwise the segment crosses the plane when `in_front < -s_k`, with `in_front = n_k . x - o_k` if
  `n_k . y - o_k > 0` and its negative if not.
- With no plane crossed (and none UNSURE) the answer is SEEN with `factor` 1.
- The first plane in the list that is crossed, covers the cell and has coverage one, constant, gives
  HIDDEN.

For a bucket, take the box of its points and the box of its feet. The computed dot product `n . p`
is monotone in each coordinate of `p` once the signs of `n` are fixed, because the products and the
sums of a single precision program with no fused operation are correctly rounded and rounding is
monotone; so its value at the corner of the box chosen by the signs of `n`, less `o_k`, bounds the
computed value at every point of the box, from above and from below, with no allowance for rounding.

The scale is not bounded this way: the stage computes `|x| + |y|` for each member as the look-up
does and keeps the least and the greatest value over the bucket; `s_max` and `s_min` are `s_k` at
those, and rounding is monotone there too. Then, for every event of the bucket:

- the side of the foot is certain, and the plane is not UNSURE, when the lower bound of `n_k . y -
  o_k` exceeds `s_max` or its upper bound is below `-s_max`, since `|n_k . y - o_k| > s_max >= s_k`;
- the plane is not crossed when the lower bound of `in_front` is at least `-s_min`, since `s_min <= s_k`;
- the plane is crossed when the upper bound of `in_front` is below `-s_max`.

**L** holds when every plane has a certain side and none can be crossed; **D** holds at the first
plane (in the list's order) that is certainly crossed, covers the cell with constant coverage one,
and with the side of every plane up to it certain (an earlier plane that may be crossed does not
matter: the look-up returns at the first that blocks).

A cell whose record overflowed (more planes than it keeps) is UNSURE in the look-up when it holds a
partly covered plane or more surfaces than it keeps; there the answer is `opaque_crossing`: the two
ends inside the cell, and a plane with coverage one that the ends lie beyond by more than
`eps (|x| + |y| + max(|x|, |y|) + b + |o_k|)`, `b` the sphere's radius plus the larger of the distances of its
centre from the origin and from the view's origin.

The stage proves it for the bucket with the same boxes and the largest value of that scale. A cell
that is neither is left to the query.

### No penumbra

The ramp is entered for a point whose centre is 0 or 1. It finds the lattice cell `(i, j)` of the
point, then rings of cells about it, up to `ceil(d W / (2 c)) + 2` rings, `d` the point's depth
along the lines, `W` the beam's width and `c` the length of a lattice step across the lines; for a
pair of neighbouring cells where one is lit for the point and the other is not, it takes the edge
between them (at the half step) and keeps the nearest by the distance from the point (in cells) to
the edge as a segment of length one, the larger of the two coordinate distances.

It uses that edge only if the distance is less than `half = W b / (2 c)`, `b` the depth from the
dark cell's first meeting to the plane of the receiver through the point; otherwise, and whenever
the point's own cell does not hold the point's state, or no change is within the first reach, it
returns `t`.

A cell is lit for the point when its first meeting is not nearer than the plane's depth by more than
`edge_depth_tolerance` of the larger of 1 and the point's depth.

Because the normal is an axis unit vector, the plane's depth for a cell is `((x[axis] - start[axis])
n[axis]) / (v . n)` and depends on the point only by `x[axis]`, monotonically: over a group the
heights span `[z_lo, z_hi]`, and the tolerances `[t_lo, t_hi]`.

So, for each cell of the scan domain (the buckets' rectangle widened by the rings and one cell right
and down), with `p_lo`, `p_hi` the plane depths at the ends of the heights and `m` its first
meeting: it can be lit for some point only if `m >= p_lo - t_hi`, and dark only if `m < p_hi -
t_lo`; the half width of an edge whose dark side is that cell is at most `(p_hi - m) W / (2 c)`
computed in the ramp's own order of operations (so, by monotone rounding, not less than the ramp's).

An edge between neighbouring cells that cannot be lit and dark both is no edge for any point of the
group. For an edge with the most it can be, `h`, a point of cell `(i, j)` has the edge to its right,
at `x + 1/2` between `y - 1/2` and `y + 1/2`, at a distance of at least `max(0, |i - x - 1/2| - 1/2,
|j - y| - 1)` cells, since its coordinates lie within half a cell of the cell's centre (to the
rounding of the index, which the stage allows by `eps` of a cell, the lattice's side being at most
`pencil_lattice_side_max`).

So the edge can be the nearest edge and be used only for the cells in `[x + 1 - r, x + r] x [y - r,
y + r]`, `r = ceil(h + eps)`, and the same with the axes swapped for the edge below.

Each such rectangle adds one to four corners of a difference array over the buckets' rectangle;
after the two prefix sums a cell with no vote has no edge that its points can use: **H** for every
event in it.

The rings' early stops and the ramp's other refusals only take edges out, so the stage may ignore
them; the edges outside the rings are not looked at by the ramp, and the stage looks at them too.
Only the existence of an edge is proven, so the mixed regions keep the nearest-edge rule of the ramp
as it is.

### Cost

The stage costs, for each group, one read of the first meeting of each cell of its scan domain
(`depth_reads`), the edges with a possible change (`edges`), their rectangles, the prefix over the
buckets' rectangle and, for each bucket, the planes of its cell; the counts are in the read's
statistics (`sky_*`) with the walk and the stage's time.

The queries that a certificate saves are counted as they are asked: the map reads of the ramp's ring
search and of its integral over the footprint (`edge_search_reads`, `edge_area_reads`) and the pairs
answered from the bits.

What it does not cover: a normal that is not an axis, a map of several views or with a cell that
lends nothing, a group under the shorter side, a point near a lattice cell's border, a line close to
the plane's, an event that is not a camera's first, a light that is not a sky beam.
