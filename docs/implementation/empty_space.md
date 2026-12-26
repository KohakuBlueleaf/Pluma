# 4. The empty space: its table by geometry

The empty space hands the light that leaves one region to the region it meets next. Its operator is
free passage (`M_0 = E_x`): light leaving an exposed part of one region travels in a straight line
and enters the first exposed part of another region it meets, or goes to the sink. It is held as a
table, made by geometry and not by lines, because a table made of drawn lines would carry their
noise into every solve.

In entries this is `G[in-entry <- out-entry]` and two columns of the out-entry:
- `sink`, the share that meets nothing;
- `lost`, the share that lands on a receiving face where it has no entry (a shared part, a blocked
  set, a dropped piece, or a rounding sliver below). Nothing from the empty space can land there, so
  `lost` is rounding, reported and never added anywhere.

For every out-entry `sum_in G + sink + lost = 1` to rounding (TAU).

It is the quadrature of (TAU) for free passage, computed by geometry without a line. The
class of its error is the quadrature's (8.2): the table is exact where the share of an
out-piece that lands on a receiving piece is exact, and what it adds is the finite number of
directions by which a direction square is covered.

## How a value of the table is made

- **The partition along one direction is exact.** For one out-entry's position piece `P` and
  one direction `d`, `P` is partitioned, exactly, into the sub-polygons whose parallel
  projection along `d` first meets each front-facing exposed piece of the other regions, and the
  rest, which meets nothing. The nearest along `d` wins; a blocked set and a shared part receive
  nothing (a ray that would land there is inside matter or inside a touching region and cannot occur
  from the empty space). The order of two receiving planes along `d` can change only across the line
  where they meet; a sub-polygon crossed by such a line is cut along it before the nearer is chosen,
  so the partition does not depend on a sorting of whole faces. The area of each sub-polygon over the
  area of `P` is the share of `P` that lands on the receiving piece it falls on.
- **The faces are found once an out-entry.** The bundle of an out-entry (its piece by its
  direction square) can meet only the faces of its reach (6.8: a superset by geometry, the
  faces whose box of vectors from the piece meets the cone over the square's directions and
  that some direction of the square looks against; widened by `channel_pad`, so a face is
  kept when rounding doubts it). It is made once for the out-entry; the partition of every
  node of the out-entry tests those faces only, narrowed once more to the faces that the
  node's own direction can meet (the same cone test with the box of the one direction: a
  superset of what its partition enters). A face wholly behind a face that every line of the
  bundle enters (the piece in front of its plane, every generator of the cone looking against
  it, and the points where the generators from the piece's vertices cut its plane inside its
  polygon, so the whole bundle meets it, the cut of a plane with the sum of the piece and the
  cone being the hull of those points) is never the first and leaves the list; "behind" is by
  more than `channel_pad` of the face's size. It is the channels' reach (6.8), so the table's
  support and the channels' lists are one relation in two uses.
- **A node is one direction standing for a part of the square.** The directions of a square
  are measured by their projected solid angle, which the concentric map makes the area of
  the square's own coordinates. A node is a part of the square (a rectangle of its own
  coordinates cut by a band of `rho = max(|a|, |b|)`, `a, b` the disc coordinates of the
  square's quadrant; an L of at most two rectangles), its weight the part's share of the
  square, and its direction the part's mean `d_n = sqrt(1 - rho^2)` at the azimuth of the
  part's centroid. The table is `G[e <- o] = sum over the nodes of o of weight x (the
  node's landed share on the piece of e) x (the share of the node's part that falls in the
  square of e)`, and the column of `sink` and `lost` the same sum of the nodes' shares.
- **The bound that decides the nodes.** The error of a node is bounded by how far the
  landing moves across its part, in units of the receiving piece. Let `x` be the out-piece's
  centroid, `F` the face the line from `x` along the node's direction `d_0` first enters,
  and `e_1, e_2` the directions at the two ends of a coordinate of the part (across `rho`:
  the band's inner and outer edge at the node's azimuth; across the other coordinate: the two
  edges of the part's box at the node's `rho`).
  - *With a bound.* If the lines from `x` along `e_1` and `e_2` first enter `F` too (or the three
    meet no face), then `m = |t_1 e_1 - t_2 e_2| / sqrt(A)`, where `t_i e_i` is the point where the
    line along `e_i` meets the plane of `F` and `A` the area of the receiving piece the line along
    `d_0` meets (the face's own grid cell when it meets none, a part that takes no light).
  - *Without one.* Otherwise `m = infinity`. That is an edge direction that does not reach the plane
    of `F` (the rim's outer edge lies IN the sending plane, so a parallel receiver is never reached
    by it and the lines run out along the plane as `d_n` goes to 0), or a silhouette between the
    centre's landing and an edge's (an edge direction whose line enters another face, or none: the
    edge of a wall against the sky).

  A node with `m <= c` is exact to that order: every direction of its part lands within
  `c sqrt(A)` of the node's landing, and shifting a landed fragment by `delta` changes its
  overlap with a convex receiving piece by at most `delta` times the piece's perimeter, so a
  value of the node errs by at most its weight times `c sqrt(A) x perimeter / area(P)`, which
  is `4 c A / area(P)` of the weight for a piece that is nearly a square; the first order
  cancels where the landing is linear in the direction (the node stands at the part's mean),

  A node with `m > c` is **divided**, in the coordinate or the coordinates in which its `m` is above
  `c`, into `ceil(m / c)` parts (a ratio within `strata_count_tie` of an integer above it counts as
  that integer) or, where `m` is infinite, into two; each part is a node and is tested in its turn.
  So a sender beside its receiver has one node, and a far or grazing one has what its landing needs.

  `c` is the one quality parameter of the table (the program's argument, default `c = 1/2`). At 1/2 a
  node whose landing moves by at most half a receiving piece places its weight within a quarter of a
  piece of where its centre lands, the receiving bins' own resolution, and a finer rule buys below
  what one value a piece can hold. `c = 0` is no division, one node a square, for comparison.
- **Across `rho` the parts are equal in `d_n`.** Near the rim of the direction disc the
  landing of a piece moves with the direction's component along the sending face's normal,
  `d_n = sqrt(1 - rho^2)`, which has a square-root branch at the rim: a part cut in half in
  the square's own coordinate keeps the branch in its outer half, and the outermost part's
  `d_n` runs from 0 to a width that falls only as the square root of the part's size. So a
  part is divided across `rho` into parts equal in `d_n`, each with its exact share of the
  part's measure and its node at its own mean `d_n`; the other coordinate (the azimuth) has
  no branch and is divided in the square's own coordinate, into parts of equal measure.
  (A cut wherever the landing merely moves far, without the branch, spends nodes on a
  scatter whose mean is 0.)
- **The cap.** A part is never divided finer than `NODE_CAP = 16` parts of its square along
  each of `x`, `y` and `d_n` (a count; `empty/table.cpp`): a node at the cap whose `m` is
  above `c` is left, and its error is bounded by its own weight (it may put its whole weight
  on one receiver that a finer node would split). The table counts those nodes and their
  weight (`at_cap`, `cap_weight`): the bound of the table's error as a whole is the sum of
  the first order bounds above over the nodes that met `c` and of those weights over the
  nodes at the cap. The square is cut at the lines `a = 0` and `b = 0` first: the concentric
  map is defined by quadrant and a node lies in one.
- **The second factor: which receiving square.** The landing of a node is the node's own
  direction's; the squares of the receiving face's frame its light falls in are found by an
  `s x s` rule of sub-directions. It is the rule of a WHOLE square: a rectangle of the node's part
  that covers the fractions `a`, `b` of the square's two sides takes `ceil(s a) x ceil(s b)` of them,
  at least one (`s = 8`; `s = 1` is the rectangle's centre). Each is looked up in the receiving frame
  with no further projection, and the node's share on a receiving piece is divided among the squares
  by the share of the sub-directions that fall in each.
  - *Why.* Between two faces that are not parallel the map from the sending square to the receiving
    one is curved (one receiving coordinate is the sending cosine), so the receiving squares'
    boundaries cut the part along curves. Putting the part whole into the square of its node's
    direction would move weight between the squares of a receiving piece by an amount that depends
    only on the part's size and the square: the same on every such pair of faces, so it does not
    average out. The rule errs only at the lookup cells that a boundary cuts, by at most their
    weight. Between parallel faces the part maps onto squares and `s` changes nothing.
  - *What is shared.* When `n` is above 8 or `K` above 4 in the sending cell, the sub-directions of a
    node's rectangles and the weights they give on a receiving face are shared between positions. A
    worker keeps at most 4096 templates, each fixed by the sending face, the direction square and the
    ordered rectangles with their shares, so every sample and weight is the same as if made again; a
    collision replaces a template. No landing, occlusion or clip is shared. The count of
    sub-directions looked up depends on which worker meets a template first, so it varies from run to
    run; the values of the table do not.

## The sky's field form

The share of an out-entry whose lines leave
to infinity is its `sink`. The flux a sky of radiance `L` sends into the in-entry `i` (a piece
`p` of an exposed side, a direction square `q`) is `integral over p and q of L V_inf cos`, `V_inf`
the line from the point against the direction reaching infinity, and the lines of the out-entry
`rev(i)` (the same piece, the reversed square) that reach infinity are exactly those: so
`flux(i) = L(q) nu(i) sink(rev(i))`, `L(q)` the sky's radiance averaged over the directions of the
square `rev(i)`. It is exact up to the table's quadrature (the `sink` is a sum of landed shares
and carries their error, section 4's bound); the `lost` share of `rev(i)` is light that meets a
face with no entry, never sky, and is not counted. No line is drawn for it.

## The table at second order: its first moments

The light of an out-entry is held as one number. The first moments of the table let the light inside
an entry have a slope.

**The moments.** Only the light inside the entry is expanded, `u = u_o + g . (y - y_o)`, with `y` =
(the piece's face coordinates `s, t`, the direction square's coordinates `x, y`) and `y_o` the entry's
centre in its measure (the piece's area centroid, the square's centre). The flux it gives the
in-entry `e` is

    G[e, o] u_o + nu_o M[e, o] . g_o

with `M[e, o]` the integral over the lines of `o` that land in `e` of `(y - y_o) d nu / nu_o`: four
numbers a value. They are made by the SAME nodes, fragments and sub-directions as `G`: the preimage
of a fragment's overlap with a receiving piece gives the position moment by its area centroid, the
sub-directions that fall in a receiving square give the direction moment. No assumption is made on how
the landing varies (it is not smooth at a corner).

For every column `sum_e M + M_sink + M_lost = 0`, for the integral of `y - y_o` over the entry is 0:
the term only moves light between receivers. The program prints the residual (rounding, about 1e-14).

**The slope.** `g_o` is the slope of the solved light: in position the least-squares slope over the
neighbouring pieces of the same part with the same square (one-sided at the part's edge, never across
parts), in direction the slope over the neighbouring squares. The neighbours it is taken from are
those of the same part that are
- not in the entry's own grid cell (a cut line inside one grid cell: across it the light is different
  light by construction, 6.2);
- not of the other kind of light (a structurally dark entry or direction square beside a lit one: a
  support never reaches through the other kind, 6.4; `second_order_correction` is given the solve's
  dark flags).

**The limiter.** The slope is LIMITED by the monotone limiter (`monotone_scale`,
`core/slope_limit.hpp`), so that the linear light stays within the range of the radiances of the entry
and of those neighbours: the sum over the four axes of `|g| h / 2` is at most the room to the range's
ends, and the range is the one-sided extrapolated one where an axis has neighbours on one side only.
That keeps the light non-negative, so a corrected value is the integral of a non-negative light with
no clamp. A jump of the light, the edge of a spot's cone, has no slope: it is the lines' work.

**The correction.** `second_order_correction` gives `c_e = sum_o nu_o M[e, o] . g_o` by in-entry. The
frame's correction stage (`corrected_solution`) lays it, `order` times, as an extra source on the
in-entries, after the solve, from the solved out-flux of every channel, with ONE limiter scale for the
three channels; and the frame solves again. A callback sees only its own cell's vectors and the empty
space's cell has no entries, so the correction is taken from the assembled scene's table, not from a
cell's product.

## Identities and guards

The table has two identities. The columns: `sum_in G + sink + lost = 1` for every out-entry,
exact by construction (the nodes' weights sum to 1 and each node's shares sum to 1 with its
`lost`). The rows: light of one radiance leaving every out-entry of a closed scene arrives as
that radiance on every in-entry,
`sum over out-entries o of G[e <- o] x measure(o) = measure(e)` (measure: the piece's area
times its square's projected solid angle); the exact table has it exactly (it is the
reciprocity of free passage), the rule has it to the quadrature's order: the deviation of a
row is the sum of the errors of the columns that feed it, each bounded as above, and it has
no sign that a biased rule would give it where the first order cancels (the mean of the
deviation over the entries of one receiving square, and over the pieces of one row from a
face's edge, are what a biased rule would show); the scatter of single entries is the nodes'
own and falls with `c`.

**The guards of the table** are named thresholds of `core/numerics.hpp`:

| Threshold | What it guards |
| --- | --- |
| `landing_fragment_sliver` | A landed fragment whose share of the out-piece is below it is a rounding sliver of a shadow's edge; its share stays in `lost`. |
| `landing_touch_overlap` | A fragment whose overlap with a receiving piece is below it, of the smaller of the two, touches it along an edge; it stays in `lost`. |
| `receiver_tree_pad` | The regions' boxes used to cull a line are widened by it, of their size, so a cull never decides a receiver. |
| `strata_plane_reach` | A direction whose cosine with a plane's normal is within it of 0 (absolute, a cosine) runs along the plane and does not reach it; a line in the plane is inside its half-space unless it lies outside by more than that fraction of its distance. |
| `strata_count_tie` | A ratio `m / c` within it (relative) above an integer counts as that integer, so that rounding decides no count. |
| `channel_pad` | The reach of a bundle is widened by it, of the sizes of its boxes (6.8). |

The lamp needs no method of its own: an emitter's light is its cell's source on its own
out-entries (section 5), and its first landing on the other cells is this table applied to it.

## 4.1 The environment: the object beyond the sink

The environment is the object beyond the face at infinity: a radiance `L_env` arriving from
every direction (constant in the first form; zero unless a scene sets it). It is a boundary
value of the empty space, and the same light has four uses: a line that reaches the sink, the solve's
field, the read's direct light, and the particles of the truth.

- **Ray form.** A line that goes to the sink brings `L_env` back along itself. A path of the
  control or of the traced estimator that reaches the sink adds its weight times `L_env`, in
  both forms of the direct light: the constant environment is found by the walk and never sampled. A
  sky map is both connected to and found, weighed by the power heuristic (1.3).
- **In the solve** the sky is its field form, laid on the exposed in-entries (section 4, 6.6).
- **At a camera's event** the sky is sampled at the receiver (`skyd = 0`, the default), or a regular
  lattice of parallel pencils stands for it (`skyd` above 0, for comparison).

### The sky as a lattice of parallel pencils (`skyd` above 0)

Direct light goes by lines, and a regular set of lines along one direction is a raster (7.2), not
lines followed one by one. The sky is the sphere of directions cut into `d` slabs equal in `z` by
`2 d` equal azimuths: `2 d^2` nodes, each of the solid angle `2 pi / d^2` (a lattice uniform in solid
angle). `d` is the quality parameter of the sky's shadows: `skyd=8` is 128 pencils, that many hard
shadows laid over one another (`EmptySpace::sky_pencils`).

- **A node** is ONE PARALLEL pencil (`SourcePencil`): the lines along the reverse of the direction
  `m / |m|`, across the disc that holds the scene, where `m = integral of omega dOmega` over the
  node's own domain, exact in closed form with `R` the integral of `sqrt(1 - z^2)` over the slab:

      m_z = (phi_1 - phi_0)(z_t^2 - z_b^2) / 2
      m_x = R (sin phi_1 - sin phi_0)
      m_y = R (cos phi_0 - cos phi_1)

- **Its strength**, the irradiance across its lines, is the sky's radiance averaged over the node (a
  4 x 4 lattice of midpoints uniform in solid angle) times `|m|`. The irradiance on any plane of
  normal `n` that the node's domain does not cross is then `L n . m`, exact, where `L Omega` with the
  centre's cosine is biased (a cosine integral is the midpoint sum of two concave functions). No scale
  is applied after: the strengths are integrals over a measure.
- **At a horizon** it is not exact. For a plane whose horizon crosses the node's domain the pencil
  gives `L max(0, n . m)`, the flux being `L integral of max(0, n . omega) dOmega`: the error is of
  the nodes the horizon cuts, about `d` of the `2 d^2`.
- **Its map** is the lamp end's raster, and the read looks it up at a row event (`arrival=map`). The
  direct shadow of each direction is exact by point; the sky's directions are the quadrature (the
  visibility is taken at the node's mean direction, the sky's radiance by its 4 x 4 mean). Each node
  declares its width (`sqrt(2 pi / d^2)`) for the penumbra's ramp (7.2).
- No part of the sky is a line (no `emit_rest`). A sky with a sun or a lamp beside it keeps its own
  pencils or lines per source part.

### The light the sky brings into the solve

It is the same for every `skyd`: in the default form (`sources=split`) the sky's field form, laid on the
exposed in-entries by a fixed lattice of directions (6.6), with no line and so no deviation of drawn
lines. Only the comparison setting (`sources=rays`) draws the environment's random lines when it has no
pencils. Each is walked to its first surface event and on through that cell to its out-entry, where it
joins `S`; a drawn line leaves a deviation at the resolution of the patches it is deposited on
(low-frequency blotches over every surface the sky lights).

The environment declares its field form as `Source::sky`, the radiance a line that leaves along `d`
finds, when every source of the empty space is an environment (`SourceAsks::FIELD`; there is no program
key for it). Its light is `L(q) nu(i) sink(rev(i))` on the in-entries of the exposed sides. It is a
function of the entry alone, so its direct shadow is at the bins' resolution (the patches' squares show
in a contact shadow). The camera's direct view of the sky and the sink's answer do not go through it.

### The sky sampled at the receiver (`skyd = 0`, the default)

**The broad part of a source** is the part that no pencil of the cell represents: with `skyd = 0` the
environments, and with the pencils of a sun or a lamp beside them the complement of those. The cell
declares it as `Source::toward_broad`: for `u` it chooses one environment of its list by `u.x` with
equal probability (`u.x` rescaled inside it) and gives that environment's point toward the event, with
the environment's density divided by their number. A source that declares no broad part is taken whole.

**Where it is drawn.** Where the read takes a source's direct light by connection (the camera's event,
with the sources that have a map taken by the map, and an event of a reader's line) it draws the broad
part like any connection, by draws of its own, always: `k T L / p` for the event's kernel `k`, the
transmittance `T` of the straight segment, the radiance `L` and the density `p` of the point in the
source's measure. The rest of the source, its narrow part, is taken beside it: by its map where it has
one, else by a connection of its own (`Source::toward_rays`; `gd x gd` points at the camera's event, one
at a later one). The two are disjoint parts of one source and add, nothing of the measure is counted
twice, and each has its own number of draws: a sun of small width needs one, a sky many.

**The draws.** The estimator is the mean of `n` such connections at the points

    u_i = ((i + 1/2) / n, ((i s mod n) + 1/2) / n)

of a rank-one lattice of stride `s` in the unit square, shifted on the torus by a pair of numbers the
event's key gives (a draw made again by each repetition of a read). Each point is then uniform in the
source's broad part and the mean is unbiased whatever `n`; the lattice only spreads the points, using
each stratum of each axis once.

**The number of draws** `n` is the key `skyn` (default 16; a power of two from 4 to 256; any other value
is refused by name), independent of `g`. The count 16 is a choice between noise and time, not a derived
constant: the time of the draws grows with `skyn`, and only the grain of the picture falls with it. The
mean absolute error of one picture at 480 x 270:

| scene | 16 draws | 256 draws | 128 pencils (`skyd=8`) |
| --- | --- | --- | --- |
| arcade | .0465 | .0426 | .0429 |
| reading room | .0071 | .0052 | .0052 |

Over blocks of 32 x 32 pixels 16 draws are nearer the reference than the pencils, whose shadows keep
their edges.

**The stride** is the odd number whose lattice has the longest shortest vector on the torus (the points
are then as far apart as the lattice allows), the smallest of those that tie; not 1, which ties at 4
points and puts every point on the diagonal. One table serves every program that draws this lattice:

| n | 4 | 8 | 16 | 32 | 64 | 128 | 256 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| s | 3 | 3 | 3 | 7 | 27 | 23 | 27 |

For 4, 8, 32 and 128 it is that rule. For 16 and 64 the rule gives the same shortest vector as 3 and 27.
At 256 the stride 27 has 0.955 of the longest shortest vector (71, 119, 137 and 185 have it).

### Where the sky stands open

In a room with a window nearly every draw by the sky's own brightness ends on a wall
(98.5 % of them in `reading_room`), and the few that pass stand as specks. A solve knows more: from
which directions the sky came to each piece of a cell's faces.

**The chance of a part.** The source also gives its broad part cut into parts by
direction (`Source::toward_broad_parts`: a grid of blocks of the map's pixels, each with its chance under
the source's own law, and a draw within a part by the same law). A draw takes a part first and then a
direction in it. The chance of part `k` at an event is

    P_k = g w_k c_k o_k / (sum_j w_j c_j o_j) + (1 - g) w_k,
    g = (1 - O) / 2,   O = (sum_j w_j c_j o_j) / (sum_j w_j c_j),

- `w_k` the part's chance by the law;
- `c_k` the cosine of its middle direction at the surface (1 where the event answers from both sides; a
  part whose corners alone are in front counts a little);
- `o_k` the share of the part that stands open, as the solve found it at the piece by which the way there
  leaves the cell;
- `O` the share of the light of an open sky that is said to come: in a closed room with a small opening
  half of the draws go by what the solve saw; under an open sky none, for there is nothing to gain and
  the law's draws lie more evenly.

**The edges.** At the piece's edge an event may look past what the piece saw, and the edge of an opening
may lie in a part that no direction of a look fell in. So `o_k` is at least the mean of what the pieces
that touch the piece say, and at least the mean of the parts that touch `k`; what the piece saw itself is
never thinned by either. It is kept by place, on a lattice half as wide as a piece.

**Why the mean is right.** Every density is that of the whole mixture, so the mean is the law's whatever
the solve said, and no density falls below half of the law's. The chances are added up in one order, rows
and then columns, and the lattice's point is sent through that one sum: neighbouring points stay
neighbours. Where nothing was seen the draws are the law's, number for number.

**Who says it.** The gaze does (`seen_sky`), from its looks: each direction of a look that met no region,
with its measure. What comes through a cell seen has lost its way: it is laid over the entry's own square,
by the measure that passes, and by no more than the light that arrives there beyond the sky already found.
The full solve does not: it knows what leaves to the sky by a whole direction square, 45 degrees wide at
`K` 4, and that tells a draw nothing. The grid has as many rows as the looks of a face tell directions
apart along one axis (`K` times the directions a side of a look), and never more than the map has. In a
cell so open that less than one of an event's draws would go by what was seen the law is kept.

**Where it is used.** Every connection to the sky: `D` of the Flight read, the camera's events and the
lines' later events of the Ray read, the emission of a medium. The wall clock time of the Flight read at
480 x 270 on 12 threads, by turns:

| scene | by what was seen | by the law | by the law, twice the draws |
| --- | --- | --- | --- |
| `reading_room` | 2.0 s | 1.6 s | 1.8 s |
| `arcade` (open on one side) | 4.1 s | 3.7 s | 3.9 s |

In `reading_room` the bright points are gone, which twice the draws only halve in strength. `arcade` is
calmer than by the law at the same count, and no better than by the law with twice the draws.

### The lines of a read, and the truth

- **The read.** An event that has a kernel takes the environment by its connection (above), so a line
  that leaves it and reaches the sink does not count it again. A line that left no such event (the
  camera's own, one after a sharp surface, one from an event whose cell gives no kernel) adds the
  sky's radiance when it reaches the sink.
- **Truth and ledger.** Particles of the environment start on a disc that covers the scene,
  across a direction uniform on the sphere, each carrying its share of `L_env x pi R^2 x 4 pi`;
  only those that enter a region are booked, and emitted + entered = absorbed + sink.
