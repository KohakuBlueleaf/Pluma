# 6. The solve (CARRY)

The solve finds the light on every face of every cell: how much leaves each out-entry once all
reflections are counted. One pass over the cells gives one reflection, so the light is the fixed
point of a linear equation, and the solve iterates it until it stands. It knows nothing of the
camera; the read (section 7, its readers in [`readers.md`](readers.md)) turns its result into a
picture.

This section says first in which two forms the light is carried, then how the stages stand around the
loop, how the geometry is found and how the work is counted. 6.1 to 6.8 specify the parts. Two pages
refine them: [`transport_binding.md`](transport_binding.md) (how field and lines are bound) and
[`field_in.md`](field_in.md) (a relation line that lands on an in-entry).

## The two forms of the light

(CARRY) carries the light in two forms (formulation 9.1, (TWO)); in this realisation (6.6) a
light is LINE-CARRIED, `y0`, from its source until a cell's answer writes it in a row, and
FIELD-CARRIED, `u`, after. Each is carried in the form that can hold it:

- **Line-carried light is carried by lines.** Free passage is not held by a bin (a direction
  square would spread it over its whole width at every cell it crosses). The lamp end
  `S = s^R + M^R H y0` is therefore made by lines: on every emitter that is carried by
  rays (6.6: by default an area lamp and the sky enter in their field form instead) a lattice of positions (by
  the triangles' map, section 5) by directions about its normal, uniform in projected solid
  angle, jittered and keyed inside the emitter; each line is walked through the cells by the
  contract (free passage exact, the hand-over the identity on lines), through every pass and
  ray line, to the cell `c` whose answer writes it in a row, and on by `c`'s own walk until it
  leaves `c` or is absorbed there. Its weight is added to `S` at the out-entry by which it
  leaves `c`. A line that reaches the sink first is booked to the sink, one absorbed to the
  absorbed. `S` is a source's field form: the framework asks the cells' ray form for it
  exactly where visibility is, and nothing else.
- **Field-carried light is carried by the field:**

      u = F H u + S,        F = F0 + F1,   H the hand-over of sections 3.2 and 4

  solved by the two-level iteration of 6.1 until the change of a plain round is below 1e-7
  (`solve_stop`: the rest of the solve stands at about a percent) of the solution's sum. `xu = H u`
  is the in-field. `F0` here carries the field light a cell sends on without its row (6.7): smooth
  light, which the bins hold to their own resolution.

No table carries `y0` in bins. Ledger, to rounding: the power emitted equals the lamp end's
own (to the sink, absorbed before leaving the first cell) plus the power absorbed in the cells
(`F`'s `absorbed` applied to `xu`) plus the power the field sends to the sink.

## The frame

The frame is the module `backend/frame`, above the stages. The back end's solve has three places and
no fourth: ONCE BEFORE THE LOOP, THE LOOP, ONCE AFTER THE LOOP. Inside the loop only matrices act
(the cells' blocks, the hand-over `H`, the empty space's table), so nothing else runs there.

Every other operation of the back end is a **stage**: a name, when it runs (before or after the
loop), the named products it needs, the named products it makes, and its run.

**The standard stages** are the lamp end (before: makes `S`, `laid_in` and its ledger; 6.5, 6.6) and
the differences of 6.2 (after);
the cells' own BEFORE_SOLVE and AFTER_SOLVE callbacks (5.1) run in the same two places, inside the
call of the loop.

**The products** are one registry (a name, a typed value): the frame puts in `cells`, `scene`,
`operators`, `carrier` and, after the loop, `solution`; a stage that needs a product nobody makes,
two makers of one name, a stage that makes what the frame makes, a stage before the loop that needs
the solution, and stages that need each other are refused by name before anything runs, and the
stages run in an order their needs give.

**The one entry** takes unified cells and the counts and does assemble, bind (`prepare_operators`; a
cell that gives the field part only gets the framework's table ray part), the carrier, the stages
before the loop (one of them makes the entry relation of 6.7 when cells are chosen), the loop (6.1,
6.4, 6.7), the stages after it, and returns the registry and each stage's cost; the read (7, 7.1)
stays its own call on that result, so that several cameras and several `e` read one solve. The cost
table is by stage, in counts with the time beside, and when a read's stats are given, the read's
row.

### The correction (`correction.cpp`, after the loop)

A cell may give, as products of its AFTER_SOLVE callback, `correction_private` (by unknown of its
first private set) and `correction_out` (by out-entry, the cell's own numbering). With
`FrameCounts::order` > 0 the frame, after the first solve, adds them to the sources `S` of the
ORIGINAL right-hand side, solves again with the same options and the same entry relation, and
repeats `order` times (the cells' callbacks run at each solve, so the last solve's products are made
from the corrected light): the fixed point of `u = T u + S + c(u)`, the second-order one.

The solve is not changed; the stage's row of the cost table (`correction`) has the solves it added
(`order` of them, their rounds) and the values it laid; a run in which no cell gives a correction
adds none. The text of the correction is 5.5 H.

## How the geometry is found

### Construction geometry

`BOLT_RASTER_CONSTRUCTION` is a CMake option, off by default.
Off uses scalar first-face searches, one entry walk per position and independent lamp entry queries.
On enables the direction tiles, parallel or paired entry layers and lamp-centre reuse below. The
quadrature, solver, camera raster, light map selection and gather are independent of this option.
Unsupported bundles still use scalar walks. Both builds use the same cell and solution contracts.

### Direction tiles for table decisions

Keep the adaptive directions and their order. For each sending
piece and direction square, partition actual directions by sign and magnitude of their components. On first
use of a tile, conservatively project candidate region boxes into it. A finer direction raster stores
a face only if the entire direction bin enters it before every competing region. Bound each plane's
directional dot product at the component extrema. For an entering plane the farthest possible entry
must precede the earliest exit, and its nearest possible depth must exceed the other entering planes'
upper bounds. Use strictly separated depths across regions too. Keep the exact padded box test on the
winning region. An empty bin needs no search. Ambiguous bins (including near-parallel planes) retain
the original ordered search. Reuse a previous point answer only for an identical direction in the same
tile. `TABLE_DECISIONS` counts requests, sending pieces, coarse projections, retained candidates, exact
reuses, fine bin builds and their plane bounds, direct answers, and their individual box checks. Only
remaining searches visit `first_face`. The bin width affects certification rates, not quadrature.

### Reuse and region coverage

`GEOMETRY_REUSE` counts lamp centre entries retained from a previous
probe rather than computed again. `REGION_RASTER` counts tile setups,
plane bounds, covered positions, reconstructed entries and fallbacks. `entry_plane` counts full local
slab queries as traces and individual plane evaluations as tests, including isolated known-plane
reconstructions. Do not add the reconstructions to these tests a second time. These local computations
are separate from searching the carrier's region tree.

### Camera entry

A crossing selects the cell and entering face. Both map realisations reconstruct the entry from the
original camera line and the selected face plane, in the cell's coordinates. Do not use an
interpolated distance or a distance accumulated along the preceding cells to seed a continuation. If
the face does not give a finite, forward entry inside its closed polygon, or it lies beyond the
mapped surface by more than `edge_depth_tolerance` of the larger depth, resume from the origin. A
known-plane evaluation is one plane test, not a region search.

### Visibility hints

Only the first entry of a camera meeting or a lamp centre may carry
its cell's opaque visibility key as a hint. A cell may ignore it. A triangle region that recognises the
key retests the proposed interior piece on the unmodified local line, after checking the entry face.
A hit strictly inside the segment gives an upper bound, not an answer. Keep a guard band of
`piece_tree_pad` of the larger of the proposed depth and the origin magnitude on speculative box
culls: the padding of a tiny distant leaf may round away even when a depth tie remains possible.
Use the unexpanded depth at the leaf. Traverse in the original order and keep the usual tie
rule. If no leaf confirms a hit within the bound, search the original segment without the hint. Holes
resume without it. Only the final answer writes a row. `HIT_HINTS` lists primitive probes (already in
`cell_nearest.tests`), valid bounds, winning proposals and restarts. No probe replaces a traversal.

### Parallel entry raster

For a fixed entry face and direction, project the interior triangles
onto the face's actual position samples. Factor the two barycentric tests and the depth test
into setup per triangle and evaluation at the sample. Keep the same order of arithmetic as the
line predicate, the strict exit bound and every positive crossing sorted by depth and member.
For each proposed fragment, also test its triangle's padded leaf box against the original interval.
Ancestor boxes enclose that box; the leaf test preserves the scalar predicate even for a rounded
edge hit rejected by the slab test. Count these checks separately as `ENTRY_LAYERS.leaf_tests`.
Report allocated capacities for the entry buffers (offsets, view headers, samples and hit vectors)
as a maximum per projected cell, not as a process-wide memory peak.
A raster can process samples in blocks, without snapping a position to a different lattice.
The receiving code still consumes rows in the original entry order. Use this direct scan when
there are enough samples to share setup and the triangle count is small; keep the tree for
sparse bundles or expensive overdraw. Count actual projected views, triangle setups, coverage
predicates, stored layers and peak layers per position separately from `cell_all` and `cell_pair`.

### Paired entry layers

With one direction per direction square, two positions of the same
entry have parallel segments. For a two-position entry, visit the triangle tree once, propagating a
mask of the positions covered by each node's box. Retain the individual exit bounds, intersection
predicates and sorted layers. Consume both lists in the original order. Other entries and departures
use the scalar path. `cell_pair` counts nonempty shared traversals, nodes popped and actual triangle
tests; `LAYER_COUNTS` gives the positions, individual box tests and returned intersections in those
traversals. Count each shared traversal once, not once per position. For comparison with `cell_all`,
use scalar nodes plus individual box tests for the number of box predicates. This is sharing a tree
walk, not replacing it with a triangle raster.

### Common-origin field-law directions

A set of outgoing lattice samples is not yet a set of
region requests: every child must first ask the departing cell and resolve its shared face. A
projection over the lattice is admissible only for a request that subsequently enters empty space
with the same origin, direction and excluded cell. Retain the actual step key for equal distances.
The angular pilot and final reductions and conditional samples must keep their original order.
Other origins, turns, or subsequent crossings use the general carrier.

For a compact set of regions, scan leaves in the original right-first order. A leaf's padded box
is contained in all of its ancestors, so its own interval test against the current nearest depth
suffices. Project each region onto the surviving directions of the event, one plane at a time:
the signed distance numerator is shared by the entire bundle. Keep a last entering plane and a
first exit depth per sample, and resolve a region's coverage before updating the depth buffer.
This is a sparse directional raster, not a change to the lattice or a replacement for a cell answer.
Charge all samples, including unused predictions, and only credit the lookups actually consumed.
For adaptive draws where the next samples are not known yet, keep the original search.

## The cost table

Cost is counted, not timed: the time stands beside the counts.

### The classes of the counts

Cost is the count of computation; every stage is a row (assembly, builder, channels, lamp end, the
entry relation `kept relation`, loop, differences, the read when given) and nothing a stage computes
stands only in its note.
- LINES are walked through cells and their SEGMENTS are the cells' answers to them; of the segments
  the EVENTS (an answer at the cell's content, which gives lines) and the lines DRAWN at events are
  their own columns.
- GEOMETRIC operations that are not lines are one class counted by named unit: the interface's face
  pairs, subtractions and grid cells, the hand-over's directions looked up (an `m x m` lattice a
  square of both sides of a shared part), the table's directions landed, receiving faces examined,
  receivers clipped, fragment splits, receiving pieces intersected and sub-directions looked up, the
  channels' piece-face pairs, cone tests and blocker tests, the faces the lines' steps tested, a
  pencil's raster.
- MULTIPLY-ADDS (a channel) are by matrix: in the loop, a round's of the cells' blocks, `G`, the
  transport (hand-over and table) and the unknowns times the applications, the coarse correction
  times the corrections, and once the right-hand side, the in-field after the loop, `G` on the
  private unknowns (the landed flux, a callback's, its own line of the loop's matrices), the
  ledger's application of the blocks, the coarse rows `R T` and the factorisation of `A_c`
  (`n_c^3 / 3`); after the loop the differences' reads of the KEPT values, the transport and the
  first differences.
- STORED values are by what holds them, each counted by the stage that makes it (the loop holds only
  the coarse level and the solution).

Every count is an integer of 64 bits (`OpCount`).

The last row is the frame's totals by class (the geometric sum with its units listed).

A cell that expresses its part says what making it cost in the part's `made` (the lines it carried,
their segments, its other operations and the values it stored, each by a name that says its unit);
the builder row adds them to the framework's builder's (the sum of the cells' lines and segments,
their operations as geometric units, their stored values by name).

**The formula kind says**: its regular lines and the segments of their gaps,
`formula: lines' crossings of the content`, `formula: law lines drawn` (the calls of the triangle
kind's `line` for the law at the crossings), `formula: B values formed`, and as stored values
`formula: arrival tables S_x, S_z` (the tables the products after the solve need; its blocks are in
the cells' blocks).

### Work at the query site

With `cost=1`, `read_scene` records searches by stage. A dispatch starts a line;
a segment is a transport step. Neither counts searches. One search of a nonempty cell tree (nearest or all
crossings) counts one trace, including misses. Empty-tree calls are separate. Count nodes popped and primitive
tests actually made after exclusions. An analytic test is separate from a tree walk. Region searches and their
box and plane tests are another class. A raster lists setup, tests, coverage and fragment answers separately;
a grid point is not a trace. An answer that starts a search is visible in both its role and its execution class;
never add those views of the same work. Counts include repeated work, not just the last accepted result.

For the CPU control `control_segments`, report integer totals by camera, bounce and shadow. Each estimator
request can make several nearest searches (e.g. through partial coverage). Count the searches, visited nodes
and primitive tests inside the tracer, separately from the number of requests. Normalise by pixels or by
pixel-samples only after summation. A cell search and a whole-scene search have different domains.

The records on standard output are integer counts for the whole run. Sum repeated records of the same
stage and kind; zero-only query and draw groups are omitted. Workers keep separate counters. The command
collects and resets them between parallel regions. For example, `relation_pilot` and `kept relation` split
the searches of the entry relation; its FRAME DISPATCH line already includes the pilots. Take the
maximum, not the sum, of `max_layers` and `max_cell_bytes` across reports.

- `QUERY_COUNTS`: `cell_nearest` and `cell_all` count triangle-tree searches. `cell_analytic` counts
  direct plane and sphere tests. For `region`, nodes are boxes visited in the carrier and tests are planes
  examined on entry. For `first_face`, a trace is a remaining scalar search, including misses;
  nodes are candidate regions and tests are planes examined. These are not triangle-tree traversals.
- `TABLE_DECISIONS`: requests equal direct faces plus direct misses plus exact reuses plus `first_face`
  traces. `winner_tests` and `plane_bounds` are outside these scalar traces.
- `DIRECTION_RASTER`: each view covers one common origin. `points` is the submitted direction count,
  `planes` the per-face setups, `boxes` the leaf masks evaluated per sample, `tests` the directional
  plane evaluations and `used` the number of results actually consumed. Unused projections still cost
  work. Only `used` can be compared with saved `region` traces.
- `RASTER_COUNTS`: `points` is lattice size; `tested` counts triangle/point pairs, `covered` those
  covered before visibility selection. `face_*` is the separate region pass. `READ_COUNTS` reports primary
  samples and additional repetitions separately.
- `FIELD_DRAWS`: Rank, grid and Angular attempts precede weight rejection. `continuations` draws the
  field law again at subsequent events; `slots` counts explicit ray slots, `mass_probes` gather weight
  samples. Compare with surviving lattice lines, not with dispatches. `READ_WORK` gives the picture's work,
  including repeated samples. Row items and the subset of Angular products are not additive.
- `PT_COUNTS`: `nodes` counts mesh and group box tests actually performed, not cached decisions;
  `tests` counts ray/triangle and coplanar point/triangle tests. Shadows include both sampled surfaces and
  connections tested by `unoccluded`. The counter uses the control's material and lamp interfaces. Earlier
  counters without these interfaces can follow different paths on scenes with those laws or lights.

The weighted table below remains an estimate, not a sum of the query records. Its camera
raster column counts point tests, not output size. Row look-ups and angular projection
geometry are included. Do not compare weighted totals across accounting versions. Matrix counts include
modelled work such as factorisation; stored values are not peak bytes or measured traffic. Use an
uninstrumented run for timing.

### The cost by class (`print_cost_classes`, printed by `read_scene` after every frame)

A row a stage of the frame, then the read's rows (including angular projection when used; its camera raster, its events, its look-ups, its lines and
finite-light visibility), each class in a column of its own and never added to another: RASTER CELLS
(triangle/point tests in pencils and the camera), VECTOR OPERATIONS (the
geometric units: planes, faces, polygons, receivers), EVENTS and DRAWN SAMPLES, MATRIX MULTIPLY-ADDS
(the stored values times their applications), LINE SEGMENTS (a cell's answer to a line) in two
columns, SPACE (made once for the scene: the operators, the tables, the lamp, the relation) and
PIXEL (the lines of the picture), LOOK-UPS (a stored value read by the read: the field's reads of an
in-entry, a table, a row or a lamp map; booked once, here, never also as
multiply-adds, which are the rows' entries) in the same two columns, and the values STORED (what is
held in memory: both compressed copies of the entry relation's rows, by row and by column, among
them), which are memory and are not added.

**The combined equivalent** converts each class to one vector operation (a multiply-add on a
three-vector): a raster cell 2, a geometric unit 3, an event 33, a drawn sample 17, a matrix
multiply-add 1, a line segment 170, a look-up 1; the weights are printed beside the table.

Every row is marked FIXED (it does not grow with the picture's pixels: every stage before the read)
or PER PIXEL (the read), and CACHEABLE (unchanged while the scene and the lamps stand: every stage
before the read) or not (the read: it reads the camera); the four sums of the combined equivalent
(fixed or per pixel x cacheable or not) follow.

The read's line segments are every segment the read makes, each once: a cell's answer to a line
(also those of the reader's own light's lines), a stretch through the empty space between regions, a
connection (also those of the reader's own light's lines) and a look-up of a lamp's map that was not
sure and resolved by a line; the pixels' walks are PIXEL. The lamp end's
lines count the sub-lines a quad is laid as (k x k lines for a lattice cell whose lines turn) and
the crossings its first segments laid.

**Finite-light visibility** charges one geometric unit per support triangle tested, shadow clipping
input edge and bound tested. Count one sample per area draw, a second for each split, plus each
rejected proposal. An accepted proposal is already the returned sample; an exhausted sampler uses a
fresh uniform draw.

Charge `read: area visibility` for PIXEL, including repetitions. A
separate visibility line for bin subdivision or a masked residual is one segment (`bin_visibility`),
distinct from the map fallback (`map_unsure`). The AREA detail lines break down this work; do not
add them again.

Compare cold renders by the full class TOTAL, not the unweighted `combined` in the cost file.

### The keys of `read_scene`

`read_scene` takes the keys of its own table: an unknown key, an integer key that is not an integer,
and a key with no effect in the chosen read are refused; the `counts:` line and the SUMMARY line
print every key that changes the result with the value taken, and the usage lists every key with its
default as parsed.

The read's forms are read keys, so the bench can vary them on one frame:
`gather=lines|rank|angular|split` and
`dform=point|ramp|share|march|lines`, `dm` (the area lamps' direct term); the CLI resolves its
reader-specific defaults in `read_keys.hpp` before making `ReadOptions`.

The frame key `sources=split|rays` (default split) is the comparison setting of the lamp end: with
`rays` every source is carried as rays (the sky's lattice as pencils, the emitter points refined by
their pilot, which is the only setting in which `ejoin` and `emax` act).

With `read=lines` and `e=0` (path tracing by the cells) the frame runs no builder and no solve: the
cells are assembled and bound (a cell that gives the field part only has the framework's table ray
part) and read.

## 6.1 The two-level iteration

A plain round `u <- T u + S`, `T = F H`, converges at the rate of `T`'s largest eigenvalue,
about the mean albedo: the slow part is smooth (the room's total energy, one room against the
next through a door), and it is slow whatever the bins. It is removed on a coarse level; a
round stays one application of `T`.

- **Coarse unknowns:** one for every block of out position pieces: the sum of `u` over the
  direction squares of the pieces of one face whose grid cells lie in one `b x b` block of
  that face's grid (`b = 1`: one unknown a piece). `R` sums an out-entry's values into its
  block's unknown; `P` gives each entry of a block the share of the block's measure that is
  its own, so `R P = I`.
- **The block's size is set by the counts, once a scene:** the factorisation of `A_c` costs
  `n_c^3 / 3` a channel and the loop it serves costs its rounds times the products of `T`;
  `b` is the smallest power of two for which the factorisation's count is not above eight
  applications of `T` (the loop it leaves; `COARSE_FACTOR_APPLICATIONS` in `solve/coarse.cpp`).
  The coarse level is a cost and no part of the answer: the solution is the fixed point of
  the plain round whatever coarse space is used, so `b` and the eight only say what the level
  may cost against the rounds it saves, and a level that costs more than the rounds it
  saves is a loss and no error.
- **Once, when the operators are made:** the coarse rows `R T` (sparse) and the coarse matrix
  `A_c = I - (R T) P`, factored (dense, a channel). `R T` is made as `(R F) H`: the rows of
  `F` are summed into their blocks first, then multiplied by `H`; made as `R (F H)` the
  products are those of every row of `F`, the same for every block size, and came to up to
  27 applications of `T` (measured), more than the loop they are meant to shorten.
  Measured with blocks sized by the rule and the rows made as `(R F) H` (the set-up's
  products fall 5 to 14 times): 15 to 40 rounds where the plain iteration takes 31 to 107,
  the whole count 0.36 to 0.96 of the plain iteration's, never above it; one unknown a piece
  takes 6 to 10 rounds at 10 to 100 times the plain count (its factorisation).
- **A round:** `u' = T u + S` (the plain round); `d = u' - u`; the coarse residual
  `r_c = (R T) d`; `e_c = A_c^-1 r_c`; `u <- u' + P e_c`. (The error `e` of `u'` obeys
  `(I - T) e = T d`; `P e_c` is its Galerkin solution in the coarse space.)
- **The stop** reads the plain round's own change `|d|`, before the correction.
- **Check:** the solution equals the plain iteration's to 1e-10 of its sum; the count of
  applications of `T` is printed for both (plain: 40 to 50 on the scenes here).

The plain iteration stays in the check as the reference and nowhere else.

## 6.2 What an entry cannot hold of the solved light (once, after the loop)

The solve knows more about the light in an entry than its mean: an operator's row says which
lights the entry is made of. This is made once after the loop, from the solved `u` and the
operators' own rows, and stored an entry and a channel, as radiances; the read looks it up.
`D_pos` and `D_dir` are first-order ESTIMATES of the size of the one error of the field (formulation
9.2, (COV): the covariance, inside an entry, of the light with what receives it), taken from the
differences the solved values themselves show; they are not bounds (at a jump of the light inside an
entry the true difference is not seen by its neighbours), and nothing in the solve is decided by them.

- **In direction, `D_dir`.** An out-entry `e` of a cell holds `u_e = sum_j P[e,j] xu_j +
  (scattered part)`, where `P` is the cell's passage (`F0`; for the empty space its table
  `G`, with the sink's share as one more light, `L_env`). Radiance is unchanged along a free
  line, so the passing part of `e` is a set of lights of radiance `L_j = xu_j / m_j`, each
  over the share `P[e,j] m_j` of `e`'s measure; the scattered part (`F1 xu + S`) is one more
  light over the rest of the measure (the rest of the solved `u`, so that an entry of one
  light is 0 exactly). With `Lbar_e = u_e / m_e`,

      D_dir(e) = sum over the lights k of  share_k |L_k - Lbar_e|  /  m_e

  the L1 distance of the entry's lights to their mean. A face in which a diffuse surface
  lies has one light: 0. An entry that mixes light passing a region's free space with light
  scattered by its content, or the lights of several far entries, has what it mixes.
- **In position, `D_pos`.** The first difference of the solved light: the largest `|Lbar_n -
  Lbar_E|` over the entries `n` of the same direction square in the pieces of the same part AND THE
  SAME FACE that share an edge with `E`'s piece (a direction square is numbered in its face's own
  frame: the squares of two faces are never compared by their index, and an edge between two faces
  gives no difference). An edge that is a cut line inside one grid cell (section 3, M2: the planes
  of the cells that touch the face) is not an edge here: across it the light is different light by
  construction and no piece holds both sides, so the jump there says nothing of what `E`'s own mean
  hides. So the neighbours are the interface's list of edge-sharing pieces without the pairs that
  lie in one grid cell.
- **An in-entry** takes both through the hand-over (across a shared part, or the empty
  space's table): the shares of the out-entries it is handed, each with its own value, and
  for `D_dir` their distance to the in-entry's mean as further lights; the share of its
  measure that no out-entry reaches (the sink's) is a light of radiance 0 in `u`.

They are radiances and the read divides by the reader's own light: nothing is a length,
and no scale is a cell's. Finer bins make them smaller where the light is
smooth, and then more lines read earlier: that is all finer bins do.

## 6.4 The solve on unified cells

The solve of section 6 and 6.1 on the unified cell (module `backend/solve`, after the assembly
and before the lamp side, which needs the cells bound to the assembly's entries). The
mathematics is 6 and 6.1; what changes is the form: `F` is no longer one table built from a
scene but the cells' operators on the assembled entries, and the stage reads a cell's blocks
and nothing of what a cell is made of.

### Unknowns

The assembly's numbering: the global entries, then each cell's private
unknowns. `u` holds the flux each out-entry sends on and each private unknown's value (zero
on in-entries); `F` reads the in-entries and the private unknowns and writes the
out-entries and the private unknowns. `X` puts `H u` (the hand-over and the empty space's
table) on the in-entries and lets the private values through, `T = F X`, and
`u = T u + b`, `b = S + F laid_in`: `S` and `laid_in` are the lamp side's (6.5), `S` zero
on the in-entries and `laid_in` zero elsewhere (else the solve refuses). `xu = H u` is the
in-field of the solve; `in_field = xu + laid_in` is what a cell is given as its in-field
(a cell with no ray part gets the light the lamp side laid on its in-entries too).

### The operators (`prepare_operators`)

For every cell with a region: `express(entries)`
when set (called once a cell, in the cells' order, serially, with the assembly's entries:
it binds the cell, 5.1), else the framework's builder through one cache. The part is also
stored as the cell's `field`, and the private unknowns are numbered. `apply` is `F x`
block by block, parallel over cells (a cell writes only its own out-entries and private
unknowns); a block with a PRODUCT set is a read's row and is never applied here. A block
that goes from an out-entry or to an in-entry is refused at prepare. In the same step a
cell's `express_source` gives its source's field form on the same entries, stored as
`source.field` (a vector of the wrong length or on an undeclared private set is refused),
so that the lamp side lays the source's light by it; a cell without keeps its lines.

### The apply by format and the storage mode

`apply` takes a block of every format: a SPARSE block by its triplets, a DENSE block by one matrix a
pair of groups (a piece's in-entries by a piece's out-entries), a LOW_RANK block by `U (V^T x)` a
pair of groups (the pairs that do not pay kept dense), an APPLY block by the cell.

`prepare_operators` takes a storage mode (SPARSE, the default, DENSE, or LOW_RANK with its
tolerance, the one cost-against-quality knob) and converts each cell's bound field part after
validation (`convert_field_part`; the parts the builder's cache shares are converted once; the cell
keeps the part it gave in `field`, the operators hold the converted one). The counts of the
operators are those of `cost_of` (stored values; multiply-adds of one application of `F`, a
channel), and the loop's row of the cost table reads them. The coarse level reads a block of any
stored format by its triplets, and `make_differences` reads a KEPT block so.

What a mode does.
- DENSE is the same operator (u equal to rounding; the coarse level's block size follows the count
  of one application of `T`, which a mode changes, so the rounds compare at the same block size).
- LOW_RANK is the operator to its tolerance, and every column keeps the sum it had (the conversion
  scales the right factor, and keeps a pair dense where a column is not represented to the
  tolerance), so a truncated block creates and loses no light: the builders' columns book what they
  take and the ledger closes to the convergence in every mode.

### The iteration

The plain round `u' = T u + b`, the stop on the plain round's own
change (the worst channel's `sum |u' - u| / sum |u'|` at most `solve_stop`), then the
correction. A solve that has not stopped after `max_rounds` (an argument, no default)
throws.

### The coarse level

As in 6.1 with the unknowns of a unified scene: blocks of out
position pieces (a part of a face, `b x b` grid cells), `R`, `P`, `R T = (R F) X` made
block by block from the blocks of any stored format that end on out-entries (rows summed into their
block by the source unknown, then an in-entry source times its row of `H`, a private
source straight through), `A_c = I - (R T) P` factored. The private unknowns of a cell
belong to that cell's coarse space: each private set of a cell is ONE more coarse unknown
(`R` sums the set's unknowns, `P` gives each the share `1/count`, `R P = I`), its row of `R F` the sum
of the rows of the blocks (and of `G`'s values) that end on the set. So the paths out-entry
-> in-entry -> private unknown -> out-entry are in `A_c` and the correction `P e_c` moves the private
values too; the shares only decide how good the correction is, the iteration's fixed point is the
solution whatever the coarse space. The block size is the rule of 6.1 with the private sets counted
in `n_c`, and one application of `T` counted as the
multiply-adds of the stored blocks (`cost_of`) plus the values of `H` plus the unknowns (an APPLY block's cost
is the cell's and is not counted).

### A block whose rows cannot be read (APPLY)

It has no row to sum, so its part of `R T`
is made by applying it: once, to the columns of `X P` (one application of the APPLY
blocks a coarse unknown), for `A_c`; and at each correction to `X d` (one application of
the APPLY blocks), for `R T d`. The correction is the same linear map as with rows, so a
scene whose cells are all APPLY blocks gives the SPARSE form's solution and its rounds
(checked). It costs `n_c` applications at set-up and one per correction.

### Callbacks

BEFORE_SOLVE callbacks run once before the loop, given what exists then (only the right-hand sides
`b` of their private sets: a callback that takes another vector before the solve is refused),
AFTER_SOLVE once after it, given what they declared (the cell's out-field `u`, in-field `in_field`,
private solutions, right-hand sides, and the flux the relation landed on the private unknowns,
`RELATION_LANDED`: G applied once after the loop to the solved `xu`, only the values of G on private
unknowns, no pass of the loop; the landing of the laid-in light is already in the right-hand side;
and `DARK`, before or after the solve: which of the cell's in-entries and private unknowns are
structurally dark, below). Serially, cells in order, items by name; each product the callback
declared must be made (else the solve throws) and is stored by cell and name.

### The structurally dark unknowns

They are made in `backend/solve/dark.hpp`, once between the build and the loop, by the solve; the
frame counts it as its own line of the loop's matrices: the non-zeros read.
- An unknown is LIT when the right-hand side holds light on it (the lamp end's `S`, a source's field
  form, the landing by the relation of the laid-in light), when light is laid on it (an in-entry),
  or when a LIT unknown has a non-zero in a block that feeds it (in-entry to out-entry or private,
  private to out-entry or private; the relation's values in place of the chosen cells' KEPT in-entry
  blocks; an APPLY block feeds its whole to-set from any lit unknown of its from-set) or in the
  transport (an in-entry is fed by the out-entries the hand-over and the table land on it): a
  reachability over the operators' non-zeros from the sources.
- An unknown that is not LIT is DARK: whatever the solve does, no light ever arrives there.

This is exact and a property of the operators.

A cell that takes `DARK` gets its dark in-entries and private unknowns, and the read keeps the set
(`FieldSolution::dark`).

The rule for a cell is that what it reconstructs is defined on its surface MINUS its dark patches: a
support (a reconstruction's, a slope's stencil) never contains a patch of the other kind (dark
against not dark) and never reaches through one. The formula kind's patches (5.5) take it so: a
patch is dark when all its leaving states are, its support is itself, the patches that share an edge
with it and those one more shared edge away whose discs meet its disc, through patches of its own
kind only (never a patch that is merely near: the two sides of a thin wall are near and are not
neighbours); `neighbours` is the one list the reconstruction, the slopes and the neighbour table
read.

The LIGHT rows (a line's footprint shares among the patches, or all to the patch hit; under
`deposit=weights` the reconstruction's weights; written by the lamp end and the relation before
anything is known to be dark) use a support by the same edges that never crosses the border of a
part of a face's entry pieces (`row_neighbours`): a deposit spread beside its hit stays on the part
it hit, so that what the lamp lays never reaches a patch no line can reach (a spread over the whole
surface would make every patch next to a lit one lit, and nothing dark).

The corrections' solves (second order) are given the first solve's dark set (`SolveOptions::dark`):
their sources are numerical and light every unknown they reach.

### The ledger (`FieldLedger`)

Put in `sum S + sum laid_in`; taken out in the cells made
by the builder, by the builder's own losses applied to the cell's input (in-field plus
laid-in, private values): `absorbed`, `cut`, `lost_in_cell`, `unresolved` (the weight a line
still carried when the cell's work budget ended it, a line trapped in glass: `Answer::unresolved`, the
builder's `FieldLosses::unresolved`; a fate of its own, never absorbed, the column's fates being absorbed,
cut, lost, unresolved and what leaves by the out-entries); taken out in the cells that
state no losses (`express`), their input less their output, `taken`; `sink` and
`lost_in_transport` from the table and the hand-over's columns; and `residual`, put in
less all of these, which is the convergence error and the builders' columns' gap
together (`builder_gap` is the latter alone: a builder cell's input less output less its
booked losses). With 6.5 the whole ledger of section 6 closes: emitted = the lamp side's
sink, absorbed, cut, lost + the field's absorbed, taken, sunk, lost.

### The differences of 6.2 on blocks

They are `make_differences(scene, operators, solution)`, once after the solve; `d_pos` and `d_dir`
by global entry, radiances. An out-entry's `D_pos` is 6.2's first difference over its piece's
neighbours (the interface's edge-sharing pieces of the same face, those in one grid cell left out).

An out-entry's `D_dir` is made of the lights of its KEPT columns (the block attribute of 5.1: each
column's light keeps its radiance on its own share of the entry) and one light of the rest: a KEPT
column `j` sends `F[e,j] in_field_j` to `e`, which is the in-entry's radiance
`L_j = in_field_j / nu_j` over the measure `sigma = F[e,j] nu_j`; the rest is the flux `u_e` less
the KEPT fluxes over the measure `max(0, nu_e - sum sigma)` (MIXED blocks, the lamp side's `S`,
private unknowns); `D_dir(e) = (sum sigma_k |L_k - Lbar_e| + sigma_rest |L_rest - Lbar_e|) / nu_e`,
so an entry no KEPT column reaches is one light, 0 exactly.

**The rule for a lossy column.** A column's values are the weight of the lines that land in `e` and
cannot be split into their number and their weight, so the whole value is the measure and a column's
loss is a dark share of `e` (a mirror of weight `k` adds about `2 k (1 - k)` of its radiance to
`D_dir` of an entry of one uniform light; a lossless column nothing); the radiance of a lossy column
would need the KEPT block to carry the geometric share beside the flux.

The builder's few lines can overfill an entry smaller than their spacing: counted, and bounded by
the sampling noise of the entry's own shares.

A KEPT block in the APPLY format has no columns: the cell's product `d_dir` gives its out-entries'
`D_dir`, else they are held as not readable and `D_dir` is their mean radiance (counted). A KEPT
block of a stored format is read by its values.

**An in-entry** takes both through `H`: it is made of the lights of the out-entries handed to it,
each over the share `phi = H[i,o] nu_o / nu_i` of its measure with its own `D`, and of the rest of
its measure (1 less the shares, at least 0: the sink's light and the lamp side's laid light,
radiance `laid / (rest nu_i)`, 0 where nothing is laid), so `D_pos(i) = sum phi D_pos(o)` and
`D_dir(i) = sum phi (D_dir(o) + |L_o - Lbar_i|) + rest |L_rest - Lbar_i|`, `Lbar_i` the in-field
`in_field_i / nu_i`.

Laid light on an entry with no rest of measure is in `Lbar_i` and in no light (counted). The shares
`phi` are those of a convex combination (where they sum above 1 they are divided by their sum), and
an entry of no measure holds no light: its differences are 0 and nothing divides by it.

### Where the specification was silent

Callbacks are serial; `in_field` includes
`laid_in` and `xu` does not; a cell with a
region and neither `express` nor a ray part is refused (a cell with no operator is a
block-less `express`).

## 6.5 The lamp side on unified cells

The lamp end of section 6 on the unified cell (module `backend/lamp`, after
`prepare_operators`), as 6.6 defines it. The mathematics is the formulation's (9.1, (ELIM)):
`b = s_F + F1 H (I - R1 H)^-1 s_R`, the line-carried light carried by lines and entering the field
where a cell's answer writes it in a row. The form is the cell's: the stage reads a source's `emit`, the
ray part's `answer` and `line`, the assembly's entries and numbering, and nothing of what a
cell is made of.

### The lines

The lamp side lays a source's light by its form (6.6): the sources that have a field form (an area
lamp, the sky) enter as the right-hand side on their own exits, no line drawn.

Every cell whose source is carried by rays (a point, a spot, a directional light, which have a ray
form only, and every source in the comparison setting `sources=rays`) and that has `emit` and a
power (`bounds.power`) draws lines carrying LIGHT; the run's total `lines` is shared among the
sources in proportion to their power, and a source's lines are a lattice of `P x P` position cells
by `d x d` direction cells (`P` the least with `P^2 d^2` not below its share, at least one position
cell), `emit(k, of, u, v)` with `of = P^2 d^2` and `k = (position cell) d^2 + (direction cell)`, `u`
and `v` the cells' points jittered by numbers keyed by (run, cell, `k`). The line carries the weight
`emit` gives (the source's power over `of`). Every count is an argument.

A line the source starts on a face of its cell and sends outward (`Line::face >= 0`) leaves the cell
at once; any other start is asked of the cell itself (start INSIDE); a source of the empty space is
a world line.

### A pencil's first segment

The option is `LampCounts::pencil_first`: RASTER by default, LINES and OFF for comparison. The
pencils are those a source declares (`Source::pencils`: the empty space's point lights, SPHERE, the
cube; its spots of outer angle below pi / 2, CONE with the glTF law; its directional lights that are
a delta, PARALLEL, the disc of the scene's sphere) and those given as `LampPencil`.

A directional disc (a pencil with an angular size is declared only where it has one; one that
declares none) is lines, the sky, the environment and every area emitter are the FIELD form by
default (6.6: no line is drawn for them; in the comparison setting `sources=rays` they are lines). A
declaring cell draws the lines of the rest of its source only (`Source::emit_rest` over
`rest_power`); a cell of two parts that draws no pencil draws its ray part alone
(`Source::emit_rays` over `rays_power`), never `emit`, which holds the sky too.

A declared pencil's lattice is the count's: `lines` times its share of the power, a square of `size`
a view (six for a cube; a parallel square holds the disc, pi / 4 of it lit).

**With the option on.** A source whose lines are a PENCIL (7.2: one origin, a point or a spot, or
one direction, a directional light, its lines on a regular lattice) need not have its first segment
walked line by line. With the option on, the cell's own lines are replaced by the pencil's lattice
(one line a lattice point; its power the lattice point's solid angle, or area, times the strength
and the angular law; a parallel lattice point carries the exact area of its cell inside the disc of
the scene's sphere, so the lattice's power is the disc's to rounding, and a point that carries none
is no line; the rule's pilots are coarse lattices of the same pencil made by lines, their error the
resolution; one map by raster is made, of the final lattice, and a cell's lent triangles go only to
the views its region meets), the map of the pencil is made once (by lines: the carrier's walk of
each lattice line; by raster: the lent triangles rasterised, the cells that do not lend answered by
lines and merged), and each line is resumed at the cell its map names, entered through the face the
carrier's own slab rule gives (a line that starts inside that cell enters it at its start, as
`Carrier::first_region` takes it); from there on everything is as without the map (the cell's
answer, its row or its lines, the ray lines across cells, the sequences, the ledger).

A line whose map names nothing, or a cell with no region, goes to the sink; a line that does not
enter the cell its map names (a lattice point where the raster and the lines differ) is walked from
its origin and counted. The map is kept (`LampSide::light_maps`, the frame's product `light_maps`)
for the read's connections.

**The crossings of the first segment** (`PencilMap::crossings`, made with
`make_map(..., crossings)`): the faces a lattice line crosses before its first meeting count on the
entries the walk counts them on (the in-entry of the cell it enters, the out-entry of the cell it
leaves; a cell that carries light, other than the one the map names), with the line's power; by
lines the walk's own record, by raster the fans of the faces' polygons rasterised into the lattice
(the same edge functions and tie rule), the entry the walk's `find` gives at the crossing's face
coordinates. The two agree entry by entry except where a lattice point lies on an edge of a face.

**Where the map is valid.** The map is valid across cells that lend their triangles and pass
unchanged what they do not meet (`PASSES_UNCHANGED`, 5.1): every other cell on a line's way (a
medium, a formula, a cell that lends nothing) is a MEETING AT ITS FACE, met where the line enters
its region (a TURNED hit at that distance, in the raster as in the lines map), and the line is
resumed there as a line, the cell answering it with its pass, its weight and its crossings. The key
of an answer is the line's and the cell's (not the number of cells the line passed), so a line
resumed at its first cell draws the numbers the walk would draw there.

The lines of the other sources keep their number: the shares of `lines` are by the power of every
source whose lines are lines, a pencil's cell included.

A source declares its pencils (`Source::pencils`: the shape, the law, the strength, the scene's
sphere for a parallel one) and draws the lines of the rest of its source with `emit_rest`; pencils
given to the lamp end (`LampPencil`) cover their cell's whole source.

### A line is LINE-CARRIED until a cell's answer writes it in a row

The carrier takes it from cell
to cell by the cells' answers: a PASS (free or turning: a mirror, a pane) goes on into the
next cell with the answer's weight, a weight lost on the way booked absorbed; an EVENT's ray
lines (`i < n`; start LEAVE, the handle, the draw's `origin`) go on as lines,
inside the cell and through its faces into the next cells. A line that leaves every region
goes to the sink. EMIT and ENDED absorb.

### It enters the field where a cell's answer writes it in a row

In the cell `c` of that event:
- where the cell writes a row, the row (the cell's weights on its out-entries and private
  unknowns, mapped to the assembly's numbering) is added to `S`, and the line of the cell's row
  (`i = n`) is not followed: the row stands for it;
- where it writes none, the line of the cell's row is followed inside `c` by `c`'s own answers
  (every line of that walk is field-carried and stays in `c`): a PASS adds its weight to `S` at the
  out-entry (`EntryLocator` on the answer's face, point and direction) by which it leaves
  `c`; another EVENT of the walk is the same again (its row, its lines); EMIT and ENDED
  absorb;
- a line-carried line that enters a cell with no ray part (or a cell that gives the field
  part only, whose ray part is the framework's table) lands in the in-entry that holds its
  point and direction and is added to `laid_in` (the solve applies that cell's field part
  to it); a line held by no piece is booked `lost`.
Nothing else is binned on leaving a cell. `S` is zero on in-entries; `laid_in` is zero except
on in-entries.

### Where a source's light enters the solve

`source_carriers` says, for each cell, by which form its source's light enters, and
`LampSide::carriers` returns it (the read is given it).
- *NONE.* No source.
- *FIELD.* The source has a field form (ability `SOURCE_FIELD`, `source.field` not empty, or
  `source.sky`): its OUT and private vectors are added to `S`, its IN vectors to `laid_in`, and its
  lines are not drawn: the default for every source that has a field form, an area lamp and the sky,
  whether or not it also has a ray form (its cell may ask for RAYS, `Declaration::source`, 5.1; the
  one finite source that the frame stage launches by its lines is carried by RAYS, 6.6).
- *RAYS.* The source has only a ray form (`emit` or `toward`: a point, a spot, a directional light,
  the medium of a region that emits, with the lamps in its cell), or the cell asks for it, or the
  comparison setting forces it (`LampCounts::field_sources` 2, the programs' `sources=rays`: every
  source that has a ray form, the emitter points with their refinement, the hemisphere pencils and
  the sky's lattice drawn by the lamp end; 1 forces FIELD for every source that has a field form):
  the lamp side draws the lines of `emit` and the pencils.
- *BOTH.* The two forms are two PARTS of the cell's light (the sky beside a sun in the empty space,
  `Declaration::source` PARTS): the field part is laid as `S` and the ray part is lines and pencils.

What holds in every case is that every light of a source enters the solve exactly once, as field on
the exits where it emits or as its rows by lines (the two shares of one exit add to the whole, 6.6),
so no light is counted twice.

A point, a spot and a directional light are regular pencils, one raster each: direct light goes by
the pencils' maps (exact shadows by point, no random line), and only at its first reflection does a
cell split it into the field; random lines are for what cannot be declared.

### The sequences (`LampSide::sequences`, made with `S`)

The line-carried light that took at
least one ray line of an event or one PASS that turned it (the line is a RAY of the
sequences) before it entered the field. By SEQUENCE: the source's cell and then, in order,
the cells in which the line took a ray line or a turning pass (a cell appears once for every
time); a sequence longer than `sequence_length` is the one sequence `{-1}`, `longer`. By
LANDING: the global in-entry by which the line entered the cell whose answer wrote it in a row
(or the cell with no ray part it was laid in; -1 for a line that started inside that cell). A
landing is `(sequence, in-entry, power)`, the power a channel each: a row's sum, the weight of the
line of the cell's row, the weight laid on the in-entry. `landed` is the power of all
line-carried lines that entered the field, by rays or not. The sequences are the connectivity of the light
that lines carry: which entries receive line-carried light, from which source, through which
cells; they depend on the operators and their placement, not on the solved light. The
landings are sorted by sequence and in-entry, and are the same for any number of threads.

### The lines of an event

An event that leaves several lines (the two ray lines of a smooth dielectric, a ray line beside a
line of the cell's row that no row stands for) makes a tree of a line. Between interfaces that each
reflect a part and pass a part, with nothing between them that mixes the light (two glass bodies
touching in a plane, a glass body on a mirror: three or more such interfaces in a row), the branches
above the weight cut are as many as the orders in which the reflections can be taken: their number
is bounded only by `1 / walk_cut_weight` a depth, and they carry almost nothing.

**The rule.** A line goes on by ALL the lines of its events only along its heaviest chain. At an
event that leaves several lines the heaviest (by the largest channel, the first of equals) goes on
as the line itself with its own weight, and each other one goes on, with its own weight, as a line
that at each of ITS events takes ONE line, drawn in proportion to the lines' weights (one keyed
number an event) and carrying their sum.

**The energy.** The weight the undrawn lines would have carried is returned to the one drawn;
nothing is cut and nothing is absorbed for it, the mean of everything the lines book (`S`,
`laid_in`, the relation's rows, the ledger's lines) is the tree's, and no light is created (where
the lines of an event differ in colour a channel of the drawn line may stand above its own share;
the mean of each channel is exact); the ledger closes to rounding as before, and counts the events
with a draw (`drawn`).

The first line off the heaviest chain keeps its exact weight (a pane's reflection, the refraction of
a grazing line): only the second order of a line's branches is drawn. A line's answers are then its
heaviest chain's length times a drawn line's walk, not the number of its branches.

### The cut

A line is cut when its largest channel is at most `walk_cut_weight` of the weight it
was emitted with (a scene in other units cuts at the same relative weight), and after
`max_events` events along a chain and `max_steps` answers; the weight is booked `cut`.

### The ledger

To rounding: emitted = sink + absorbed + cut + unresolved + lost + `S`'s power + `laid_in`'s power
(`unresolved`: the weight of lines a cell ended by a work budget, a line trapped in glass; the
relation's ledger has the same column), with `S`'s power apart by how it got there: field forms,
rows, and exits (the weight of a field-carried line at the out-entry it left its cell by, for a line
of the cell's row that the cell wrote no row for). An event's removed weight is its weight less its
row less the lines it goes on with.

### Determinism and threads

The lines are cut into blocks of 256 lines in the order of the
sources; each block is summed in its own order and the blocks are added in theirs: the
result (S, laid_in, the ledger and the sequences) is the same for any number of threads, to
the bit.

### The truth by particles

They are `particle_tally` of the module `backend/lamp`, section 8 on unified cells. Light particles
from the same sources (random positions and directions, numbers keyed by run, batch, cell and
particle; a source with a ray form has them, whatever carrier the lamp side gives its light, and one
with a field form only has none) are followed by the WHOLE ray form, the line of the cell's row
included, to the cut: the rays-only walk carrying light.

A particle takes ONE line of every event, drawn among all the event's lines in proportion to their
weights and carrying their sum (the mean is every line of every event followed; a particle's answers
are its chain's length, where the tree of a body of glass in a closed room had hundreds of branches
a particle). The particles are counted where they cross faces, by global entry, in the flux they
carry across it.

`before` (the particle is still line-carried: it has taken no line of a cell's row, only passes and
ray lines, across cells), `after` (it has taken one), and by out-entry `first_exit`, the first exit
of each particle from the cell of its first line of a cell's row, which is what `S` stands for.

The batches are independent (each carries the sources' whole power) and give the mean and its
standard error from their spread, for every entry and for any list of blocks of entries (summed per
batch, so a block's error is the sum's). A batch is followed by one thread, so the result does not
depend on their number.

This is the independent truth of `S` here and of the solved `u` and `xu` (`after` at the out-entries
and in-entries of the field). The lamp side's scatter is part of what is compared: `S` is a lattice,
so a comparison adds its measured scatter to the tally's error (two lamp sides with other streams),
and an entry that few lines reach has the scatter of a count of lines; the items held to the tally
are those that S says the particles reach often enough (the tally's own value would favour the
entries whose noise went up).

### Where the specification was silent

The line's key and the numbers an event's line
draws are keyed by the run's stream and the line's own key; a lattice's jitter by the
source's cell number, not its content. A turning pass is counted as a ray line of the
channels (a plane mirror is a PASS, not an event); a cell that gives the field part only is
a cell with no ray part for the lamp side (its table ray part is the field's, not a ray
line), while the tally follows that table's rays.

## 6.6 The two carriers: lines and the field (TWO), and the elimination of the lines (ELIM)

Formulation 9.1 states the system. The light on the faces is carried by lines `u_R` and by the field
`u_F`; each cell gives two splits of its own operator into non-negative parts, one for light that arrives
as lines and one for light that arrives as field, and a split of its source:

    u_R = R1 H u_R + R2 H u_F + s_R,        u_F = F1 H u_R + F2 H u_F + s_F          (TWO)

Any splits are exact, and the framework holds no event and no kind of event.

A LAMP IS A LIGHTING CELL THAT EMITS, with no rule of its own, and the sources enter the solve in
the form they have.

**A lamp of some extent and the sky** (an area lamp, a surface or volume emitter: its face bins emit
field; the object beyond the sink: the radiance a line that leaves the scene finds) have a FIELD
form, and it is their light: the right-hand side `b` on the exits where they emit, laid once by the
lamp side as `S` (an emitter's vectors on its own out-entries; the sky, in the one place `lay_sky`
in `lamp_side.cpp`, as `L(q) nu(i) sink(rev(i))` on the in-entry `i` of every exposed part, from the
assembly's table, with `L(q)` the sky's mean over the direction square).

The lamp side lays NOTHING else for them in the default: no emitter point, no pilot refinement of a
count, no hemisphere pencil, no lattice of the sky's parallel pencils, no doubling of a lattice by
its boundary share.

**A source narrower than a direction square** (a point light, a spot, a directional light, a sun)
has a RAY form only and is ONE pencil, one raster (7.2), whose lattice has the rule's count `N`
times the source's share of the power (6.6, the count follows the scene); nothing lower-bounds it.

**A cell whose two forms are two parts of its light** (the sky beside a sun in the empty space:
`Declaration::source` PARTS) has both carriers, each its own light: the field part is laid as `S`,
the ray part is lines and pencils, and the cell's ray form (`toward_rays`) is the narrow sources
alone.

Every exit is field and rays at once, like every exit (5.2): the ray share of a source's exit is the
relation's.

**No light is counted twice** because each light has exactly ONE entry into the solve: its field
form or its ray form (a source with both forms is carried by the field form, the cell may ask for
its rays, and a cell of two parts says which light is which); the read looks up the maps of the
pencils of a field-carried source for the direct term at a pixel's event and never counts it again
(the lamp's emission term is the read's and the solved field's is the arrival, 7.1).

A source with no field form (a point, a spot, a directional light) keeps its lines. The read holds
the sources' light in the field from their emission: the arrival of a source at an event that is
read from the field is the field's, and an event the weight is pushed through takes the sources'
emission term itself (7.1 item 3).

**The pencils of the field form** (an area lamp's bin: one pencil at the centroid of each emitting
piece, the lamp's own bins being the unit; the sky's lattice of parallel pencils,
`SourcePencil::in_field`) are the READ's and live on its side: a stage of its own
(`read_maps_stage`, product `light_maps`) makes their maps once by raster, and joins them with the
lamp end's own maps (product `lamp_maps`) in the order of each cell's pencils.

**The comparison setting** (`sources=rays`, `LampCounts::field_sources` = SOURCES_RAYS, the
frontends' `sources_as_rays`, `EmitterPointCounts::pilot`) moves every source to its pencils and
lines: emitter points refined by their pilot, hemisphere pencils with the lattice's lower bound from
the pieces' size and its doubling by the boundary share, the sky's lattice drawn by the lamp end; it
is for comparison, never the default (the one finite source of a frame that is launched by its
lines, below, takes the comparison setting's carrier for that cell only).

Eliminating the lines gives the solve's equation, `u_F = A u_F + b`.

    A = (F2 + F1 H (I - R1 H)^-1 R2) H,        b = s_F + F1 H (I - R1 H)^-1 s_R          (ELIM)

`(I - R1 H)^-1` is light that stays a line through any number of cells; `F1` is where a cell writes
it in a row, that is, into the field; `R2` is field light that a cell sends on as lines. The default
and the baseline are the two ends of 5.2 (formulation 9.1): with `share=field` a cell's `R1` is the
lines its answer does not write in a row (passes and ray lines, the lines `i < n` of the contract)
and its `F1` the line of its row (the line `i = n` of the contract: the line of the cell's row); the
cell's `R2` is the lines its builder walks from a field in-entry that its answer does not write in a
row (6.7); with `share=rays` every part is `R`.

### Light is LINE-CARRIED until a cell's answer writes it in a row, FIELD-CARRIED after

From the
source through the cells the light goes by lines (the ray parts, the hand-over the identity on
lines), through every pass and every ray line of every cell, whatever cells they are. Where a
cell's answer writes it in a row (the line of the cell's row: its row's weights at the cell's
out-entries, else that line followed by the cell's own walk and its weight laid at the out-entry by
which it leaves) it is field, carried by `u` from there on. Nothing in the text decides by a kind of
event: the split is the cell's answer.

### The lamp end makes `b` (once, before the loop)

Every source line is followed while it is line-carried. At an event its ray lines go on as lines,
inside the cell and through its faces into the next cells.

The line of the cell's row is where the light enters the field, in that event's cell `c`: by the
event's row where the cell writes one (the row's weights at `c`'s out-entries), else that line is
followed by `c`'s own walk and its weight laid at the out-entry by which it leaves `c`. A
line-carried line that enters a cell with no ray part is laid on the in-entry it enters by
(`laid_in`: such a cell cannot carry a line; the light becomes field there and nowhere else).
Nothing else is binned on leaving a cell.

**Every light of a source enters the solve exactly once** (as field on the exits where it emits, or
as its rows by lines: the two shares of one exit add to the whole, and the lamp is the solve's
initial value `b`; no light is counted twice).
- *FIELD.* The field form, the right-hand side `b` on the source's own exits, no line drawn: the
  default for every source that has a field form, an area lamp and the sky, whether or not it also
  has a ray form, except the one finite source launched by its lines (below).
- *RAYS.* Its lines and pencils (the read connects to them or looks their maps up): the default for
  a source that has only a ray form (a point, a spot, a directional light), whatever a cell asks for
  it, and the comparison setting `sources=rays` for every source.
- *BOTH.* The two parts of a cell's light, each its own.

The lamp end returns the form of every cell's source with its products (`carriers`), and every later
stage is given it and never derives it.

#### The count of the lamp end's lines follows the scene

With `LampCounts::lines` 0 the count is the rule's (`lines_a_entry`): each effectively lit out-entry
receives as many lamp lines that stay in the scene as a builder column has lines
(`declared_lines_a_entry`: the mean over the in-entries of the lines a column was made with, the
builder's count or the cell's own), `N = N_col E_eff / f_S`, with `E_eff = (sum S)^2 / sum S^2` the
effective number of out-entries the lamp's first laying lands on and `f_S` the share of the emitted
power in `S` (the lamp end's own ledger; what went to the sink is already outside it, so the lines
that land in `S` are `n f_S`).

They are measured by a pilot, a lamp end of its own of doubling size until it has at least
`pilot_fraction` (1/16) of the `N` it gives; `sum S^2` of `n` lines holds their own weights'
diagonal, which is taken out (`1 / E_eff = sum S^2 / (sum S)^2 - 1 / (n f_S)`), and a pilot that
cannot resolve the entries (`E_eff` not below the unknowns) is doubled.

The pilot that has `N` lines is the result; otherwise the lamp end of `N` lines is made and the
pilots' lines are not kept: they are counted in the lamp end's lines, segments and draws
(`pilot_lines`).

An explicit count (`lines` > 0) holds as given.

#### One finite source launched by its lines

**Why.** Laid as `b`, a source's field form puts its light on its own exits as averages over each
entry, and the cells reached next send it on from those averages. A cell that sends part of what
arrives as lines at its first event (a mirror, glass: its part states a positive `first_rays` for
the entry) sends it by a rule of the position and the direction of arrival together, and an average
has lost what they had together: the light that goes on from there is the average's, not the lamp's.
The lines of `emit` draw the position and the direction together and follow them into those cells,
so for ONE source the lamp end launches the lines instead.

**When.** The frame stage chooses it (`LampCounts:: area_first_flight`, set by the programs that
read a frame; `lamp_side` itself never chooses) when all of these hold.
- The lamp end's count is the rule's (`lines` 0, no pencil given, `direction_side` above 0, the
  carrier as declared).
- The frame has exactly one cell with a source.
- That source has `emit`, `toward` over the whole source (`toward_complete`) and a field form
  (`SOURCE_FIELD`, `ANALYTIC_SOURCE`), is not a sky, and the cell states no preference
  (`Declaration::source` NO_PREFERENCE).
- The assembly's tables from out-entries to in-entries (the empty space's `G` and the hand-over
  across shared parts) hold a positive weight from an out-entry of that cell to an in-entry whose
  part states a positive `first_rays` (one scan over the two tables, which stops at the first such
  link; it says where the lines are worth their cost, not that the light is visible there).

The programs leave it off when the light has to stay a right-hand side: the paths kept for the
direct read, the comparison setting, a hand-written arrangement, the lines kind, an explicit share.

**The light enters once.** The lamp end then runs this cell with the carrier RAYS
(`LampCounts::field_sources` SOURCES_RAYS: the field form is not laid, no `S`, `laid_in` or
`first_exit` term from it) and with `PencilFirst::OFF` (the lamp end draws no pencil's lattice; the
read maps stage makes the maps of the lamp's pencils for the read as for any field-carried source),
and `carriers` returns RAYS for it, so the stages after it take the tags as returned. The read does
not look at the form and is not changed.

**The count** is `N = p^2 d^2`: `d = lampd` strata of direction on each side,
`p = max(1, min(d, floor(sqrt(E) / d)))` strata of position on each side of the unit square that
`emit` maps onto the source, `E` the number of entries of the assembly: the largest balanced lattice
with at most as many lines as entries, and no more than `d^4`.

The lines of one cell are drawn by `Source::emit(k, N, u, v)`, one line in each stratum, so the
ledger closes as for any lines. This is a budget by the size of the scene, a count the stage can
recompute, not a law and not a bound on the error. The lamp end's cost note says when it was used.

### The loop

`u = F H u + S`, a cell's whole field part (KEPT and MIXED blocks) on its
in-field, except in the cells whose field light goes by lines through them (6.7). The part of
`M_RF` that is not smooth (a focusing body, an edge) stays in the bins of the field part for now;
its size is measured after this change (6.2's `D_dir` on out-entries, the field against the
particles) before anything is built for it.

### The sequences (a product of the lamp end, made with `b`)

For the line-carried light that took
at least one ray line before a cell's row wrote it, by landing (the cell of the row and the
in-entry the line entered that cell by) and by SEQUENCE (the source's cell and the ordered cells
whose ray lines the line took, cut at a stated length): the power that landed. It is the
connectivity of the light that lines must carry: which entries receive it, from which source,
through which cells. It depends on the operators and their placement, not on the solved light.

### The read (7.1)

The field holds the light a cell's answer wrote in a row. A reader's line that
reads the field at a face has taken the field-carried light arriving along it; the line-carried
light arriving along it is not in the field, so the line GOES ON as a line: through passes and
the ray lines of the events it meets, taking nothing from a cell's row (that light is field: it
has been read), and counting the emission of a source it meets after at least one ray line. A
source met with no ray line before it is the connection's (taken at the reader's event, as
before): the two stay exclusive. A line the rule does not let read goes on as before. Where the
sequences say that no line-carried light lands on the in-entry, the continuing line may be left
out: a short cut, on by an option, held against the general path.

### The truth by particles (8)

`before` is the crossings of particles that have taken no row line, `after` those of particles that
have. The tally's walk is the cells' ray form and does not change with the setting.

Its LABEL does, by the same `ray_share`: at an exit after a row line `(1 - r)` of the particle is
FIELD and `r` RAY (the part of the particle that is still the lamp's is `first_exit`, what `S`
stands for), and at an exit with none it is RAY where the cell's field light goes by lines.

`total` is every crossing (before + after) with no label: the solve's total of a face is its field
(`u` on an out-entry, the in-field on an in-entry) plus the lamp end's rays' crossings plus the
relation's crossings applied to the in-field, and that row is what the mechanism is judged by.

#### The truth of the four blocks

The four blocks of the definition have a truth that draws no label: a particle of the walk carries
two weights (w_F, the light that is field, and w_R, the lamp's own rays) and at every visit of a
cell, with beta the visit's throughput (the exit's weight over the weight it entered with) and r_F,
r_R the model's share of lines for light that entered as field and as rays (the cell's share after a
field-law event, the lamp end's share for the lamp's rays; whole or none where no event splits),
books FF = beta (1 - r_F) w_F, FR = beta r_F w_F, RF = beta (1 - r_R) w_R and RR = beta r_R w_R, the
entering pair kept until the exit, and goes on with w_F' = FF + RF and w_R' = RR.

The light that came out of a visit as lines from field (FR) goes on as a third weight whose shares
the model gives no key for: it is booked as a total only, never split.

The four by cell and by out-face, with the standard error of independent batches and their sum
against the unlabelled truth, are printed by `solve_truth` (`fourblocks`); the model's numbers of
the cell stand beside them where the solve keeps them (the solved field out, the relation's lines,
the lamp end's crossings).

### The ray share in the lamp end and the relation

(5.2; the settings ALL_FIELD, ALL_RAYS, NEEDED, the receiver's spread `Operators::spread` is what
the rule is given besides the beam; it holds the receivers' hand-on term, which IS added, with the
factor of 5.2 (0 by default, the bound 1 and the point reader on request, `handon=`)): a line that
leaves a cell after a field-law event is stopped there and recorded; a stage shares all its records
by `ray_share` (the beam: one source's lines of the stage for the lamp end, one origin cell's lines
of the stage for the relation), lays `(1 - r) w` on the out-entry (`S`, or G's row of the line's
in-entry) and carries `r w` on, which makes the next stage's records. Each stage is ordered (records
in the lines' order), so the result is the same for any number of threads. The lines count the
entries they cross as rays (the lamp end's `crossings` by entry, the relation's `cross_*` by
in-entry).

### The four blocks of a cell, and where each is made

The definition's operator takes field and rays
in and gives field and rays out; every exit is both at once. None of the four is optional, and a kind
that lacks one says so in its declaration (the run's `blocks` line prints the flux through each, so a
block that is zero is seen at once):

| block | a cell the framework builds by lines | a cell that expresses its own operator (the formula kind) |
| --- | --- | --- |
| field in, field out | the builder's MIXED block, the field share `(1 - r)` of every exit | its tables: IN to PRIVATE, PRIVATE to PRIVATE, and PRIVATE to OUT times `(1 - r_o)` |
| field in, rays out | the ray share `r` of every exit after a field-law event, carried on by the relation `G` | the leaving lines of its private unknowns (`RayPart::leaving`), the share `r_o` of each exit carried on by the relation's rows of private unknowns (6.7) |
| rays in, field out | the lamp end's and the relation's lines laid at their exits, `(1 - r)` | the row its answer writes at an event, times `(1 - e)` |
| rays in, rays out | passes and ray lines; the ray share `r` of an exit after a field-law event | passes and ray lines; the share `e` of an event's field-law line, which goes on as a never-mixed line |

`e` is the lamp end's `event_share` (`LampCounts::event_share`, with `event_depth` the number of such
events one line may go on through; key `eshare`, `edepth`): at an event whose field law a row stands
for, the row is written times `(1 - e)` and the event's field-law line is drawn and sent on with the
weight times `e`; it enters the field at its next event with a row. The two shares never count a light
twice: what `e` sends on is not in the row, and what the row holds leaves by the tables and by `r_o`.

### The share of an event with a row, by need (rays in, rays and field out)

An event with a row is field and rays at once by the same function as an exit.

`e = ray_share(setting, true, bundle, spread)` (NEEDED: the smallest share at which the field
share's bias is down to the lines' noise; ALL_FIELD 0; ALL_RAYS 1). The bundle is the arriving light
on the patch's bin: the lines that land in one entry piece of the cell on a face's surface, from one
source cell (the lamp end) or one origin in-entry (the relation), their landing weights over the
piece's sub-cells and pooled grid (`BeamStat`, as for an exit's beam), and the spread is the mean
over the piece's out-entries of the receivers' spread; the pilot pass (`make_event_shares`) gives
`e` by cell and piece before the pass that carries the shares.

A narrow bundle (a beam narrower than the piece) has `e` near 1 and goes on as the line it is; a
bundle that covers the piece has `e = 0` and the row takes all.

**The programs that read a frame force the share to 0** (`eshare`, default 0: the row takes all), as
the partition of Flight needs; the pilots below run where no share is forced
(`LampCounts::event_share` below 0, the default of the library and of `render_unified`). A share given
by `eshare=F` is a forced constant, for comparison only. `edepth` bounds the chain.

#### The statistic of an event's bundle

It is by POSITION and BY CHANNEL: each real event is counted ONCE (its weight `w` into the sum,
`w^2` into the square; `PositionCount`), in the position quarter of its point, so
`n_eff = (sum w)^2 / sum w^2` is that of the events, and the degrees of freedom are those of the
position classes (`position_stat`; the pooled grid is the finer version of the same estimate, the
larger of the two is used, not their sum).

**The direction quarters** are used only where the event's response depends on its arriving
direction (`EventRecord::directional`, a glossy lobe or a side of squares), and then the event is in
ONE joint (position, direction) class, once; the follower cannot tell such an event from a uniform
side by the row it receives (the rows of both are weights on the unknowns of a private set with
`group` 1, and carry no arriving-direction square), so the flag is never set: a KNOWN LIMIT, events
on sides of squares are recorded by position only.

An exit's beam (`stage_shares`) has the same rule by channel: the statistic of each of the three
channels, the share the largest. The share is made per bundle and per CHANNEL (the largest of the
three), then the largest over the bundles of a piece: a red light on one half of a piece and a green
on the other with equal totals is even in the channels' mean and a jump in each.

**What one share a piece cannot express.** The share is one number, every line of the piece scaled
alike, so the field keeps (1 - e) of the arrival in the proportion of the arrival; the largest part
of the arrival that is uniform over the piece (`a = min x_s / e_s`) needs a share by sub-cell,
`1 - a e_s / x_s` (two equal sub-cells with arrival (0.75, 0.25): the uniform part is (0.25, 0.25),
the lines (0.5, 0); a share 0.5 on every line leaves a field (0.375, 0.125), still uneven). A
constant share is a bound paid in lines, never the exact split.

#### The pilots

The lamp end's pilot of these shares is thinned BY BUNDLE, not by block: it follows a regular
sub-lattice of each bundle's own lines (a pencil's lattice every second point along both sides, a
source's ordinary lines every fourth, a bundle of fewer than four lines whole), so every bundle has
a line in it, and the bundles with no record are counted and printed in the lamp end's note
(expected 0).

It has `event_depth` rounds, each following with the table of the one before, since an event reached
through an earlier event's field-law line is a bundle of its own (the record's bundle number carries
the depth, `EVENT_BUNDLE_PER_DEPTH`); depth 1 is one round. The relation's pilot is a whole pass (no
thinning) and has one round.

**The row gives back exactly what the field-law line carries on.** `give_back` returns the weight
taken out of `S`, the line carries that weight, and where the line is not drawn the weight is put
back (`LampLedger::event_given`, `event_restored`: counted, so that a leak shows in the ledger).

### The correction's solves

A corrected solve starts from the solution it corrects (`SolveOptions::initial`) and has the first
solve's structurally dark unknowns except those the correction itself lays light on; the sum of what
the corrections lay over the targets is printed in the stage's note.

It is zero where the table's first moments of all the targets of a column add to zero; the moments
of the sink, of the lost share and of the lines the landing rule continues are laid nowhere, so
where a column has those the sum is minus their part, booked in the ledger as `correction` (light
the correction made or took).

## 6.7 The field light that a cell sends on as lines: the entry relation G

The elimination (ELIM, 6.6) has the second term of `A`, `F1 H (I - R1 H)^-1 R2 H`: field light that
enters a cell and that the cell sends on as lines (`R2`: a pass, a mirror's reflection, refracted
light, a narrow lobe: what the cell's answer does not write in a row). That light goes on by lines,
across cells, through every pass and ray line (`(I - R1 H)^-1`), until a cell's answer writes it in
a row, and it enters the field again at its first exit from that cell (`F1`), as 6.6 gives the lamp's
line-carried light. The default is the **entry relation** `G` (`backend/solve/relation.hpp`) for every
cell with a region and a ray part (5.1; the frame's `KEPT_CELLS`): `G` is the realisation of the second
term. The other realisation, the cell's own KEPT block (that light binned in its bins at its own
exit), is the cell's own split `R2 = 0` and holds for a cell with no ray part:

    G[global unknown <- global in-entry] : of the flux that enters by that in-entry (uniform in
    its bin, the builder's measure), the share that leaves the entry's cell as lines and is first
    written in a row by a cell onto that unknown (anywhere in the scene);

the target is ANY unknown of the field (formulation 9.1: a cell's answer writes its row on the
field's unknowns): that out-entry or that private unknown, as the lamp end's right-hand side takes
such rows. In the coarse level a value that lands on a private unknown is summed into the row of its
private set, like the blocks that end on a private set.

with, by in-entry, `kept` (the share that leaves its cell as lines) and `lost` (of that, what never
lands: absorbed on the way, sent to the sink, cut): `kept` is the row's sum plus `lost`. `G` is made
once before the loop (the frame's stage `kept relation`, by the lamp side's lines) and applied in the loop in place of the chosen cells' KEPT blocks:

    u_out = (MIXED blocks and private blocks) x + G x_in + S ,        x = H u .

The light G lands on a private unknown of the solved field is in the private solution and in no
vector a cell's callback takes besides `RELATION_LANDED`: the frame gives it to the callbacks that
declare it (the flux landed on each private unknown, G applied to the solved `xu`). A kind whose
private unknowns are its patches' leaving light (5.5) takes it into the FIELD-carried arrival of the
patch (the light of the field's own operator that arrives by lines: 9.3; the line's row is written
after the response, so the arrival is that flux's INCIDENT twin, recorded where the relation lands
it, over the patch's measure: nothing is divided by the albedo).

### Which cells

A vector by cell: every cell with a region and a ray part (the lines of a cell
are its own split). The empty space is outside the relation because it declares `R2 = 0` (its
passage is its table: the field that crosses the empty space stays field); a cell with no ray part
has no lines to carry, its blocks stay in the bins.

### The loop and the coarse level

The round is `u' = T u + b` with `T = F X`, `F` holding the cells' other blocks and `G`; the coarse
level is made from the same `T`: the rows of the skipped blocks are left out of `R F`, and the rows
of `G` are summed into the coarse unknowns of their targets (an out-entry's block, a private
unknown's set) like any row, so the plain and the two-level iteration solve one equation. The
storage modes act on the blocks that stay (the MIXED ones). A cell with private unknowns or
callbacks is as before.

### The ledger

Of the light a chosen cell's in-entries sent on as lines (`kept x`), what `G` did
not land (`lost x`) is its own line, `lost_by_lines`; with it the ledger closes. A cell's own
`taken` is its input less its output less what left by lines.

### The differences (6.2)

A chosen cell's KEPT blocks are no lights of its out-entries; what `G`
lands on an out-entry was written in a row by that entry's cell, so it is field light, one
light over the rest of the entry's measure, already in `u_e`. An out-entry of a cell all of whose
KEPT blocks are replaced is one light, `D_dir` 0; the in-entries follow.

### The realisation

`G` is the lamp side's `exit_relation` (one walk, 5.2): the builder's exits of an in-entry's lines,
each split by `ray_share`, their ray parts carried on through every cell by the channels and split
again at each exit after a row line (6.6, the stages), the field parts landing in the in-entry's
row; the lines of an event as 6.5 takes them, the builder's cut (`builder_cut_weight` of the line's
start). A chosen cell the builder did not make (`express` with a ray part) has its in-entries' lines
walked through it first (its own row lines are its field part). The frame makes it from
the builder's `max_events`, 64 times that for the segments of a walk and the builder's stream plus
2000 (the express cells' lines). The light that leaves a chosen cell as lines is not field at that
cell's out-entries: `u` there does not hold it, and the cells where it re-enters carry it as their
own response; the cells' absorption (`taken`) is less by what the lines book as `lost_by_lines`: the
ledger moves light between the two lines and closes. A chosen builder cell is booked by its own sum
in `taken`; the difference from the builder's own losses is `builder_gap` (the noise between two
estimates).

### Two passes, one first split

With the share by need (`ShareSetting::NEEDED`) the relation is made by two passes over the same
lines: the survey, which records the events with a row that the shares are made from, and the
assembly, which makes the matrix with those shares.

For a column of an in-entry of an express cell that has an explicit `D` and `first_rays`, both
passes follow the same lines (the same strata, keys and local response), and what comes out of the
cell by the first split does not depend on the shares: the lines' first exits (`HomeExit`), the
packets of the first split of the response and the weight that left unmixed. The survey keeps them
and the assembly takes them instead of following the lines again; what happens after the split (the
downstream hits, with their shares) is made again by the assembly, so each of the two passes keeps
its own events.

The keeping is bounded (64 MiB of records for one call of the relation, nothing kept across calls,
scenes or sample families): a column the survey could not keep is followed again by the same keyed
lines, so what is kept changes the work and never a number, and which columns were kept can differ
with the order of the threads without the result differing.

A column whose `D` is empty and whose `first_rays` is zero in every channel sends no line in either
pass: the cell's own response holds everything it does not pass on, no continuation can start from
it, and its home exits would resume with weight 0, so its lines write no row and no event record
(that a pilot of the survey hit no target is not a reason to leave a column out; this is).

The survey makes no second matrix: it returns its counts, and the relation's `made` (lines,
segments, answers, dispatches) is the sum of the two passes; the physical ledger is the assembly's
alone.

### The incident light of a row (`Receiver::add_incident`)

A row's weight is AFTER the response (the event's weight times what the cell does with the light); a
cell whose arrival is a state of its own (the formula kind's patch sides: the light that came in
before the albedo) needs the light that ARRIVED at the unknown.

For a line carrying LIGHT the cell writes it beside the weight: `add_incident(unknown, incident)`.
The lamp side's receiver (`Follower::Rows`) holds it in a vector parallel to the right-hand side
(`LampSide::incident`, product `lamp_incident`: the follower's buffer is S, laid_in, the crossings
and the incident, each by unknown), and the event's share takes it back exactly as it takes the row
back (`give_back`, `restore`: the share `r` that goes on as the field-law line carries its part of
the incident with it).

The relation's landing on a PRIVATE unknown has its incident twin the same way
(`EntryRelation::inc_*`, a second value beside the landing row, made by the same lines: `take_row`'s
third output), applied with the same solution as the landing (`apply_relation_incident`).

Both reach the cells' callback after the solve beside the right-hand side and `RELATION_LANDED`
(`CallbackTakes::INCIDENT`, `RELATION_INCIDENT`; `CellVectors::incident`, `relation_incident`), and
NEITHER holds the correction's source: the incident of the lamp's lines is only what lines brought,
and the field's arrival already has the correction (holding it in both would count it twice).

### The exit of a private unknown, field and rays at once (the relation's H, the scaled exits)

A cell whose operator is expressed on private unknowns (the formula kind: a patch side's leaving
light) has no line of its own to share at an exit, and its private light leaves by the blocks
private -> out-entry alone: field out only.

The definition's exit is both.

**The lines.** A cell that gives `RayPart::leaving` (the i-th of n lines of one private unknown, of
the measure its tables were made with, weights summing to what one unit of the unknown sends out)
has, for every private unknown `l` of a chosen cell, `n = l_p^2 l_d^2` leaving lines asked of their
own cell as LEAVE lines in the relation's stage (the same follower, channels and cuts as G): an
event in the cell is dropped (the table's private -> private part stands for it), a pass through
out-entry `o` carries the share `r_o` of its weight on as a line through the cells until its first
event with a row, where that cell's row writes it on its unknowns.

**What they give.** `H[global unknown <- global private unknown]`, in the SAME relation as `G` (its
source index runs over all unknowns; `kept`, `lost` and the crossings are by unknown), and
`(1 - r_o)` of the exit stays the field's: the chosen cell's private -> out values are applied times
`(1 - r_o)` (`EntryRelation::exit_scale`, by global out-entry, the one place of the factor:
`apply_blocks`, `apply_from_cell`, the coarse level and the dark pass read it; nothing keeps a
scaled copy).

Per unit of `z_l`: `sum_o (1 - r_o) tau[o, l] + (the column of H + its lost) = ` the exit share of
the column, to the lines' quadrature.

**The share** `r_o` is `ray_share` of the beam (the leaving lines of the cell that pass `o`, by one
pilot pass of the same lines, their `BeamStat` over the entry's grid) and the receiver's spread, as
for a builder's exit; `share=field` gives H empty and the blocks unscaled, `share=rays` gives
`r_o = 1`.

**The loop** is `out = (blocks, private -> out scaled) x + G x_in + H z + S`. The solution holds the
flux through the four blocks of the definition (`FieldSolution::block_ff`: field in -> field out,
`block_fr`: field in -> rays out, the kept share of G and H at the solved flux, `block_rf`: rays in
-> field, the lamp end's `S` and what the relation landed, `block_rr`: rays in -> rays out, the
crossings of the relation and of the lamp end's lines) and the loop's cost note prints them in one
line.

## 6.8 The channels: the stored cell-to-cell step of a line

A line that leaves a cell through a face meets the next cell by geometry alone: where it goes
does not depend on the light it carries. A **channel** is that step STORED. For every **bundle**
(one out position piece of a face times one direction square: an out-entry of the assembly) it
is the list of the (cell, face) the lines of the bundle can enter next:
- through a shared part the list is the twin face (one entry: the line enters the other cell at
  the same point, no face is intersected);
- through the empty space the list is the faces its lines can meet FIRST: the faces the cone of
  the bundle meets that no blocker hides (below). A bundle whose cone meets no face is the sink.

The empty space's table (4) holds the same relation for the field (which in-entries an out-entry
reaches); its support is a SAMPLE of the list (it is taken at the nodes of the quadrature, so a face
seen only through a gap thinner than a node's part is missing from it). The list is the whole of the
relation, by geometry, and the table's support is contained in it: the field's cell-to-cell relation
and the rays' are ONE relation in two uses.

**The reach of a bundle** (a superset of the faces some line of the bundle meets first; the
construction errs on the side of keeping a face by `channel_pad`):
1. The cone. Every direction of the square lies in a box `B` of the face's own frame (x, y the
   face's axes, z the normal): the box of the concentric map's image of the square, widened by
   the map's reach between 9 x 9 samples, with z from the box of x and y. A face `F` can be met
   only if the box of the vectors from a point of the piece to a point of `F` (vertex minus
   vertex, in the face's frame) meets the cone over `B` (some multiple of a vector of `B`
   lies in it: per axis an interval of the multiple), and only if a direction of `B` looks
   against `F`'s outward normal (a line enters a region by a face it looks against). The square
   is taken as 4 x 4 parts, each its own `B` (a tighter cone): a face is kept if one part can
   meet it.
2. The blockers. A face `G` is met by EVERY line of the bundle when the piece lies in front of
   `G`'s plane, the 8 generators of the cone over `B` all look against `G`'s normal, and the
   points where the generators from the piece's vertices cut `G`'s plane lie inside `G`'s
   polygon (the cut of a plane with the sum of the piece and the cone is the hull of those
   points). Every face wholly behind that plane is never first and is dropped.
Since the nearest listed face a line meets is the first face it meets, the look-up gives the
live search's answer; a line that meets no listed face meets no region. One case asks the live
search: a line that misses a listed face by no more than rounding (`channel_pad`), counted as
a fall-back.

The channels are made once, by the frame, after the carrier and before every stage that carries
lines (`product::CHANNELS`, module `backend/channels`). A line finds its bundle where it leaves (its
piece and its square, by the cell's entry locator) and intersects only the listed faces, the nearest
wins (a tie by the keyed rank the carrier uses).

`Channels::next` is the ONE function by which a line finds its next cell: the lamp side's carry, the
entry relation's lines and the particle tally's lines (all the follower's) use it. The read's lines
use the same stored list for one step only, the one that leaves a cell into the empty space (below).

The carrier's live search (the tree over the regions, the faces across a point) is private to it: it
serves a line that has no bundle (it starts in the empty space, or no piece holds its point) and the
fall-back above.

The cost table has two rows for them: the making (bundles, listed faces, seconds, in the frame's own
rows) and, under the rows of the stages that carry lines, the faces tested a line over the steps,
with how many steps were shared, listed, sink, without a bundle, fell back.

### The read's use of the channels

A line of the read that leaves a cell by a face where no other cell shares the face, into the empty
space, must find the first region it enters beyond: the carrier's live search over the tree of the
regions.

The frame's own channels hold the answer for it as they do for the solve's lines, since a read line
leaves a cell through the same exposed bundles. The read borrows them (`ReadInputs::channels`, the
frame's `product::CHANNELS`, with the lifetime of the frame's scene; the read makes none, and a read
given none, or channels made for another carrier or scene, keeps the live search), and
`Channels::exposed_hit` answers: the region entered, or none (the sink), or "ask the live search".

**It asks the live search** whenever the list may not hold what the live search would find or the
live search's own choice could differ.
- The line's bundle is shared or absent.
- The bundle's list was shortened by a blocker (`Kind::PRUNED`: the solve's `next` honours the
  pruning, because a blocked face is never first for the lines of the bundle, but the read is also
  asked for ties the pruning removed and wants every contender).
- The exit point does not lie strictly inside its piece (the entry locator can settle a rounding gap
  by a choice the read does not trust) or off the face's plane.
- A listed region touches the line at zero distance or two listed regions are equally near (the
  keyed choice between them is the live search's).
- The point entered lies at the edge of its face.

Otherwise each listed region (the list is sorted by cell, one test for each cell) is tested as the
live search tests it, with the same padded box, the same positive chord and the same arithmetic, so
the region, the face, the distance and the point are the live search's bit for bit, and no sample
changes: the read's segments and rays are not shortened, only the search for the next region is.

`Channels::next` itself is unchanged by this (a pruned list is what it was). The counts of this step
(`PASS_CHANNELS`: bundles looked up, list records visited, regions tested, polygon edges tested,
regions entered, lines that enter none, requests for the live search) are separate from the tree's
(`region.traces`, `nodes`, `tests`), which now count only the live searches that remain; they are
not summed into one cost. Where the lists are long the records visited, not the traces, are the
cost.

**Measured** (1,000,000 lines in random bundles against the live search, `room_glass`,
`room_fog` (a box on the floor) and two rooms with a door, hand-written cells, n 6, K 4): 0
lines differ, 0 fall back; faces tested a line 3.35, 3.42 and 3.48 against the live search's
19.3, 14.6 and 15.1 (a shared part costs none).
