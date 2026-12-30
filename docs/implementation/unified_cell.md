# 5. The unified cell: the boundary between the front end and the back end

The program has two halves and one boundary.
- The **front end** turns anything into lighting cells. Each kind of cell is a class of its
  own with a private realisation (triangles with materials, a medium, a table, a closed-form
  response, a lamp, the empty space, a cell a host gives). Complexity lives here, and a user
  adds kinds here.
- The **unified cell** is one concrete type. Every kind has one method that produces an
  instance of it. It is all the back end ever sees of a cell.
- The **back end** turns unified cells into the picture: the faces' assembly, the lamp
  side, the solve, the read. It has numeric and mode knobs only. It includes no header of
  the front end, never reads a scene, a triangle, a material or a medium, never multiplies
  by an albedo or assumes a law of scattering or emission, never asks what kind a cell is,
  and never refuses a legal operator. With a cell's placement, geometry and operator alone
  (no ability flag set) it renders whatever the cell holds.

*A note on the text.* Sections 5.2, 6 before 6.4, 7 before 7.1 and 11 describe the first kind (triangles
with diffuse and mirror surfaces) together with the back end. Where they give a stage outside the kind an
albedo, a cosine law, a polygon of an emitter or the question "has it a sharp surface", this section holds.

## 5.1 What a unified cell holds

```
struct UnifiedCell {
    Abilities   abilities;    // short cuts it allows (below); may be empty
    Placement   placement;    // the rigid placement of the cell's own frame in the world
    CellGeometry geometry;    // its region and its own bins, in its own frame
    FieldPart   field;        // the operator on its entries
    RayPart     rays;         // the operator on lines; may be absent
    Source      source;       // its emitters' light, both parts; may be absent
    Callbacks   callbacks;    // its private items, by name
    Declaration declaration;  // which parts it gives, on what premise, at what cost
};
```

**Placement.** Geometry and operator are written in the cell's own frame, so a cell moved
as a whole keeps both and is only solved again, and one operator may be placed many times.

**Geometry.** The region (a convex polyhedron: its faces, each a planar convex polygon with the
outward normal and the face's own two axes) and the cell's own bins on every face: its position grid
(the counts of section 3), its one count `K` of direction squares (a cell's, not a face's), and its
**blocked set** (where the face lies inside the cell's own opaque content: only the cell can know)
and its **in-plane footprint** (where the cell's own content has a surface in the face's plane, on
the cell's side: section 3, contact classes) and its **cuts** (the segments in which the cell's own
one-sided surfaces cross the face's plane, each with its front side: section 3, cuts; none is a right
answer for a cell that knows of none, and its bins are then only not divided there). The back end's assembly (section 3: what touches what,
the cut along the planes of touching cells, the connected pieces) uses these and the placements and
nothing else, and gives each cell back its **entries**: its final pieces a face, grouped (the
direction squares of one piece, in or out, are one **group**), numbered in the cell's own order,
with each piece's neighbours (the pieces of the same part that share an edge with it). A face's
coordinates are one thing in the whole program: a point of the face is `origin + s eu + t ev`, with
`eu, ev` the face's own two axes (3.1) as two orthogonal vectors of any length in its plane;
polygons, blocked sets, pieces and the points of lines are in `(s, t)`.

**The field part.** The operator on the cell's entries, as blocks. A block goes from one set to one
set (the cell's in-entries, its out-entries, or a private set of unknowns the cell declares, with an
order) in one storage format: a sparse table (row, column, value, kept by group), low rank by group
(rank 1 is a diffuse surface), dense by group, or applied by the cell itself (a callback). The least
a cell gives is one block from its in-entries to its out-entries.

The three stored formats are modes side by side and equally first class; the grouping is in the
format of each.

Because the entries exist only after the assembly, the field part is produced by the cell's callback
`express(entries)`; a cell with a ray part and no `express` of its own gets the framework's builder
(regular lines over each in-entry through the cell's own ray part); a cell that is only a table
re-expresses by area, which is its own limit.

Every block says how its light **arrives** at an out-entry (section 6.2).
- `MIXED`, the default, means that what the block's columns send to an out-entry arrives as one
  light over the whole entry (the cell's answer wrote it in a row).
- `KEPT` means that each column's light keeps its own radiance on its own share of the out-entry's
  measure (free passage, a mirror image, refracted light: a patchwork of different lights).

In formulation 9.1's terms, on the field light that enters a cell, `KEPT` is the part the cell sends
on as lines (`R2`: what its answer does not write in a row) and `MIXED` the part that stays field
(`F2`); the attribute says how the light arrives, and the solve's split is 6.6's.

The framework's builder returns two blocks, `KEPT` first: a line's weight that reaches an out-entry
as a line (the lines of an event other than the line of the cell's row, `i = n`: passes and ray
lines) goes to the `KEPT` block, one that went through the line of the cell's row at least once to
the `MIXED` block, and the sum of the two is the table of the whole operator; a cell that expresses
its own field part declares the value of each block it gives, and an `APPLY` block like any other.

**What the field part holds.** The field part of an in-entry holds everything the cell sends on of
the light that entered there, whatever the surface was (a diffuse part, a lobe, a mirror image,
refracted light), averaged over the bins.

What happens to the part of it that leaves the cell as lines (its KEPT block) is the solve's choice
by cell (6.7): by lines across the cells until a cell's answer writes it in a row (the entry
relation G; the default, the definition's), or in the cell's own bins, as the block says (the
comparison).

A field part a cell gives beside its ray part equals the one the framework builds from that ray
part, which follows every line, up to the classes of error each form carries (8.2), which the
cell's declaration names.

**Binding.** `express(entries)` also binds the cell: the rows its ray part writes name those entries
from then on. The back end's first stage after the assembly calls it once a cell, before any line
asks that cell for a row; one cell object is bound to one set of entries.

#### The check of a KEPT block (the row `kept_block` of `legal()`)

The back end reads the attribute only for 6.2 (the lights an out-entry is made of); the solve never
does, and `legal()` checks that a `KEPT` block of a cell that has neither a pass nor a ray line is
empty (the row `kept_block`).

The statement is that a KEPT block may hold light only if the ray part lets light through as lines:
a pass, or the ray line of an event.

Its witness is sufficient, not one probe an entry: the probes at the entries' centres (a pass or a
ray line seen is the witness); where they saw neither and a KEPT block holds light (a cell whose
lines pass through a margin or a place the centres miss), `legal()` draws lines over the in-entries
that hold KEPT light, in the order of their KEPT value, uniform over the piece and over the entry's
square (the measure the builder uses), and one pass or ray line seen is the witness.

A pass's weight is at most 1, so an entry's KEPT value is at most the chance that a line of it
passes: the passes and ray lines EXPECTED from the lines drawn are at least the sum over them of
that value. The row fails only when that expectation reaches `numerics().kept_witness_expected` (20:
the chance of seeing none in a legal cell is below `exp(-20)`) and none was seen; at
`LegalOptions::kept_witness_lines` lines (20000) without reaching it the row does not decide and
does not fail, and says so.

The printed note names the witness used (the centre probes, or the lines drawn: how many, how many
passed, the expectation).

The rows that rest on the probes in the other way (non-negative, linearity, emission in the source)
conclude a presence (a violation seen), never an absence, so a probe that misses can only let a
violation through, not fail a legal cell; the rows both parts, premise and source forms do not rest
on the centre probes (the builder's lines, the cell's own measure, `source_lines` lines of the
source).

#### The sampled columns of a scene's cell (the row `column_sums_sampled` of `legal_scene`)

The row states, of the columns the builder's lines made, what `legal()`'s row `column_sums` states,
at the cell's own lines and at 16 times them: a column stands above 1 only when `sum - 1` exceeds
`standard_errors` times the error of its own lines (`column_se`) plus the rounding allowance
(`check_legal_round`) times the lines it sums, and the row passes when there is no such column at
either count.

It does not ask a maximum of noisy sums to fall and does not count columns above 1.0 exactly: a
free-passage column sums to 1 plus rounding that grows with the lines summed, and an event whose two
lines (a ray line and the line of the cell's row) total above 1 in one draw while their mean is
below 1 (the metallic-roughness law) leaves a lone outlier line a standard error above 1, which is
sampling and not energy.

The row prints, at both counts, the columns beyond the rule, the largest `(sum - 1)` in units of its
column's error and the largest rounding excess.

#### The storage formats of a block

The storage formats are modes of one structure, converted into one another (`unified/storage.hpp`);
the grouping is in all of them: the in-entries of one piece are a column group, the out-entries of
one piece a row group, and a **pair of groups holds values** when the table has one in it.
- SPARSE stores the triplets (`nnz` values).
- DENSE stores, for each pair of groups that holds values, its sub-block as one contiguous matrix
  (`R x C` values a pair, `R = C = K^2` for a cell's `K`; the stored pairs are indexed by their rows
  and columns).
- LOW_RANK stores for each such pair a factor pair `U V^T`, `rank (R + C)` values, with the rank
  chosen by ONE knob, a relative tolerance `eps`: per channel the least rank for which the Frobenius
  norm of what is left out (the singular values beyond it) is at most `eps` times the Frobenius norm
  of the sub-block (a channel's factors are its own, the pair's rank is the largest of the three); a
  pair whose rank would not pay (`rank (R + C)` not below `R C`) is kept dense, so a low rank block
  holds factor pairs and dense pairs.

A block's count is its stored values (the triplets, the matrices' entries, the factors' entries) and
the multiply-adds of one apply, the same numbers.

A SPARSE block converts to either, and any format back to triplets (`convert_block`,
`convert_field_part`: every IN -> OUT block that has stored values, KEPT and MIXED alike; a block of
a private set, a read's row and an APPLY block stay as the cell gave them).

**The block services.** Every user of a block calls the **block services** instead of reading a
payload: `apply_block(block, x, y)` (y += B x, a channel each, in the block's own format),
`triplets_of` and `summed_table` (the
triplets, whatever the format), and `cost_of` (stored values and multiply-adds, counted).

`legal()` reads blocks through them and holds a LOW_RANK block to its tolerance
(`LegalOptions::storage_tolerance`, for the rows that compare values: the most negative value is
bounded by it, below).

**A LOW_RANK block never changes a column's sum.** After the truncation every column of a pair is
brought back to the original column's sum, a channel at a time, by a factor on the right factor's
row of that column (the rank and the stored count are unchanged), and a pair one of whose columns
the truncation did not represent to the tolerance (the column's L1 error above the tolerance times
its L1 norm, which includes a truncated sum of zero or of the other sign) is kept dense (exact): a
scale there would be the size of the error and would amplify the cancelling parts of the truncated
column.

So the converted block has, column by column and channel by channel, the SPARSE block's sum to
rounding: energy is never made (nor lost) by the mode.

What the truncation may still do is move light between the out-entries of one pair of groups, by at
most the tolerance of the pair's norm, and leave a value below 0.

How far below is bounded: the block `X` it was cut from is non-negative, and a truncation at the
tolerance `tau` cuts off at most `tau` of the block's norm, so every value of the truncated block
differs from the true one by at most that cut (an entry is not larger than the norm of its block);
hence the most negative value is not below `-tau |X|`, and not below `-tau |X| / (1 - tau)` after
the column sums are restored (the restoring factor of a column is at most `1 / (1 - tau)`, a column
whose truncation errs by more than `tau` of its norm being kept exact). That bound, tolerance times
the block's norm, is what `legal()` allows the rows that compare values.

The mode is a property of storage: it changes no operator but by that, which is what the evidence
measures (the apply's error falls with the tolerance).

**The ray part.** What the operator does to one line, as four callables.
- `answer(line, receiver)`: a line enters through a face, starts inside the region, or leaves an
  event of this cell. A line says what it **carries**: light (it comes from a source) or radiance
  (it comes from the camera). The answer is one of: `pass` (it leaves through a face: the face, the
  point, the direction, the weight); `event`; `emit` (it met an emitter: the radiance, the point,
  the cosine, the density with which the source would have drawn that point); `ended`. Each carries
  the distance. An `event` is the general case: a **row** (the cell calls `receiver.add(unknown,
  weight)` on its own entries or private unknowns, any number of times, also none), **n lines** of
  the ray part (also none), an optional value, an opaque handle (its four words are the cell's own;
  beside them three typed fields, `lines`, `collision` and `carried`, which the back end copies with
  it, reading `collision` alone: `lines` is the number of lines of the cell's own law at the event
  where the answer gives fewer, -1 where the cell sets none; `collision` says the record is a
  collision in a medium, not a surface event (its value is a medium's emission, which no connection
  took: `Source::volume`); `carried` is the weight the line carried into the event per unit weight
  it had when it was answered (a medium's passage), which the lines `line` gives from the event
  carry, 1 where the cell sets none; a cell that needs no more than its words leaves them as they
  are), and a visibility record (the point, the normals, the side, a key) with which no stage
  computes light. Stopping and branching are the two ends of this one case. The row is defined by
  what the line carries: for light, where that light goes in the field (weights on the cell's
  out-entries or private unknowns: the lamp side adds flux times weight to the right-hand side); for
  radiance, what the event reads (weights on the cell's in-entries, private unknowns or the unknowns
  of its named products: the read adds weight times the solution to the pixel). The two are the
  column and the row of one block. An event may write no row (a cell that gives the rays only): its
  light is then all in its lines.
- **`Answer::drawn`** (default false): the answer, of any kind, hung on a number drawn with the
  line's key, so that asked again with another key it may be another. A cell sets it wherever it
  drew: the free flight of a medium (at the collision and at the PASS or the surface of a line that
  flew by without one), the lattice shift of an event with narrow lobes, the out-entry and the point
  of a cell that answers from its table. It is not set where the answer is an expectation (a
  medium's row and the weight of the passage, `Line::rows` true): one answer is then right for all
  repetitions. Beside it `Answer::repeatable_event` says more, of one kind of event: that its record
  and its row are whole and the same for every key, with nothing left to follow. Most answers say
  neither, none says both.
- **`Line::rows`** (default true): the walk that asks uses the row the answer writes. A walk by
  lines alone (the particle tally, the framework builder's walk, the path-tracing walk, the read
  by lines when it takes no rows) sets it false: it discards the row and follows `line(handle, n,
  u)` for the part the row stands for. A cell whose row stands for something a line does at random
  (a medium's collisions, 5.5) answers with NO draw when the row is used (its expectation is the
  row) and gives by lines what the row would have said when it is not; any other cell ignores it.
  The sites that set it false: `backend/carry/walk.cpp` (both places the walk makes a line),
  `backend/lamp/follow/run.cpp` (false for the tally's particles, true for the lamp end and the
  relation), `backend/read/run/walk.cpp` (true by look-up in a cell whose light is held, false
  otherwise), `unified/build_field.cpp` (the builder's walk).
- `line(handle, i, u)`: the `i`-th line of the ray part with its weight and density; `i = n`
  is the field part drawn as one line by the cell's own law (what a rays-only walk and a
  truth follow).

- **The pass contract.** A cell that lets a line go on straight (a `pass`; an event's ray line that
  goes straight: a partly covering surface's pass, a medium's unscattered flight, an empty cell, the
  identity part of a table or a hand-made cell, a transmission between equal indices) returns, as
  the direction of the line that goes on, the `Line::direction` of the answer it is giving, the
  three components as given, bit for bit, in the frame it was asked in: never normalised again,
  never quantised and rebuilt from a handle or a frame, never carried through a transform and back.
  - The back end decides that a line is still the same line, and still connected, by comparing the
    three components one by one with `==` (+0 and -0 equal); any representable difference is a turn;
    the lines of one answer are compared with the line of that answer; a new line drawn by the
    cell's law (the field-law line) is never a pass.
  - A cell whose straight line is an event's ray line keeps the arriving direction whole in its
    handle (as the Reals it was given) to return it.

- `kernel(handle, toward)`: the value of the cell's response toward a direction or a point, the
  density, and the segment that leaves the cell: what a connection needs. It holds ONLY the part of
  the response that has no ray line (the line of the cell's row, i = n): what the `n` ray lines
  carry is followed by the lines, which count the emission they meet, and a connection that took it
  too would count a lamp's light twice (7.1). It is per unit weight the line had when it was
  ANSWERED, as every line of the event, `line_kernel`, `density` and the row are: what the cell's
  content did to the line on its way to the event (`Handle::carried`, the fog between the face and a
  surface in the same cell) is in the value. The caller multiplies by the arriving weight and by
  nothing else.
- `kernels(handle, directions)`: the values of `kernel` toward a list of directions, the same
  numbers to the bit. The kind that owns the law works out once what the event has in common, and
  asks the law once a direction where several lobes need it; it finds no segment. A kind without one
  is asked its `kernel` in a loop (`kernel_values`). Whoever replaces `kernel` replaces `kernels`
  with it.
- `by_cosine(handle)`, a shortcut a cell may offer: the `kernel` toward directions as a sum over few
  functions of the cosine against one normal, with a factor in colour each, exact but for rounding,
  or false. A mirror and glass have no response toward a direction but by their lines: the sum of no
  function. The triangle and the formula kinds say it of an event without a wide lobe or a coat (its
  normal may be a shading normal, and what the face's own plane cuts away then is left to the
  asker): the diffuse base under the layer is `cos (1 - E(cos))`, and `E` is linear in the two
  tables `A1` and `A5` and in their rows beside the roughness (13.1), so the functions are `cos`,
  `cos A1_j`, `cos A1_j+1`, `cos A5_j` and `cos A5_j+1`. Nothing needs it.
- `transmit(segment)`: the transmittance of a straight segment.
A cell without a ray part is legal: it has no edges, and a line that reaches it lands in its
bins.

**How the two sides use the ray part (the meaning of the solved field).** The lamp side
carries a source's line as a line (6.6): through free passage (a pass that keeps the direction),
through every pass and every ray line of every cell it meets, across cells, until a cell's
answer writes its light in a row (the line of the cell's row, `i = n` of an event). There the
light enters the field: the event's row is added to the right-hand side (the line of the row is
then not followed: the row stands for it), or, where the cell writes no row, that line is
followed by `c`'s own answers until it leaves `c` and what leaves is added at the out-entry by
which it leaves; a line that enters a cell with no ray part is laid on its in-entry. So the solved
field holds the light after a cell wrote it in a row, and never the light still carried as
lines. The read takes the line-carried light by connection at an event and may read the field
only on a line whose line-carried light was so taken and that nothing has turned since; every
other line goes on to its next event or to an emitter, whose emission it counts. Reading the
field and counting an emitter are the two exclusive ways one line's light is completed.

**The source's field part.** Right-hand-side vectors on the cell's sets, one an arrival class. The
vectors are data on entries, and a cell's entries are the assembly's, which do not exist before the
assembly: so `Source::field` stays empty on a cell as it is made, and a cell with a source field
form (the ability `SOURCE_FIELD`) gives it by a second callable beside `express`,
`express_source(entries)`, which returns the vectors (`SourceVector`: the set, the arrival class,
one colour an unknown) on the entries the cell is bound to; the back end calls it once a cell, in
the step of `express`, and stores the result as the cell's `source.field`, from which the lamp side
lays the source's light instead of drawing its lines.

The two forms of a source are one light: `legal()` draws `source_lines` lines of `emit`, lays each
where it leaves (a line that starts on a face going outward leaves there, any other by the cell's
pass) and holds the field form to what they lay, within the standard errors of the tally.

The formula kind (5.5) gives its source in both forms and states no preference: an area lamp enters
in its field form by default (`sources=rays` is the comparison; one finite lamp is launched by its
lines where 6.6 says so), the flux its emitting sides send (`L_e pi A` on their private unknowns),
whose bounces inside the cell (SRC) are the loop's own, so that its field form is the emission as it
leaves the patch.

**The source's ray part.** `emit(k, of, u, v)` draws a line carrying light.
- `toward(x, u)` gives the radiance toward a point with the measure of its density (area or solid
  angle) and whether a line can reach it at all (a point light cannot).
- The emission a line meets is `answer`'s `emit`.
- And bounds for choosing among sources (a box, a cone of normals, a power).

A source narrower than any entry that is no pencil (a sun with an angular width, a spot wider than a
hemisphere) is described in `Source::unmapped` as well: its shape, direction, law and strength, for
a stage that aims its lines at what it solves ([`gaze.md`](../gaze.md) 7). The lamp end and the read
do not look at it; its light is in `emit` and `emit_rest` as before.

**A source's volume part** (`Source::volume`: a medium that emits). It is in `emit` and in the
power, its lines start INSIDE the cell, and it is in no `toward`: nothing connects to a point of a
volume. So a line that meets it, at a collision (`Handle::collision`), counts it there, also where
the event it left has connected to the cell's surfaces, and the read takes no field at a face in
place of a line while a scene holds such a source (as with a source that has no `toward` at all).

**Callbacks.** A map from a name to a private item of the cell.

Each declares when it runs (once before the solve or once after it; what a cell does inside the
solve's loop is a block of its field part applied by the cell, a split of its operator, never a
callback), what it takes (the cell's out-field, in-field, private solutions, right-hand sides, and
after the solve the flux the entry relation landed on the cell's private unknowns,
`RELATION_LANDED`: light a line wrote there, which is in the private solution and in no right-hand
side) and which named products it makes; the read looks products up by name. The back end calls by
the declaration and knows no content. `express` above is one of them.

**Declaration.** Which parts the cell gives: both, the field only, or the rays only; one
part alone states its premise (the part left out is zero or small) and the test that
measures it. And its costs (the most entries of a row, the most lines of an event). And the
carrier of its source it asks for (`Declaration::source`, formulation 9.1: the split of the source
into its line part and its field part is the cell's): NO_PREFERENCE (the default: the frame carries
the source by lines wherever it has a ray form), FIELD (the source's field form is the cell's own
`e`: laid at once, no line drawn; asked only by a cell whose field form holds its whole source) or
RAYS. A point, spot or directional light is a pencil and stays lines whatever is asked.

**Abilities.** A flag exists only where a short cut across the cell's boundary equals the general
path.
- The content is triangles, lent with their pose (visibility may be found on them for all such cells
  at once).
- The source has an analytic description.
- The response at an event has an analytic description.
- The cell is empty (its operator is geometry alone: the table of section 4).
- Private unknowns stay in the solve.
- The source has a field part.
- The cell is a source only.

Every stage that uses a short cut has an identity that it equals the general path, and runs the
general path where the flag is absent.

`PASSES_UNCHANGED` says that a line the cell does not meet leaves it with its weight and direction
as they entered (a straight pass that is the identity): a pencil's map may cross such a cell that
lends its triangles without asking it.

A cell without the flag (a medium fills the region, a cell with a formula of its own, a cell that
lends nothing) is a MEETING AT ITS FACE: the map meets the line where it enters the cell's region,
the line is resumed there and the cell answers it (its pass, its weight, its crossings).

`DIFFUSE_SURFACE_POINT` is the stronger form of the response's analytic description
(`ANALYTIC_KERNEL`, `Abilities::albedo`), a flag WITH DATA, for a read-out that computes the
incident integral once at surface points and interpolates it among the points of one surface:
`Abilities::diffuse_point(handle)` gives the CERTIFICATE of an event (`DiffuseSurfacePoint`:
`surface`, `side`, `point`, `geometric_normal`, `law_normal`, `reflectance`) or nothing. The vectors
are unit vectors of the cell's frame toward the side met.

**The guarantee.** At a certified event the field law's true sampling measure is
`reflectance / pi x max(0, law_normal . omega) x 1[geometric_normal . omega > 0] dOmega`, not
renormalised after the cut, the same for every direction the event is seen from on that side (this
version certifies only where the two normals are one vector); where `RayPart::density` is known its
value is that; and the event's answer has `lines == 0`, no `value` and `segment_row_items == 0`.

**What it gives.** What the event reads is `reflectance / pi x E`, E the integral of the arriving
radiance against the measure's angular part; E is the field law's incident term only (emission,
direct connections and maps are the read's own).
- `reflectance` is the dimensionless albedo `rho` (the `pi` belongs to the kernel; a channel may be
  0, and the reader multiplies by the query point's own albedo once and never divides).
- `surface` >= 0 numbers the connected surface the point is on (one side, one material, connected
  through the edges of its fragments, the crease rule), unique in the cell and valid while the
  cell's build is, never a patch index.

A cell that gives it says so by the flag; with the flag absent a stage never asks, and an event the
callback answers with nothing carries no promise (the asker never infers one from `density`, from
`lines == 0` or from the normals).

**A unified cell is legal** when its operator is linear, non-negative, creates no light (every
column of the field part with the losses sums to at most 1) and is reciprocal, all emission is in
the source, and its field part is the bin average of its ray part where it gives both, up to the
classes of error (8.2) each form carries, which the declaration names.

A field part made by a QUADRATURE declares it (`FieldPart::quadrature`): the measure `nu_hat` of its
lines by in-entry and by private unknown, in which its blocks are reciprocal to rounding
(`T[to <- from] m(from) = T[rev(from) <- rev(to)] m(rev(to))`; a block that touches a private
unknown and carries the material's matrix folded in is the law's to hold, not the lines': the part
says so, `private_blocks_by_law`); `legal()` holds the part to that and prints the largest relative
difference of `nu_hat` from the entries' own measure as a size (the quadrature's error, not
decided).

A part with private unknowns passes its light through them: `both_parts` prints the difference of
the light that crosses untouched (KEPT) as a size, with its class, and does not decide; the rest
differs by the inner projection ((REL) of 6.3).

These are checked on the object alone, whatever made it.

**Adding a kind** adds one folder in the front end and changes no line of the back end.

## 5.2 The first kind's realisation (triangles with materials)

**The contract (ray form).** A cell answers one question: a ray enters its region at a face
point with a direction (or starts at one of its own surface points); the cell follows it to the
first event:
- `exit`: the ray leaves through a face at a point (the face, the two coordinates, the
  direction);
- `surface`: an owned surface point (position, shading normal equal to the geometric normal,
  albedo, emitted radiance toward the ray);
- `absorbed` (section 2).

With each answer a cell MAY say that the line's path was decided by FINE CONTENT: content finer than
any entry of the cell, a surface whose two outcomes (the line goes through; the line meets it) both
occur inside one entry's piece (an alpha-tested surface): `Answer::fine` (`passes`: such surfaces
the line crossed by the outcome that does not stop it; `blocked`: this answer is the other outcome).
Every cell that does not say it has none. The triangle kind says it for its alpha-tested (MASK)
surfaces.

It also gives its emitters: for each, its description as a flat polygon of uniform radiance (and the
face it lies in, if any, with the polygon in that face's coordinates), and points on it with a
density, for next-event estimation and for the source. This is everything the rest of the program
may ask (rule 0.7).

#### The walk inside a cell (C-STOCH)

From a surface event, a new direction is drawn about the normal with density `cos / pi`, the weight
is multiplied by `rho`, and the ray is followed by the same question, until it exits or is absorbed.

No Russian roulette; a walk is cut after `N` events, `N` the least number with `rho_max^N <= 1e-9`
for the scene's largest albedo (64 at 0.72, 128 at 0.85), and the cut weight is reported (it must be
below 1e-9 of the total).

The BUILDER's walk is cut by its weight at `builder_cut_weight` = 1e-4 (a quality knob, as the line
count is): a line whose largest channel is at most that of the weight it started with is cut and its
weight booked as `cut` in the cell's ledger, so at most 1e-4 of an in-entry's light is taken by a
chain, far inside the noise of a column built with 18 lines (`ld=3`) (the arithmetic of 5.2); a walk
to 1e-9 costs `log(1e-9) / log(1e-4)`, 2.25 times the events of a chain, and as many again in the
number of chains a tree of glass events makes.

**An event that leaves several lines** (a smooth dielectric's two ray lines beside the line of the
cell's row) is followed by the rule of 6.5: a line goes on by all of them only along its heaviest
chain, and any other line takes ONE of them, drawn in proportion to their weights and carrying their
sum; nothing is cut or absorbed for it, so the mean is the tree's and a line's chain stays one line
long where the tree of a glass body had hundreds of branches.

**The field form** (FIELD) `F_c = P_h M_c P_h`: every in-entry is covered by rays, uniform in
its measure, pushed through the cell's own walk; where a ray exits, its weight is added to the
out-entry that holds the exit (piece by rule 0.4, square in that face's own frame).
- **Positions.** A piece is a set of convex polygons; each is cut into triangles (a fan), and
  every triangle gets a lattice of its own by the area-preserving map of the unit square onto
  a triangle, with a count in proportion to its share of the piece's area and never less than
  one. A point's weight is its triangle's area over that triangle's count: the weights of a
  piece sum to its area exactly, and no piece, however narrow, is without a ray. `l_p x l_p`
  is the count a piece of average shape gets.
- **Directions.** `l_d x l_d` sub-cells of the entry's square, equal in projected solid angle.
- **Jitter.** Each ray is placed inside its position sub-cell and its direction sub-cell by
  numbers keyed by (the face, the piece's grid indices, the square, the ray): indices inside
  the cell only, so the table is a function of the cell alone and is the same wherever the
  cell stands. Midpoints are not used: a lattice of midpoints sends rays exactly through
  edges and corners of the region, a null set (A5) that rounding would then decide.
Two tables are kept apart: `F0` for the exits that met no surface event inside the cell (free
passage through it) and `F1` for the others (6.4). Column sums: `F0 + F1 + absorbed = 1` for
every in-entry, to rounding, `absorbed` booked by the walk.

#### The ray share: every exit is field and rays at once

The function is in `unified/ray_share.hpp`. It is the split of formulation 9.1 at an exit: any split
is exact, and the framework holds no event and no kind of event.

A line of weight `w` that leaves a cell through an out-entry is shared by ONE function, `ray_share`:
`(1 - r) w` is laid on the out-entry (the field part), `r w` goes on as the line (the ray part)
through the empty space and the next cells, and at its next exit the same function shares it again,
until the walk's cut; `r w + (1 - r) w = w`, so every ledger closes as before.

An exit with no field-law event in that cell has `r = 1`; a cell with no ray part, and an event that
writes a row with no exit line, have `r = 0` (no line to send: the pure-field case).

**After a field-law event** `r` has three settings, one key (`ShareSetting`).

ALL_FIELD is `r = 0` (the field part is all of it), ALL_RAYS `r = 1` (every line is followed; the
field holds nothing), NEEDED (the default) is the smallest ray share at which the field share's bias
is down to the noise that is there anyway.

**The derivation.** Reading an entry's mean instead of the light errs by the covariance, inside the
entry, of the light with what receives it (7): zero unless BOTH are uneven inside the entry. For a
beam through an out-entry `E` whose light is received on the other side of the face by `R` (the
neighbour cell's in-entry on the same piece, or the empty space's table):

    u2 = sum_s (p_s - e_s)^2 / e_s - (m - 1) / n_eff        the beam's relative unevenness squared inside E
    s2 = the receiver's relative unevenness squared inside the same entry, with what it hands on
    b2 = u2 s2 where both are positive, else 0               the field share's relative bias squared (a bound:
                                                             the two need not be aligned)
    A = n_eff b2,   C = s2                                   the bias against the flux noise the beam's own lines
                                                             carry at E, and the ray form's own noise there
    r = 0 when A <= 1; else r = 1 - f, f the larger root of f^2 A + (1 - f)^2 C = 1,
    f = (C + sqrt(A + C - A C)) / (A + C)   (C / (A + C), the least error, where the root is not real)

`m = 16` sub-cells of the entry (its piece halved in each of its two position coordinates by
measure, its direction square halved in each of its two coordinates), `p_s` the share of the beam's
weight in sub-cell `s`, `e_s` the share of the entry's measure it holds (1/16 each for a piece cut
into equal quarters), `n_eff = (sum w)^2 / sum w^2`. `u2` is the chi-square of the sub-cells' shares
with its noise floor taken off (its expectation `(m - 1) / n_eff` under evenness), and no estimate
within twice its own standard deviation `sqrt(2 (m - 1)) / n_eff` gives a spread.

**A beam** is the lines of ONE IN-FACE of the cell that leave by the out-entry after a field-law
event (lines that came in by another face are another beam: their light is another light; the share
table is by cell, out-entry and in-face, the last slot being lines that started inside: the lamp
end's and the stages' key is the face the line entered the cell by).

A beam has few lines in one entry (9 to 27 at 18 lines a column with `ld=3`), so `u2` takes the form
its lines can carry (`beam_stat`): POSITION, the beam's lines in all the entries of the piece pooled
over the direction squares, by the cells of a grid of the piece as fine as the pooled lines carry (a
`q x q` grid by the quantiles of the piece's measure, `q` the largest integer for which a cell
expects at least 5 lines, the chi-square's own condition of validity, never below 2 and, for the
cost of a grid, never above 16; the noise floor and the standard deviation are those of `q^2 - 1`
degrees of freedom; used above twice its sd), plus DIRECTION, the part of the entry's own
16-sub-cell estimate its position quarters do not hold (used only above twice its own sd), or the
entry's own whole estimate where that is larger and above its noise.

`n_eff` is the entry's own.

**The receiver's unevenness.** `s2` is an effect size, `phi^2 = chi-square / T` of a table of the
entry's sub-cells (rows) by what the receiver does with the light that lands in them (columns),
`sum (N_sk - R_s C_k / T)^2 / (R_s C_k)`, not clipped.
- For a cell, its builder's own lines of that in-entry (no new line): the column is the outcome
  class of the line (the face it leaves by after a field-law event, a pass or ray line, no exit),
  the row the cell of the piece's grid (in the `ld=3` example, as fine as the 288 pooled lines
  carry, 5 lines a cell, each cell cut by the entry's four direction quarters: `q = 3` at K = 4) and
  the direction quarter the line started in, and the expectation under no dependence,
  `(R - 1)(C - 1) / (T - 1)` of `phi^2` (the permutation mean of the chi-square), is taken off.
  - One entry's lines are too few to carry it (even `ld=3` gives only 18 lines against 16 rows), so
    it is POOLED over the direction squares of the entry's piece (the entries of a piece hold one
    value).
  - The noise left, `sqrt(2 (R - 1) (C - 1)) / T` (`BuiltFieldPart::in_spread_noise`), is printed by
    the ruler.

**What a receiver hands on** is added. A receiver that is a bare surface lying in its face has one
outcome class (s2 = 0) but hands the pattern of the light that lands in it on, to the next receiver:
`s2_eff(E_in) = s2(E_in) + sum over the out-entries E_out its field-law exits leave by of w(E_in ->
E_out) h s2_eff(receiver of E_out)`, `w` the column weight of the exit, `h` the HAND-ON FACTOR
(`hand_on_factor`, `unified/ray_share.hpp`, ONE function for the exits and for the empty space's
table; the setting `FieldBuildCounts::hand_on`, key `handon=bound|none|point`).

**The hand-on factor.** What is derived is the BOUND: a free flight never raises a pattern's
amplitude (a parallel bundle keeps its pattern whole at any distance; a bundle spread over
directions with density `a(p)` has the amplitude at spatial frequency `xi` multiplied by the
integral of `a(p) exp(-i d xi . p) dp`, whose modulus is at most 1), so `h <= 1`.
- `NONE` (the DEFAULT) is `h = 0`: only the receivers' direct spread counts, a baseline that claims
  nothing it cannot derive. It is known to ask for TOO FEW lines behind a cell that passes a pattern
  on (a bare surface lying in its face has `s2 = 0` and what it hands on is not counted).
- `BOUND` is `h = 1`, the derived upper bound of the gain: it can only ask for more rays than needed
  (a cost), but the spreads of several generations cannot simply be added (a sum of `s^2` is no
  variance, and edges below 1 do not make the iteration a contraction), and with `h = 1` the weights
  are the operator's column weights, 1 in a closed lossless scene, where the fixed point does NOT
  settle.
- `POINT_READER` is `h = b_pos(t)^2`, `b_pos(t) = 1 - (t^2 / (t^2 + 1/2))^(3/2)` (7), `t` the
  distance over the square root of the area of the piece (the relative range of the solid-angle
  density between the corner and the centre of a square seen from a POINT at height `d` above its
  centre): a point reader's geometry and NO propagation law, kept only so that one run can show the
  difference.

The weights are averaged over the builder's own lines (`BuiltFieldPart::hand_*`: no new line); the
receiver of an out-entry is the neighbour's in-entry by the hand-over, weighted by what lands there.

With `h` not 0 a fixed point, swept as the solve is until its largest change is below the smallest
noise of the direct estimates (`Operators::spread_sweeps`), settling only where the weights
contract; `s2_eff` replaces `s2` in the rule.

**For the empty space** the table's own construction (4): the dispersion, across the position
lattice of the piece, of where its directions land: the effect size of the table of the piece's four
quarters by the face the light lands on (or the sink), from the fragments the table is made of
(`EmptyTable::spread`); geometric, no noise, nothing taken off.

What the receivers it lands on hand on is added (the same formula as the hand-over's):
`recv(E) = spread(E) + sum over the in-entries e the table lands E's light on of G[e <- E] h s2_eff(e)`,
`h` the hand-on factor above (`t` the column's mean landing distance, `EmptyTable::distance`, one
number a column, stored when the table is made, over the square root of the area of the landed
piece, read by `POINT_READER` only).

The term IS added with that factor (0 by default), in the same fixed point.

Where the neighbour is a cell that states none (`express`), `s2` is 0 and the field takes the exit.

**Limits of NEEDED**, as measured on the kit's scenes (mean r 0.001 to 0.007, rays on 0.1 to 3.6 %
of the out-entries): its estimates give rays where an uneven beam meets a receiver with a pattern (a
handful of the small faces next to larger ones); a pattern finer than the lines resolve is out of
their reach, and is taken by the cell's own answer instead (fine content, below).

It stands above ALL_FIELD on a few faces (the workshop's in-flux up to 25 points on the shelf's jars
and bottles, touch_mask_g0's lamp faces) where rays taken elsewhere carry light the field would have
kept.

#### Fine content and the landing rule

A histogram of `n` lines resolves no pattern finer than the piece's area over `n`: for content finer
than that, both unevennesses of the rule stay at their noise and the bias is unmeasurable by the
lines, not zero.

What the cell says (`Answer::fine`, 5.2's contract) is counted over the lines of a piece (all the
direction squares of its in-entries): `in_fine`, the share of them that crossed a hole or met a
board of a fine surface, where both outcomes occur among them (else 0; a mean of lines, its noise
the binomial standard error).

**The rule.** Light that will meet such content must arrive as a line, and which carrier a LINE's
light takes may depend on the line itself: so it is asked of each exit line where it lands. After
the rule's own `r` (untouched), a line that leaves by an out-entry after a field-law event is
followed ONE cell-to-cell step by the channels' own step (`Lander`, made on the frame's own carrier
and channels: they need only the cells' geometry and placement and the assembly's entries, so the
frame makes them ONCE, after the assembly and before the builder, hands them to `prepare_operators`
and keeps them as its products), and the `in_fine` of the in-entry it lands on, `f`, says how much
of it goes on whole as a ray: `r_line = f + (1 - f) r` (the line's weight is split `f : (1 - f)`:
the expectation of the draw "with probability `f` the whole line goes on", the same in mean, nothing
sampled; for `f = 1` the two are one).

The same function in the builder's exits (`Operators::exit_fine`, the blocks made with `r_line`),
the lamp end's and the relation's stages, the relation's stage 0 and the tally's label.

**What the field keeps.** The field of the out-entry then stands for the lines that were not
continued, so its column of the transport is the landing of those:
`T'[in <- E] = T (1 - f(in)) / d`, `d = sum T (1 - f) + (1 - sum T)+` (what the field keeps: what
lands on content that is not fine, and what lands nowhere, summed directly, never made as `1 - S`
with `S = sum T f`, which loses its digits as `S` goes to 1), the sink, the lost and the table's
first moments scaled by the same `d` (after it a column's moments add to zero only with the moment
the continued lines carry, `Table::lines_moment = sum M f / d`:
`sum M' + M_sink' + M_lost' + lines_moment = 0`): so every kept value is a part of `d`, every scaled
value lies in `[0, 1]` and the column still sums to 1.

A column with `d` at rounding has no field part to rescale: all its light lands on fine content and
goes on as lines; it carries no field and no sink and is booked as what it is (`table.lines`,
`Transport::lines`, `FieldLedger::to_lines`, taken out of the residual like the sink), the sky is
not laid on it.

All of it is made in the hand-over and the table themselves, BEFORE the receivers' spreads and the
ray shares, which are made from the transport as the rule leaves it (the transport the solve
applies), not from the one it started from. An in-entry with `in_fine` 1 receives no field.

The carrier and the channels the rule steps with are the frame's: where the caller binds the cells
itself (`run_frame_bound`) the rule makes them once, keeps them in the operators
(`Operators::carrier`, `::channels`) and the frame takes them as its own products
(`Channels::rebind`: the cells' and the scene's buffers keep their places when the vector and the
scene are moved, only the objects change place), so the pair is made once there too.

The solve's note prints the ledger (`ledger_text`): put in = correction + absorbed + cut + lost in
cells + unresolved + taken + sink + lost in transport + to lines + lost by lines + residual.

Each line's whole weight goes to the field of the out-entry or on as a ray, never both, never
neither: the ledgers close as before. ALL_FIELD and ALL_RAYS, and every scene with no `in_fine`
anywhere, are unchanged.

**Not in this rule.** What a cell does to the pattern of light that left fine content (the board's
own reflection, handed back by the wall in place), and a wall piece that straddles the fine
content's outline (its in-field is the average over the piece, the part behind the card being dark
but for the holes' light): the relation's term for the card's in-flux stays above the tally's by
that (5.2's limits).

#### The beam

THE BEAM is the population whose biases add and whose noises average: for the builder, all
in-entries' lines of the cell together, an out-entry (its `n_eff` and `u2` are a property of the
cell alone and cached with it, `BuiltFieldPart::beam`; its `r` needs the neighbour, so the framework
makes the cell's blocks from the exits once the neighbours are known, `make_field_part`, and
`Operators:: shares` holds `r` by out-entry and in-face); for the lamp end, one source's lines of
one stage and one in-face, an out-entry; for the entry relation, one origin cell's lines of one
stage and one in-face, an out-entry (a stage: the lines that have been shared that many times; the
relation is made cell by cell, so that what is held at once is the stopped lines of one cell, not of
the scene).

No number is chosen by hand: the bar is the entry's own noise.

The builder's two blocks are then: KEPT, the ray part of every exit binned at its out-entry (all of
an exit with no field-law event, `r` of one after it), and MIXED, the field part; their sum is the
whole operator.

The builder hands every exit on (`BuiltFieldPart::exits`: the out-entry, the face point, the
direction, the weight, whether a field-law line was taken, the start weight for the cut, the key):
the entry relation continues their ray parts and never walks the entry's cell again (one walk).

**The builder's default counts** (`l_p`, `l_d`) are a QUALITY KNOB; the default is `l_p 1, l_d 1`. A
piece that is a grid cell has two triangles, each `k x k` positions with `k = round(0.707 l_p)`, so
a column has `2 k^2 l_d^2` lines: 2 at the default (18 with `ld=3`; `l_p 3, l_d 6` gives 288). The
lines of an in-entry are a count of the entry, not of its polygons: any other piece has the count of
a plain rectangle of its area, `2 max(1, round(l_p sqrt(A / (2 A_cell))))^2` strata of equal area
cut along its fan triangles in their order, `l_d^2` lines each.

The expected noise is arithmetic. A column's value made of `N` lines, each an independent draw in
its own stratum, has a standard error of at most `sqrt(p (1 - p) / N)` on a share `p`: about 0.354
at `p = 1/2` for `N = 2` and 0.118 for `N = 18`, and it falls as `1/sqrt(N)`. A face's flux is a sum
of `E` entries whose lines are independent, so its noise falls by a further `sqrt(E)`.

A column's mean never exceeds 1 however few the lines: each line carries its stratum's share of the
entry, so what the lines deposit and what they lose add up to the whole (1 to rounding for the law
of a diffuse or sharp event), and no light is created by few lines; a law whose draw can weigh above
1 (the rough one) gives a sampled sum above 1 only by its own standard error, which `legal()`'s rule
for a sampled column allows and counts.

The count is raised where a result needs it (a key of every program that builds); it is not raised
to hide the bins' own averaging.

**The source** (SRC). A cell keeps no table of its emitters' unreflected light: every
emitter's light is carried by lines to its first surface event, wherever that is (section 6,
the lamp end), and enters the field there. What a cell gives for it is its emitters'
descriptions (flat polygons of uniform radiance, the contract) and its ray form. The lines
of an emitter start on its polygon's own triangles with exact weights, so an emitter's power
`Le x area x pi` is carried exactly, whether it lies in a face of its region (its lines leave
the cell at once) or inside it.

## 5.3 The kinds of the front end

Each kind is a class in its own folder `frontend/<kind>/` with one method, `unified()`, that
produces a unified cell; what is private to a kind stays in its folder.

**The empty space and its sources** (`frontend/empty`, class `EmptySpace`). The cell has no region,
the ability EMPTY, the identity placement and the scene's bounding sphere (centre, radius), which
holds every region. Its operator is geometry alone (section 4).

The ENVIRONMENTS (the constant environment, the map) have a FIELD form, `Source::sky` (the radiance
found along `d`; SOURCE_FIELD): the sky is the cell's field part, laid by the lamp side as the
right-hand side on the exposed in-entries (6.6); a point light, a spot and a directional light have
the RAY form only (`emit`, `toward`, and the answer's EMIT for a line that has left every region)
and lie on no entry of any cell, one pencil each.

A space with both declares its two forms as PARTS (`Declaration::source`): the sky is the field
part, the ray part (`toward_rays`, the pencils with `in_field` false) the narrow sources. The
comparison setting declares every source in its ray form alone (`EmptySpace::sources_as_rays`).

One cell holds any number of sources: `emit` gives the sources lines in proportion to their power
(the source chosen by the place number `u.x` against the cumulative power, stratified with the lamp
side's lattice, `u.x` rescaled inside the source's share; every line carries the total power over
the count, the source's colour share) and `toward` draws one source with equal probability (`u.x`
rescaled), its density divided by their number.

| source | lamp side (`emit`) | read (`toward`) | `reachable` | the sink's answer |
| --- | --- | --- | --- | --- |
| point light, intensity `I` (power per sr) | lines from its place, directions uniform on the sphere; power `4 pi I` | its place, radiance `I / r^2` (the irradiance on a unit surface facing it; the event's kernel has the cosine), measure AREA, density 1 | false: a delta no line meets | none |
| spot light, `I a(cos t)` | lines from its place drawn in the cone by the law's own density (the ramp `s^2` by the inversion of its cubic cumulative, the core uniform); power `I 2 pi ((1 - cos i) + (cos i - cos o) / 3)` | as the point light with `I a / r^2` | false | none |
| directional light, irradiance `E`, half angle 0 (a delta in direction) | parallel lines along its direction from the disc of the sphere's radius across it, at distance `R` from the centre, uniform in area; power `E pi R^2` | a point beyond the sphere toward the light, radiance `E`, measure SOLID_ANGLE, density 1 | false: a delta in direction | none |
| directional light, half angle `h` above 0 (a disc) | a direction `look` uniform in the cap of half angle `h` about `-direction` (density `1 / Omega`, `Omega = 2 pi (1 - cos h)`), the disc of radius `R` across `look`; power `E pi R^2` | a direction uniform in the cap, the point beyond the sphere, radiance `E / Omega`, SOLID_ANGLE, density `1 / Omega` | true: a line that leaves along a direction of the cap finds it | EMIT `E / Omega` for a direction in the cap, zero outside |
| constant environment `L` | lines from the disc across a uniform direction `-look`; power `4 pi^2 R^2 L` | a point beyond the sphere in a uniform direction, radiance `L`, SOLID_ANGLE, density `1 / 4 pi` | true | EMIT `L` times the line's weight |
| environment map `L(d)` | direction `look` drawn by the map's luminance times solid angle, the disc across it; weight `L / (q S)`; power `pi R^2` times the integral of `L` | the drawn direction, `L(d)`, SOLID_ANGLE, density `q(d)` | true | EMIT `L(d)` |

The rows are the sources' RAY forms (`emit`, `toward`): what a line-carried source draws and what
the read connects to. Which form a source's light ENTERS the solve by is 6.6's: the environments
(and an area lamp) have a field form, `Source::sky`, and enter as the right-hand side on their own
exits, their lines of the rows above being the comparison setting (`sources=rays`) and the tally's
truth; a point, a spot and a directional light have the ray form only and are one pencil each.

Every light enters exactly once.

The spot's law is glTF's punctual spot: `a(c) = s^2`, `s = clamp((c - cos outer) / (cos inner -
cos outer), 0, 1)`, 1 for `c` at least `cos inner`. The map is an image of linear values given as
an array (equirectangular: row `j` the polar angles `pi j / H` to `pi (j + 1) / H` from +y,
column `i` the azimuths `2 pi i / W` to `2 pi (i + 1) / W` of `atan2(z, x)`), held as it is given,
one radiance a pixel; looking up a direction, the draw (rows by the marginal, the column by the
conditional, the point uniform in the pixel's solid angle) and the density are one function of the
same pixels. A line that is connected (its last event took the unreflected light by connection)
does not count an environment at the sink, and a delta source is counted by connection only.

**A scene's empty space** (`frontend/empty`, `scene_empty_space(scene, centre, radius)`, called by
the triangles kind's `unified_scene` for the last cell). The scene's lamps with no geometry and its
sky (1.3) are the empty space's sources, one source each, and every lamp is read: nothing is dropped
(`validate_lamps` runs first and throws naming the lamp).

In the framework's definition a lamp without geometry is a source of the empty space, and the
environment and a directional light are the object beyond the face at infinity, a boundary value of
the solve (the lines enter the sphere across a disc, the connection reaches a point beyond it). The
order of the sources is the point lights, the spot lights, the directional lights, then the sky map
or the constant environment.

**Each type its source, with the radiometry of 1.3.** A point light is a `PointSource` (power
`4 pi I`, irradiance `I cos / r^2` on a surface that faces it); a spot light a `SpotSource` with the
SAME law as the scene's (glTF's `a(c) = s^2`; the power `I 2 pi ((1 - cos i) + (cos i - cos o) / 3)`
is the integral of that law, so the lines drawn by the law's own density carry it exactly); a
directional light a `DirectionalSource` (power `E pi R^2`, `R` the bounding sphere's radius); the
sky map an `EnvironmentMap` of the same table (the same rows from +y, the same azimuths of
`atan2(z, x)`, one radiance a pixel, held as given; power `pi R^2` times the integral of the table);
the constant environment a `ConstantEnvironment`.

**The angular size.** A directional light of half angle 0 is the delta. Above 0 it is a DISC,
because the scene's light has an angular size and a source's ray form must be the scene's: its
radiance is `E / Omega` over the cap of half angle `h` about `-direction`,
`Omega = 2 pi (1 - cos h)` (1.3's definition, the scene's).
- `emit` draws `look` uniform in the cap (the number pair `v`, density `1 / Omega`) and the point on
  the disc across `look` (the pair `u`), so that every line carries the same share and the power is
  `E pi R^2`.
- `toward` draws a direction uniform in the cap (the pair `u`), density `1 / Omega`, radiance
  `E / Omega`, `reachable` true.
- A line that leaves the scene along a direction of the cap finds `E / Omega` (the sink's answer,
  density `1 / Omega`) and one outside the cap finds nothing.

The irradiance on a surface perpendicular to the axis is then `E (1 + cos h) / 2` (the cap's cosine
moment `pi sin^2 h` over `Omega`), `E` to `sin^2(h / 2)`: for the kit's sun (`h = 0.02`)
`1 - 1.0e-4`.

So 1.3's `E` holds to that order. A radiance `E / (pi sin^2 h)` would make it exact (the power
through the disc across the axis would then be `E pi R^2 2 / (1 + cos h)`). The scene's definition
is followed here, the same for the tracer that reads the scene.

What the disc changes on faces against the delta is the penumbra and nothing else (measured on
sun_room by the closed form: the power into all faces moves by +4.4e-4 of the total, the largest
change of one face's power +2.9e-3 at the floor's top, 69 of the floor's 444 lit points stand in the
penumbra; both are within the quadrature's own 1e-3).

**The sky's draw.** The map's lines and connections are drawn by the pixel's luminance times its
solid angle (not uniformly in direction), so the weight `L / (q S)` of a line and `L / q` of a
connection are bounded by the colour's own ratio to its luminance, whatever the sun glow's contrast:
on sky_room the largest line weight over the mean is 1.16 and the largest connection weight over the
mean 1.16, where a uniform draw would give 10.7 (the glow is 6 against 0.2 around it).

The glow is light that only a line finds from the faces' side: the connection reaches it through the
draw, with probability by its power.

**Nothing is dropped.** `unified_scene` reads all the lamps and the sky. A scene with a lamp `validate_lamps` refuses is refused by
`unified_scene` with the lamp named.

**A region** of a kind that stands on one (`frontend/common`, `region_cell`) is any convex region
the geometry type allows (a box or a convex polyhedron): the cell's frame has its origin at the
region's centre (the box's own axes, else the world's), so two cells of one operator in two places
have one content id and one built field part; a face's own axes are its bounding rectangle's, its
grid cells the largest extent of any face over `n`.

A segment that crosses a body or a plane is a segment with more than
`numerics().region_corner_distance` of the region's scale inside it (or across the plane): one that
starts on a plane (an event's connection), ends on it or grazes it only has rounding's length there.

**The table** (`frontend/table`, class `TableCell`). A cell given only by its field part, on its own
bins (the entries of its region alone): no ray part, no source, no ability,
declaration FIELD_ONLY. Given as triplets `T[out, in]` on the own entries.

`express(entries)` puts it on the entries the assembly gave, BY AREA: an in-entry of a piece takes the column of its bin's in-entry of the same
square (the bin of a piece is its face and grid cell), and each value is shared among the pieces of
the out-entry's bin by their areas. So a column keeps its sum (the cut changes where the light goes,
not how much) and the table stays reciprocal (`T'[o', i'] nu(i') = T[o, i] nu(o') nu(i') / nu(o)`
and the same for the pair's partner).

A line that reaches the cell lands in its bins: the framework's ray part of a table
(`rays_from_field`) is given to it by the binder where a rays-only truth is wanted; with none, the
lamp side lays the line on the in-entry and the read reads the out-field.

**The premise of the area rule.** A cell that gives only a table on its own bins has declared that
its bins are the resolution of its light; where a contact cuts a bin (a wall standing on a floor of
the table), the re-expression puts light on the part of the bin that the contact covers, and that
light passes into the touching cell. No flag of the type tells the open part from the shared one.

**Measured** (the room whose floor, a diffuse slab, is tabulated on its own bins; read at e = 0.02
against the rays-only truth of the handmade room; K = 4; K = 2 and 4 give the same at n = 3): the
picture's mean is 10.3 %, 6.8 % and 3.9 % darker than the truth at n = 3, 6 and 12, and 3.6 %, 2.7 %
and 1.8 % of the solved light goes to the sink at n = 3, 6 and 12 (almost all of it through the
outer faces of the walls the covered light entered); the error falls with n in the room example
(`render_table`).

**The emitter** (`frontend/emitter`, class `EmitterCell`). A black body that is a source and nothing
else (ability SOURCE_ONLY, a zero operator, every line that enters is ended or meets the emission).

**The surface emitter.** A convex part of one face (a polygon in the face's coordinates) emits the
radiance `L` (a Lambert emitter, power `pi L A`); a line that enters the face at a point of the part
meets `L` times its weight (cosine, density `1 / A`), `emit` starts lines on the part by area with
the cosine law, `toward` draws a point by area, radiance `L` in front of it and 0 behind.

**The volume emitter.** Emission `j` (power per volume per sr) at every point, isotropic; the cell
is a black body whose own emission leaves it untouched: a camera line that enters finds `j` times
the chord it crosses (radiance `j l`), the light of other sources is absorbed, the lamp side's lines
start at points uniform in the volume (the tetrahedra of the centroid and each face's fan, the third
coordinate from a hash of the pair numbers: the type's two pairs cannot place a point of 3
dimensions) with isotropic directions, power `4 pi j V`.

`toward` draws a point by area on the faces that face the point (a face by the cumulative area, then
the fan's point), radiance `j` times the chord from there, density
`1 / (the area facing the point)`; both are the same light (`4 pi j V` leaves the surface as
`j l cos`, Cauchy), and a connected line does not count the emission it meets (the connection took
it).

**The field form** of the emission (the source's right-hand side on the out-entries of the cell) is
given by `callbacks.express_source` on the entries the cell is bound to, with the ability
SOURCE_FIELD (`source.field` stays empty on the cell as made): by out-entry `o`, for the surface
emitter exactly `S[o] = L area(piece(o) inside the part) pi / K^2`, 0 off the part; for the volume
emitter the integral over the piece and the square of `j l(y, w) cos(t) dw dA` (`l` the chord of the
line from `y` against `w` inside the region), by a lattice of `m^2` points of the piece by `m^2`
directions of the square (`m`, `form_side`, an argument of the kind), which sums to `4 pi j V` up to
the lattice (error 0.0090, 0.0068, 0.0025 at m = 3, 6, 12 on a box: the measured error of the
lattice).

`legal()` holds the form to the lines' tally (`source_forms`).

The lamp side's ledger by the lines: emitted = the power to rounding; by the field form: emitted =
the form's own sum to rounding.

Every light of a source enters the solve exactly once (as field on the exits where it emits, or as
its rows by lines: the two shares of one exit add to the whole; 6.6); the read takes every source
with `toward` at an event the weight is pushed through, whatever form its light enters the solve by
(7.1).

**The formula kind** (`frontend/formula`, 5.5). The triangle kind's cell, for every surface material
it has and every region without a medium, with its field part given by the formula (EXT-SYS),
(MATFORM): the patches' leaving light as the cell's private unknowns, the four tables and the
material's matrix from one set of lines made on the in-entries, the cell's answers writing the
density part of a response as a row and keeping its branches as lines. The scenes' builder gives it
to every region it accepts (5.5).

**The analytic kind** (`frontend/analytic`, class `AnalyticCell`). A plane or a sphere in a region,
traced exactly; RAYS_ONLY (the framework builds the field part).

A material of the scene gives the law through the pure functions of `material/`: Lambert (smoothing:
an event with no row and no ray line; `line(h, 0, u)` is the cosine draw with weight `rho`, `kernel`
is `rho cos / pi`), a mirror (sharp: the cell follows it, a PASS along the reflection with weight
`k` from the meeting point, no event), the glTF metallic-roughness surface (smoothing: `line` is
`rough_sample`, `kernel` is `rough_response` times the cosine; the technique's number is a hash of
the draw's own numbers). A material that emits or has a texture is refused.

A plane lying in a face of the region (`in_face`) is decided by the face, not by a distance: a line
that enters the face meets the front at distance 0, one that reaches it from inside meets its back
and ends (a one-sided plane absorbs there); a plane inside meets the front or the back by the sign
of `d . n`.

A sphere is mirror, Lambert, rough or glass (index `nu`): the smooth dielectric is an event with no
row and two ray lines, the reflected line (weight `F`, the unpolarised Fresnel reflectance) and the
line that leaves after the refractions (every chord meets the surface at the same incidence, so
every internal reflection has weight `F` and the `h`-th exit `(1 - F)^2 F^(h-1)`, to `H` exits,
`F^H` at most `sharp_chain_cut_weight`; the exit is drawn with the probability of its weight and the
line carries the weight of all `H`), and the field law a line of weight 0. The weights are of the
basic radiance `L / nu^2`: entering and leaving cancel the index.

## 5.4 The first kind on the unified cell (`frontend/triangles/region/triangle_region.hpp`)

One region of a scene, the triangles it owns (ownership, 2) and their materials; one method produces
the unified cell. The cell's frame is the world translated to the region's centre (a rigid
placement: a region moved as a whole is only solved again); its geometry is the region's faces (the
rectangle and polygon of each face, its own axes, the grid of section 3 by the cell's `n` and its
`K`, the blocked set of the closed meshes' cross-section, the in-plane footprint: the owned
pieces that lie in a face, and the cuts: the owned one-sided triangles crossed with each face's plane).

- **The tracing** (private to the kind: a tree over the pieces that lie in no face). A line
  that enters by a face at a point a surface lying in that face holds meets its front at
  distance 0; otherwise, and for a line that starts inside or leaves an event, the first
  surface for `t > 0` strictly is met, the plane of the surface it leaves left out (no ray is
  moved off a surface); a line that reaches a face holding such a surface from inside meets its
  back; the back of a one-sided surface absorbs (`ENDED`). A line that leaves an event of a
  surface lying in a face leaves by that face at once. Nothing else is a pass.
- **The event** (`EVENT`): the handle names the piece, the side met, the point (two
  barycentric coordinates) and the arrival (two components in the triangle's plane as 32-bit
  fixed point); `value` is the emission seen (weight times the material's emitted radiance, on
  the side met); the visibility record is the point, the normal of the side and the piece. The
  event writes **no row**: what leaves a surface inside a region, over the region's faces, is
  the cell's whole walk, which only its lines realise (5.1: the line of the cell's row is then the
  realisation of the row; the lamp side follows it). The surface's law gives the lines, by the
  functions of `material/`:
  - *Lambert*: `n = 0`; the line of the cell's row is the cosine draw about the side met, weight
    `rho`; the kernel is `rho cos / pi`.
  - *mirror*: `n = 1`; the ray line is the reflected direction, weight `rho`; the line of the cell's row
    has weight 0; the kernel is 0.
  - *metallic-roughness* (13.1): `n = 1`. The smooth part of the law is its diffuse base (the
    dielectric layer's coupling, `f_d`); every other term (the single-scattering specular, the
    multiple scattering) is the sharp part. The line of the cell's row is the cosine draw with weight
    `pi f_d`, and the kernel is `f_d cos`; the ray line is the law's own mixture draw with
    weight `(f - f_d) cos / p`. The two forms sum to the law. `f_d` is made of the law itself:
    `f` is linear in `metallic`, and at `metallic = 0` the only term that depends on the base
    colour `c` is the diffuse base, linear in `c`, so `f_d = (1 - metallic) (f(metallic = 0, c)
    - f(metallic = 0, c = 0))`.
  - *smooth dielectric* (13.2): `n = 2`, no line of the cell's row (weight 0), no kernel. A surface of a
    closed mesh is met from both sides (a dielectric's pieces are two-sided in the cell): the
    front is the outside (indices 1 and `n`), the back the inside (`n` and 1). The ray lines are
    the reflection (weight `F`, untinted) and the refraction (weight `(1 - F) sqrt(c)`, times the
    factor `(n_i / n_t)^2` for a line that carries radiance, the handle keeps what it carries;
    0 beyond the critical angle: one line), both times the body's Beer-Lambert factor over the
    length travelled inside (the handle keeps it: the distance of the answer). The refracted
    line goes on inside the closed mesh to its next interface, an event of the same cell
    (a surface lying in a face lets the line into the region). Light that goes through the
    body is KEPT in the builder's table.
  - *frosted dielectric* (13.3): `n = 1`, the line of the cell's row weight 0, no kernel: the ray line
    is the law's own draw (a visible normal, then the reflection by Fresnel's probability or the
    transmission) with its weight, times the volume inside. A smooth or a frosted surface is
    opaque to a shadow segment (`transmit`): the light through a body is found by the lines.
  The kernel is the part of the response that is the line of the cell's row only: the ray lines
  count the emission they meet (the classical rule of 11), so a connection must not count it too.
  The base colour is the scene's (`base_colour`: the texture at the point).

- **A medium in the region** (13): the scene's medium of the region fills the cell. A line flies the
  free distance the law draws for its own key (the line's key, start and direction); where the
  flight ends before the line's first surface or its exit the line is cut by the medium: the
  scattering is an event (as the medium kind makes it for a region of no triangle): a lobe sharper
  than a direction square (half-power solid angle below `2 pi / K^2`) is one ray line (the whole
  phase function) with the line of the cell's row weight 0 and no kernel; any other is the line of
  the cell's row (the phase function, weight albedo) with its kernel; the collision's emission is
  the event's value. A line that reaches the surface or the exit first goes on unchanged (the
  transmittance is its chance), and `transmit` multiplies the segment's transmittance over its
  length inside the region.
  - A closed solid that transmits displaces the medium (`region_solids.{hpp,cpp}`), by the rule of
    7.1 and of the path tracer (13): the flight's distance and the segment's length are what lies
    outside such solids. They are taken whole from the scene, not as the pieces of the region, so a
    solid that a face cuts and one that a line crosses without a surface in this region are known
    too.
  - The handle of a scattering holds the point and the arrival; its top bit tells it from a
    surface's.

- **The medium's emission** (`region_emission.{hpp,cpp}`). A collision emits `Le` into every
  direction (13), so a unit of volume emits `sigma Le` per unit solid angle, and the region's volume
  `V` has the power `4 pi sigma V Le`. It is a part of the cell's source, in the ray form: a point
  uniform in the region outside every closed solid, one that does not transmit too (`V` is the
  volume left: the region's less that of each solid inside it, by tetrahedra cut at the faces; the
  density is proportional to the emission, which is one number in a homogeneous medium), a direction
  uniform on the sphere, the weight the power over the lines.
  - Lines are shared between the surfaces and the medium by their powers. The line starts INSIDE and
    is answered as every line is: the cell's own medium absorbs and scatters it and the cell's
    surfaces stop it on its way out.
  - **The two halves of this light.** What a line of the read meets of it straight (from the camera,
    from an event, or after a mirror) is the value of the collision it ends in, or passes, there;
    what a surface reflected or a medium scattered of it, at least once, is in the solve, which
    these lines feed. A line of the source is, like a lamp's, light before any response until its
    first broad event, so Flight leaves its first flight out of `C` and finds it by its line (`T`).
    No connection knows of it: it would be counted twice.

- **The kernel's segment** leaves the cell by the face the line reaches, unless the target lies
  strictly inside the region. **`transmit`** is blocked by a surface the segment strictly
  crosses; a surface whose plane holds the segment's start or its end is the one it starts or
  ends on, and does not block; a surface lying in a face blocks where the segment enters (its
  front) or leaves (its back) by that face.

### The source of the kind

The emissive pieces with a smooth (Lambert) law, the front side. `emit` draws an emitter by its
power, a point on it uniform in area and a direction with density `cos / pi`; weight power over
(lines times the emitter's share). A piece in a face starts on it; any other leaves its own surface
(start `LEAVE`, the handle of the emitter's event).

**The chance of an emitter.** `toward` draws an emitter by its radiance times the solid angle it
subtends at the point, and a point uniform in that solid angle (solid-angle measure: bounded however
close the emitter is); so the density is the emitter's radiance over the sum of radiance times solid
angle, and an emitter turned away is never drawn.

By power, the piece that fills the view of a wall just under a glowing bar is drawn one time in
twelve and then counts twelvefold: one draw scatters by 1.0 to 1.2 of the value, against .4. Of more
than 32 emitters, up to 32768, a group is drawn first and then an emitter in it as above.

**Many emitters.** The groups are the branches of a tree over the emitters, of at most 32 each; the
weight of one is an estimate of the same light, its sum of radiance times area over the squared
distance (not below its own radius), times the largest cosine that the cone of its normals allows
toward the point; it is 0 only where all of the group is turned away. An estimate that is off costs
scatter, never the mean: the density is the chance of the group times that within it.

Of still more one is drawn by its power, density 0 where the point is not in front.

**The solid angle** is Van Oosterom and Strackee's with the triple product of the three unit vectors
taken as `h / (|d0| |d1| |d2|)`, `h` the determinant of the corner's edges against the point (not a
cross product of nearly parallel unit vectors: its absolute error `eps` would swamp a small solid
angle): a relative error of a few `eps` at every size, so the reported density `share / omega` is
right in single precision for the lamp's small far pieces.

A mirror that emits is met by lines only (11): its emission is the value of its event, it is no
source.

### The certificate of the source (`Source::toward_complete`)

The cell declares that the reachable part of its `toward` represents exactly once all and only the
SURFACE emission a straight line can meet in the cell (the emission in `EVENT.value`), with the same
support, sides, coverage and radiance. A line meets the emission of a piece at its event:
`surface_cover(piece, point, side) x weight x emitted`, for a material of any kind, from the front
always and from the back where the cell's piece is met from behind and the parent triangle is
two-sided; the source draws the Lambert pieces of emission above 0, one emitter a piece and a side,
with the material's radiance times the content's coverage function at the drawn point (the function
`surface_cover` calls), over the whole triangle seen from a receiver strictly in front of the side.

The cell gives the certificate exactly when it can prove that from its own content
(region_emitters.hpp, `toward_gap_of`): it does not when a piece that emits is a
mirror, a rough, a glass or a frosted surface (its emission is the value of its event and no
emitter), when a channel of an emission is negative, when a medium of the region emits (a collision
puts volume emission in the value), when the sides differ (the list holds a back emitter exactly
where the line meets the back: a two-sided surface in no face, or lying in a face with no cell
across its other side and partly covered; where the other side is owned across the line leaves at
the face, the back is not met here and the sides agree), when a radiance, an area, a corner or the
coverage of an emitter is not the piece's, or when a piece is drawn twice or not at all; a mirror
that does not emit, a covered surface that does not emit and any number of non-emitting surfaces are
no reason.

It does not say that the connection is visible, nor anything of other cells: a cell without an
emitting piece has no source and no certificate.

**The points of a certified source at a line that goes on** (the key `gs`, default 1): a line that
goes on from an event takes each source that has the certificate by one point of `toward`, drawn by
the line's key and weighted by its density, with the line's own share of that light taken away.

With `gs` > 1 the point is the first of a lattice of `gs x gs` points, the lattice of the
connections' points (`lattice_point`) turned by the keyed draw on the torus, each point uniform and
the mean of their terms unbiased; with 1 it is the keyed draw itself.

### The event's state (`TriangleRegion::Parts::event`)

Every entry of the kind that takes a handle (`line`, `kernel`, `line_kernel`,
the lobe's budget, the event's place, the lobe's kernel and bound) reads the surface that
`met_surface` builds from the handle (the texture reads, the base colour, the coverage, the coat,
the shading normal, the frames) and, for a metallic-roughness surface, the law prepared for its
viewer (13.1, "The law prepared"): made ONCE for an event and kept by a one-entry memo per thread
(no sharing, no lock), keyed by the region's serial (a process-wide counter: never reused, whatever
the addresses), the handle's four words (all `met_surface` reads of it) and the four numerics the
state reads (the shading normal's three and `rough_alpha_min`).

A hit returns the state a miss built from the same inputs: the same values made once, stored, looked
up; nothing is approximated, and no value depends on whether the memo hit.

### The bound of the source's proposal density

`Source::toward_density_lower(x)`, optional and given with `toward_complete` only, is what the share between a
lobe's line and a connection reads: a lower bound, per unit solid angle at `x`, of the density `toward(x, u)`
reports, `share_k(x) / omega_k(x)` (the emitter's chance over the solid angle it subtends at `x`, the numbers
`toward` has), the least over the emitters that `x` is strictly in front of: the others are drawn with no
point and emit nothing toward `x` (the certificate's support).
- Up to 32 emitters it is the least radiance over the sum of radiance times solid angle (less
  `64 eps` of it).
- Up to 32768 the least over the groups of the least radiance times `max(d^2 / r^2, E / (2 pi R))`,
  over the sum of the estimates `E` (`d` the distance to the group's box, `r` that to its centre as
  the estimate takes it, `R` its sum of radiance): what the group gives is at most `E r^2 / d^2` and
  at most `2 pi R`, and `E` is its chance times that sum.
- More, a best-first refinement over a tree of the emitters (a node's bound `max(least share / (2 pi
  (1 + 8 eps) + eps / 100), 1 / ((1 + 8 eps) / (least share per area x r^2) + (eps / 100) / least
  share))`, `r` the distance from `x` to the node's box; the reported solid angle taken within a
  relative `8 eps` and an absolute `eps / 100` of the true one, the largest errors measured of the
  formula of the source above being 1.1 `eps` and 8e-4 `eps`), the node of the least bound replaced
  by its children and a leaf by its emitters' exact values, at most 48 times: the answer is the
  least bound then left and is exact once it is an emitter's own.
- 0 where it is not proved (`x` not finite, an emitter that `x` is in front of with no solid angle).

### What the kind does not give

- **The field part.** The framework's builder makes it from the ray part (declaration: rays only;
  the content id is a hash of every number that decides the ray part, so regions of equal content
  and geometry are built once). No closed form is made.
- **As a source** : a mirror emitter, a rough or a transmitting surface that emits (the emission of
  such a surface is the value of its event only; the cell then gives no certificate).

### The budget of a lobe (what the formula kind reads: `LobeBudgetFn`, `surface_lobe`)

The response at an arrival is a measure over the leaving directions: exact BRANCHES (a mirror's
line, a smooth interface's two lines, a covered surface's pass) and density LOBES (a Lambert
surface's cosine draw, the metallic-roughness law's reflected part and its diffuse base). A lobe has
a flux BUDGET `A` per channel, the albedo of that part at the arrival, and the branches' weights and
the budgets add to at most 1 in every channel algebraically (the response is passive at the arrival
that made it).

A BUDGET IS THE LAW'S OWN INTEGRAL of that part of `f cos` over the directions, never a bound of it
(a bound outside the integral puts the difference into the field: light the law does not have).
- For a Lambert surface `A = a rho` (`a` the coverage), for the metallic-roughness law the albedos
  of the law's terms at `cos_o` (`rough_budgets`: reflected = the single-scattering reflections plus
  their multiple scattering, diffuse = the base under the layer; their sum is `rough_albedo`), for
  the clear coat's lobe `a k E_c(mu_o)` and for each lobe of the base under the coat the integral
  with the coat's attenuation `1 - k max(E_c(mu_o), E_c(mu_i))` INSIDE it (13.6:
  `rough_budgets_coated`, `lambert_coated_retained`), for the frosted dielectric's draw the albedo
  of its reflections and refractions (13.3: `rough_dielectric_budget`, times the volume and the base
  colour's square root of the form the line carries).
- A branch (a mirror, a smooth interface, the pass) has its own weight and no budget.
- Every lobe the kind meets has its integral in closed or tabulated form; the one place a budget is
  the table's estimate CAPPED by the bound is the base under a coat where the coat's lobe and the
  base's budgets would add to more than 1 by the tables' interpolation (by 4e-5 at most, a white
  metal under a full coat at a grazing arrival: `rough_budgets_coated` scales the base's two budgets
  to the room the coat leaves).

**The tables.** The budgets of the reflections are the tables' own (A1, A5 and, under a coat, M1 and
M5 of 13.6, made once and looked up): against a fine quadrature of the law itself (`bfine`) they
agree to 3e-5 for every lobe that depends on `mu_i` alone and to the tables' own error, 2.4e-3 at
most, for the reflections, which the plain law has too. The tables of 13.1 give, for the
metallic-roughness law, `0 <= A5 <= A1 <= 1` (means of one set of draws with the same non-negative
weights, interpolated with the same weights) and `F_ms <= 1`, so that `E + c (1 - E) <= 1`.

**The draws give the direction only.** The law's draws of a lobe (the lattice of `l_u x l_u`
numbers) estimate only the lobe's conditional DIRECTION distribution: the stored weight of draw `k`
is `A v_k / sum_j v_j` (`v` the law's weight of the draw before a draw the shading normal drops is
zeroed), the same definition whether the raw estimate is above or below `A`.
- A dropped draw keeps its share in the sum and carries nothing (flux the law absorbs).
- A lobe with a budget and no draw of weight (a zero denominator) books its budget as the material's
  quadrature LOSS and puts nothing on a direction.

**Wide or narrow**: a lobe is wide or narrow only by the form that carries it, never by its energy:
the narrow lobe's lines the cell sends (`lattice_line`) have the same total `A` as the table saw, a
different shift of the lattice changes the direction distribution only.

**A line with no budget.** A line the law gives no budget for (a branch, the straight line of a
covered surface) keeps its own weight; a line of WEIGHT 0 (the field-law line of a mirror, of glass
and of the frosted dielectric: their response is their branches or their one lobe) has the known
budget 0, so that every arrival of the cell is known whole and falls under the arrival's passivity
test and the lobe rows of the accounts.

**Three accounts, apart.** The lattice's EXCESS and SHORTFALL (the raw estimate's mean against `A`,
both signs, per channel: a diagnostic of the quadrature, not light, in no energy ledger); the
material's quadrature LOSS (a legal budget no representable direction carried: no draw weight, or a
direction that no square of its patch holds); the flux absorbed (1 minus the branches and the
budgets, and the dropped draws); `represented + loss + dropped = branches + budgets` per arrival and
channel, tested.

## 5.5 The cell in its mathematical form (`frontend/formula`)

The kind whose operator is given by the FORMULA of the formulation, (EXT-SYS) and (MATFORM), where
the first kind (5.2) estimates its field part by walking lines through events and draws. It is a
legal operator beside the line-built one; the two differ by the classes of (ERR) and that difference
is expected, not repaired.

It takes every surface material the triangle kind has (diffuse, textured, the metallic-roughness
surface, the mirror, the smooth and the frosted dielectric, opacity masked and blended, the clear
coat, shading normals and normal maps, emitters). It takes a region filled by a homogeneous medium
too, by (VOL) of formulation 9.5 (below); it refuses only a medium that emits, which 9.5 does not
treat, and says so (that region stays with the line-built kind).

The scenes' builder (`unified_scene`) gives this kind to every region it accepts;
`KindChoice::formula = false` (the programs' key `kind=lines`) forces the line-built kind for a
side-by-side run.

### What it is made over

The line-built cell of the same region, taken whole: its geometry, its abilities, `kernel` and
`transmit`, its source's ray form and (below) its `answer` and `line`. The field part is given
beside it by `callbacks.express`.

**Its source.** The declaration is BOTH, and the source: where every surface that emits is a uniform
side and the cell sends no light on by lines (no BRANCH: a mirror, the smooth dielectric, a clear
coat, the straight pass of a partly covered surface; no NARROW lobe: a lobe whose projected solid
angle is below the square's, the cell's own test of 5.5 I, a metal of roughness .2 or less is narrow
at K = 4, .3 and over wide) the emitters are declared as regular PENCILS (a source is regular
pencils wherever it can declare them, 6.6).

**The emitters as pencils.** Each emitting triangle piece of the cell carries `p x p` points (the
centres of the `p^2` congruent triangles of the piece's edge subdivision; the cell declares the
least count `FormulaCounts::emitter_points` and keeps, for the piece, a generator of its points at
any count, `Source::emitter_groups`, and the back end sets `p` from what the piece's own pilot
raster sees, 7.2), each a HEMISPHERE pencil (`SourcePencil::Shape::HEMISPHERE`; a two-sided triangle
whose back is this cell's is two pieces, the back with its own normal, by the condition of the
emitters' lines: its raster covers the upper hemisphere about the piece's front normal exactly, to
the horizon, as one whole face of the direction cube about the normal and four half faces (7.2),
nothing below the horizon) with the cosine law `law(c) = c` and the radiant intensity `L_e a` (`a`
the area the point stands for: a Lambert point), its power exactly `pi L_e a` (nothing is left out
at the horizon) and its `spacing` (the mean edge of the piece over `p`: the width of the emitter the
point stands for). The pencils are in the cell's frame; the lamp end's maps take them by its raster,
the first hits are written as rows by this kind's answers, and the read looks the maps up at a row
event, summing over the pencils; `emitter_points` is the quality parameter of the emitter's penumbra
(`p x p` hard shadows a piece laid over one another, each exact by point). The ray form of the
emitters (`emit`, the tally's) stays whole.

**Where no emitter is declared.** An emitter that is not a uniform side (a texture, squares, a
partly covered surface) is not declared: the cell's emitters keep their lines. Nor is an emitter in
a cell that sends any light on by lines (a branch, or a narrow lobe, asked of each material that has
a law of lobes at every one of the K x K squares of directions an arrival comes from, nine points of
the square, by a probe from above a piece of the material along each: the table's own lines fall
anywhere in a square, and a lobe narrows toward the grazing, so that a metal of roughness .3 is wide
along its normal and narrow at the outer squares at K = 4), and such a cell has no field form of its
source (no `express_source`, no emission on the private unknowns) and asks for its rays
(`Declaration::source` RAYS, 5.1).

A branch is a delta in direction and a narrow lobe is nearly one, the matrix B holds a surface's
response as its bin average over the K x K squares of directions, and light that meets a branch
inside its own cell passes it as that average (a clear pane sent the light of the lamp under it by
80 % to the bottom face and 120 to 140 % to the sides, a pane of index 1.5 sent the light to a few
directions only: the floor under it read 1.7 times the path tracer's, and as K went from 2 to 12 the
same read swung from .2 to 1.8 times it), whereas the cell's answers follow the branch exactly. The
lamp's light is then carried by the lines of its `emit` through the cell's answers, once.

The table has the last word: where any line of an in-entry's first event went on as a line
(`first_rays` above 0, at whatever point and direction the table's lines fell) the form on the
private unknowns is not given, whatever the probe found, so that a form on the private unknowns and
a first ray are never in one cell.

A branch in a cell of its own, the lamp in another, is as before: the light enters it by an
in-entry, where a branch is a line of the first rays.

**How the lamp's light enters the solve**: the pencils and the emitter groups are ALWAYS declared
(the read's maps are one pencil a face bin of the lamp); the emitters' light `L_e pi A` is also the
`e` of the leaving unknown of its patch in (EXT-SYS) (the field form, `express_source`), and `emit`
is the ray form; the declaration states no preference (`Declaration::source` is NO_PREFERENCE), how
the lamp's light enters the solve is the lamp end's.

A side's own emission is never arrival: the arrival product takes the cell's own emission vector off
the right-hand side (F).

A line the cell does not meet leaves its region as it entered (the ability PASSES_UNCHANGED of the
line-built cell is kept, unless a medium fills the region, when the region is not this kind's); the
declaration's `lines_a_entry` is the lines an entry of the part is made with, `l_p^2 l_d^2`.

### States (the kind's own representation)

The in-entries and out-entries are the assembly's.

**A patch** is a connected piece of the content's surface, one side, cut by the cell's own lattice,
which depends on nothing but the cell: the planes of its faces' position grids (a face's grid lines,
each carried through the region along the face's normal; equal planes once); a surface that lies in
a face is cut by that face's pieces (the entries' pieces). Fragments of one lattice box (of one
entry piece), one side and one material that share an edge of positive length, and whose normals
differ by less than the angle whose cap holds one direction square (`sin = 1 / K`: a crease sharper
than that is a crease of the surface), are one patch.

**A patch never wraps.** From facet to facet a round body has no crease, so its fragments are joined
only where their normals look through one side of the cube of the cell's axes too (the largest
component and its sign; on an edge or a corner of the cube, two components within
`numerics().cube_edge` of each other, the first in the order x, y, z, never by rounding). All
fragments of a patch then look the way its own normal does.

The cube is the cell's, so the patches turn with the cell. A connected surface, over which a
reconstruction goes, still follows the crease alone: the body stays one surface.

**Slivers.** A part of a clip by a lattice plane whose area is a sliver of its triangle's
(`owned_sliver`: below the rounding of the area it is part of) is no fragment of its own: the
polygon stays whole with its larger part (a plane through a corner makes no state of a vanishing
measure, whose exact measure no line could reproduce); a point of the piece that no fragment holds
by its signs is held by the nearest fragment of the piece.

The sweep that finds the fragments sharing an edge stops at the largest reach any pair of its group
can have, never at the reach of the pair in hand.

A PATCH whose area is below `numerics().patch_sliver_share` of its largest neighbour's (a neighbour
that shares an edge with it on one side of one material and looks through the same side of the cube,
within one part of a face's entry pieces: never across a part's border or a contact line) is merged
into that neighbour, the smallest first: the cut by the lattice planes of every face and by the
entry pieces leaves patches of 1 to 10 % of their neighbours' area, which have a full patch's reach
over a small part of it.

**The states of a patch side.** A patch side has ARRIVING states and LEAVING states: the `K x K`
direction squares of its own frame (`m` the area-weighted mean normal on its side; the tangents are
those of the triangle its first fragment lies on, except for a patch in a plane of several triangles
of the cell (a quad cut by its diagonal), whose tangent is the projection of the cell's axis the
normal is farthest from: the squares of a flat surface are the surface's, not its triangles', so
that two faces that are mirror images have tables that are) for each; where the side's whole
response is uniform in direction (a plain Lambert surface or emitter: no shading normal, no coat, no
opacity) each is ONE number (the flux that leaves it; the light that reaches it). An arriving state
and the leaving state of its square are each other's reverse.

The back side of a one-sided surface is no patch: it absorbs (the SINK); a surface lying in a face
looks out of it and is its front side only; a direction no square of a patch's frame holds (below
its mean horizon) is the sink.

### A. One set of lines for the whole cell (TAU)

`tau_ds = nu{r in s : Psi(r) in d} / nu(s)` is a measure of lines, and a line that joins `s` to `d`
also joins `d` to `s`.

**The lines** are made ONLY on the in-entries (`formula_tau.cpp`): `l_p x l_p` positions on a piece
(each triangle of the piece's fan its own lattice by the area-preserving map, its count in
proportion to its share of the piece's area, never fewer than one; a piece that holds a surface
lying in the face is cut into the polygon of each such surface in it and the rest, each its own fan,
so that every patch of the piece has lines and the piece's weights still sum to its measure) x
`l_d x l_d` directions of the square, a fixed irrational shift of each lattice point so that no line
runs along an edge (regular, no random number); a line's weight is the entry's measure over its
lines.

**The segments.** Each is carried straight through the WHOLE cell with ALL its crossings of the
content (a tree over the content that lies in no face, the surface lying in a face at the entry, the
region's exit). Every gap in which light can travel (free space, and the inside of a transmitting
solid; never inside opaque matter: a closed mesh none of whose surfaces transmits, found by counting
the front and back crossings of its meshes) is ONE segment joining the far side of the crossing
before it to the near side of the crossing after it (an in-entry or a leaving state, an arriving
state or an out-entry, the SINK); a crossing of a partly covered surface counts only where the
kind's own answer meets the surface there (a hole is no crossing).

**The sums.** A segment from `s` to `d` adds its weight to `G[d, s]` and, reversed, to `G[s', d']`;
a segment with an end in the sink adds only to the other end's column. Then
`nu_hat(s) = sum_d G[d, s]` (the sink's share included) and `tau[d <- s] = G[d, s] / nu_hat(s)`:
every column sums to 1 exactly with the sink, and the table is exactly reciprocal in the
quadrature's OWN measure `nu_hat` (no clamp, no renormalisation).

**Four blocks.** `S_x` (in-entry to arriving state), `S_z` (leaving state to arriving state), `E_x`
(in-entry to out-entry: free passage), `E_z` (leaving state to out-entry: the out-entry's square is
the segment's direction at the face).

The error is the class `quadrature` of (ERR); `nu_hat` differs from the entry's own measure by it,
and the difference is printed.

### C. The material's matrix B is the bin average of the whole response, made by the same lines

A response at a point is a measure over the leaving directions: a part with a density (a diffuse
term, a rough lobe, scattering through a frosted interface) and a finite set of BRANCHES (a mirror's
reflection, a smooth interface's two lines, the straight pass of a hole or of a blended surface, the
coat's own reflection). This is the decomposition of the measure itself: a line of the triangle
kind's event is a branch when two different numbers of the law give it the same direction
(`formula_law.cpp`), and nothing is named by material.

**How it is added up.** `B[k' <- k]` of a patch side is accumulated at the lines' own crossings:
each arrival (point `p`, the arriving square `k`, the line's weight; at both ends of every segment
that ends at a patch) asks the triangle kind's own law at `p` (its `line`, through the event the
kind's own `answer` gives) for its leaving lines on a regular lattice `l_u x l_u` of the law's
numbers (the density part) and for its branches; each leaving line adds its weight to the leaving
state of the side it leaves by (a transmitted line to the other side's states) and of the square it
leaves in, and the sum is divided by the weight that arrived in `k`.

**Two kinds of arrival, apart.** `B_x` for the light that comes from the in-entries (`S_x`), the
response's DENSITY part only, and `B_z` for the light that comes from inside the cell (`S_z`, the
boxes' included), the whole response. This is the cell's own split of its operator for light that
arrives as field (9.1: R² the branches, F² the density): the frame carries R² by the entry relation
G, which follows the cell's own answers (their branch lines) from every in-entry, so the branches of
the light that enters must not be in the blocks too (measured: with every branch in `B` the solved
out-flux of glass_ball stood 14 %, of blog_contract_room 29 % and of blog_swap_room's mirror 4.5 %
above the particles', the double count); light that starts inside the cell has no relation and its
branches are in the field.

**A uniform side** has for `B` one number, the patch's own reflectance (`Patch::rho`): the mean of
its base colour over its open surface, at `OWN_POINTS` points of the patch itself, in which no line
has a part. With one line a side the few points that the lines happen to meet give it with 3.0 % rms
error (`reading_room`, by area) and 1.7 % (`arcade`), blotches from patch to patch; 1,024 points of
its own give it to some hundredths of a per cent, and cost only reads of the texture.

A point on which a solid stands (a leg's foot in the middle of a floor's patch) sends nothing and is
left out: rays from just above the surface ask whether they leave more solids than they enter
(`formula_matter.hpp`), and only on a patch in whose box the surface of another shell ends; anywhere
else all points are open or none is. A sheet that is no closed solid, pressed on the surface, is not
seen by this.

**A side with a law.** Textures, normal maps and shading normals are sampled where the lines cross,
and a column of `B` sums to the mean albedo of what arrived; inside a dielectric the tables are in
flux, only the line measure and the law's weights enter.

### D. The operator, given in its factors

(EXT-SYS) is the document's own discrete form: the patches' leaving light is a set of PRIVATE
UNKNOWNS that stay in the solve (`Ability::PRIVATE_UNKNOWNS`), `z = e + B (S_z z + S_x x)`,
`y = E_z z + E_x x`: the blocks are `in -> private = B S_x`, `private -> private = B S_z`,
`private -> out = E_z` (all MIXED: scattered light) and `in -> out = E_x` (KEPT: free passage), `B`
applied to the columns of the tables. Nothing is multiplied out, no inverse is stored: the loop's
fixed point is (MATFORM)'s `M^h x + s^h`. The stored values are the factors' non-zeros.

The part declares its quadrature (`FieldPart::quadrature`): `nu_hat` of every in-entry and of every
private unknown, in which the blocks between entries, and the private blocks of a cell whose sides
are all uniform (`B` is then the albedo, a diagonal), are reciprocal to rounding; the private blocks
of a cell with a side of squares carry the law's `B` folded in, their reciprocity is the law's and
`legal()` does not hold them to the measure (`private_blocks_by_law`).

The emitters' flux (`L_e pi A` on a uniform emitting side) is the field form of the source (ability
`SOURCE_FIELD`).

### E. The cell's answer to a line that carries light (9.1)

A line that meets nothing is a pass, as the line-built kind gives it. A line that meets the content
at `p` is met by the triangle kind's own law at exactly `p`.
- The BRANCHES of the response go on as the answer's lines with their weights (a line through a
  mirror, a lens or a hole stays a line).
- The part with a density is written into the field there, as a row on the patch's private unknowns:
  for a uniform side its one unknown with the weight `rho(p)` (the albedo at the point itself,
  texture included); for a side of squares the density part's regular lattice of the law's numbers,
  each leaving line's weight on the leaving state of the side and square it leaves in.

No walk inside the cell, no draw.

A rays-only truth that follows the answer's lines is given, after the branches, ONE line that draws
the density part (one of its lines by the first number, with the weight of all of them): the whole
response is followed.

The source keeps its ray form; its field form (`SOURCE_FIELD`) is the emitters' flux on the private
set, which the lamp end lays as the right-hand side by default (6.6: an area lamp is its field
form); the field form is the emission as it leaves the patch and the ray form is the same light by
lines, so the light enters the solve exactly once, by the one form the source's cell is carried by
(the comparison setting `sources=rays` takes the ray form).

### F. What the cell gives the read (9.3)

After the solve (a callback after it) named products on the patches' ARRIVING states, as irradiance
(flux over the measure of the patch's unknown, `Patch::measure`: the patch's AREA, the tables'
basis; only under `deposit=weights`, a comparison value that mixes in a second basis, the integral
of its weight over the surface; a state's own share of it).

**The whole arrival, `arrival_field`.** It is the WHOLE arrival at the state, each light once: the
flux the field carries to it (the solved in-fluxes by `S_x` and the solved leaving fluxes by `S_z`,
with the correction, once) and the light that ARRIVED by lines, RECORDED where it was laid and not
recovered from a deposit by a division.

Wherever the cell writes a row for a line that carries light (an event's density part on a uniform
side, a medium's collision in a box of one state) it also calls `Receiver::add_incident` on the same
unknown with the light that arrives there before the response (the row's weight without the albedo
or the kernel's reflectance), from the same list of (patch, share) as the row, so the two follow one
distribution over the patches whatever the deposit's setting is; the lamp side's receiver
accumulates it beside the right-hand side (taken back by the event's share exactly as the row is:
the lamp's first events and the later events of continued lines; the lamp is the solve's initial
value) and the relation's landing has its twin, and both reach the callback by the cell's private
unknowns (`CellVectors::incident`, `relation_incident`), neither holding the correction's source (the
field's arrival has it) nor any emission (an emission leaves a side and is never incident). The
arrival is that sum over the measure of the patch's unknown: nothing is divided, so a channel with
albedo 0 has a known arrival like any other.

The solved field holds all the light: the read takes nothing beside this product at an event it
reads from the field (no map, no connection, no deposit product).

**A side of squares.** A side of squares has no arrival recoverable from a flux on its leaving
directions: its laid light (the right-hand side and the relation's landing on its leaving states) is
leaving light, the product `leaving_landed` (radiance by leaving unknown, the flux over the patch's
area and the square's projected solid angle). A side of squares' row is after the law on its leaving
states: it has no incident light.

**The answer to a line that carries radiance.** The cell's answer to a line that carries RADIANCE
and meets the content at `p`: its emission as the value, the branches as lines, the visibility
record and `kernel` as the triangle kind gives them (the density part only), and for the density
part a ROW on `arrival_field`: the weight of each lattice draw of the law toward its square, times
the RECONSTRUCTION at `p`.

On a surface patch the reconstruction is the patch's own mean and slope (H, "A surface patch is read by
itself"). On a box of a medium it is a convex combination over the box and its neighbours:

The weights are `w_r = (1 - d_r^2 / R_r^2)^2` for `d_r < R_r`, `d_r` the distance of `p` to the
box's area centroid and the weight non-zero inside an ellipse whose semi-axes are twice the patch's
own half-size along its two axes (`d_r / R_r` the distance in those units), normalised. They are
non-negative, summing to one, continuous across the boxes' borders and keeping a constant a
constant.

For a uniform side the row is `rho(p) / pi` times the reconstruction.

**The neighbours of a private unknown.** A fourth named product (`neighbours`) gives the read the
neighbours of every private unknown along each of its axes (the curvature of 9.4, (CURV)): a vector
of colours, by leaving unknown `l` (the index in the cell's private set) and axis `a` of five slots,
two places each, at `2 (5 l + a)` and the next. The first place holds `{before, after, 0}`, the
private unknown that comes before and the one that comes after along the axis (-1 where there is
none), the second `{spacing before, spacing after, 0}`, the distance to each in the units in which
the value varies (0 where there is none).
- 0 and 1, a patch's two surface axes (its frame's tangents; a box: the cell frame's x and y), the
  unknown found among the patches of the same connected surface whose discs meet its own (a box: the
  boxes whose discs meet), on that side of the centroid along the axis the offset is largest along,
  the nearest, the spacing the offset's length along the axis (a length of the cell's frame), and
  where the side has squares the unknown of the neighbour that holds the direction of this unknown's
  square (a uniform side holds the surface normal's).
- 2, a box's z (a patch has none: -1).
- 3 and 4, the two axes of the direction square (a side or box of squares only; a box of squares by
  hemisphere), the unknown of the next square in the same hemisphere along the square's own
  coordinates `(u, v)` of `[0, 1]^2`, the spacing `1 / K`, none past the square's edge.

**What the relation landed.** The flux the entry relation G lands on the private unknowns
(`RELATION_LANDED`, 6.7) of a UNIFORM side is arrival, the field's own operator's light arriving by
lines; it is in `arrival_field` through the INCIDENT light recorded with it (`relation_incident`, no
division by the albedo), and `RELATION_LANDED` is used only for `leaving_landed`.

On a side of squares the landed flux is on LEAVING states, after the law, and no arrival is
recoverable from it: it is leaving light.

**The product `leaving_landed`.** The kind gives a fifth named product by leaving unknown: the flux
laid on the state, the lamp's right-hand side AND the relation's landing, over the patch's area and
the square's projected solid angle (a radiance), 0 on a uniform side; a row event of the camera's
line on a side of squares adds, the landed radiance of the leaving state of the square the reversed
line leaves in.

This part is held at ONE VALUE A SQUARE (first order in direction): the law's own reading of a
square is the density's, the landed light is not spread inside its square.

### The patch that holds a point of a surface lying in a face (`PatchSet::find`)

The entry piece the arrival's direction finds at the point selects the fragments of the piece cut by
that entry piece. A point on the border of two entry pieces can be settled into the one that holds
only a dropped sliver of the piece (or no entry piece is found): the point is then held by the
fragment of the piece, over every entry piece, that holds its face coordinates, else the nearest by
centroid, so that every point of a surface that has patches is held by one.

The back of a one-sided surface lying in a face has no patch (the back of a two-sided scene surface
is a piece of its own); a TWO-SIDED piece, a transmitting or partly covered surface, has a patch on
each of its sides wherever it lies, a face included (its back is the inside of the body, met by the
cell's own lines: a response line into it, and an arrival from it, are held); a real event with no
patch takes the base's answer, and `breport` counts such events apart (`formula events of cell`:
events at a point no patch holds, by that reason, by a missing entry piece, by a border, other).

### A line that leaves a piece never meets its plane again (`compute_tau`)

A piece is flat (a ball is facets, a body's back is other pieces: the line inside meets the OTHER
facets), so a line that leaves the plane of the piece it starts on cannot meet that piece, nor
another piece of the same plane, at any distance. The tables' lines exclude the start piece's plane
by that geometry, not by a distance.

In single precision the intersection test finds the own piece at a rounding distance (1e-8, below
any threshold a value written once for both types could separate from a real crossing: 21,231 such
meetings in blog_bleed at 64 x 36, none in double), which had put a crossing on the state's own
surface and darkened the picture by 2 %.

`SELF_HIT` remains for the surface of ANOTHER plane at the state's point (a contact). `breport`
counts the meetings it excluded.

### A body that fills its cell against its faces (`compute_tau`)

This is a transmitting or partly covered surface lying in the faces of its region: the surface is
two-sided here, its back is the inside of the body, and both sides are states.
1. The back's states make lines of their own, like any patch's, from the fragments its entry pieces
   cut: the lines of its front are the entries' reversed (it leaves at once through its face), and
   nothing is the reverse of a line that goes from the face into the cell.
2. A line that leaves through a face and meets, at the exit point, a two-sided surface lying in that
   face does not end there (that is the back of a one-sided surface, which absorbs: the sink): it
   crosses the surface (arriving at its back, going on from its front) and leaves through the face
   to the out-entry the entries' locator gives.
3. An entry's line ends at the surface lying in its face: the light that enters is what the
   surface's law does to it at that first event (B_x, the first rays); it goes on from the surface's
   back, whose states have lines of their own. The entry's straight continuation would find every
   segment from the back into the cell a third time, a producer that the densities of the two ends'
   families, which weigh the segment, do not count; The reverse of a line that leaves through a
   surface lying in its exit face is the entry's own line at that surface, which the entries' lines
   book.
4. The event of an arrival is made by the triangle kind from the crossing the line's walk found
   (`EventAtFn`: the piece, the point, the direction and the length of the gap), with no second
   search: a partly covered surface is there where its cover at the point says so, and nothing
   arrives between two surfaces that touch. The length is that of the whole gap from its true start,
   for the attenuation of a body counts the whole path (asked from the middle of the gap it was half
   the chord's, and the tables' response of an arrival from inside was 0.892 against the lines'
   0.822 with the tinted attenuation).

### The certificate of a diffuse surface point

The ability is `DIFFUSE_SURFACE_POINT`, 5.1; `formula_certificate.cpp`; the key `certify`, default
1, 0 leaves the flag and the callback unset: the cell exactly as it was).** The kind decides by its
own material record and the patches it made, never from `density`, from `lines == 0` or from the
normals alone.

An event is certified when the cell holds no medium, the handle is a surface event of one piece and
side (the triangle kind decodes its own handle: `TriangleRegion::event_place`), the material is one
opaque plain Lambert base (not the glTF law, not a mirror, no clear coat, coverage 1, no emission,
no textured base colour, no normal map), the side met is not the back of a one-sided surface, the
law's normal is the side's normal (the same vector: a flat piece), and a patch of the kind holds the
point (a surface lying in a face is found by the entry the arrival's own direction says).

Then `surface` is that patch's connected surface, `side` the Visibility record's, `reflectance` the
material's `rho`.

What it relies on, by the lines: a plain Lambert patch is `uniform`, its event writes its response
as a row and no line (`a.lines = 0` at `formula_cell.cpp` `inner`, no `value`, no segment items
without a medium), and the field-law density it gives is `h.carried * kernel(h, omega)`, whose value
for a flat Lambert surface is `rho / pi x max(0, n . omega)`, the cosine about the side's normal,
zero where the side's cosine is not above the surface.

A smooth surface (interpolated normals: a ball) is NOT certified, reason `normals differ`: the
triangle kind cuts a direction whose sides by the law's normal and by the side's normal disagree
(the line's weight 0, the kernel nothing, `surface_event.cpp`) and does not renormalise, a measure
the first version's guarantee does not state; the account (`breport`) prints the kind's density and
the field-law line's weights at the directions where the law's cosine is above the surface and the
side's below.

Each reason is counted apart in the account, one event at every side of every surface patch, and for
a few certified events the identity itself (the density at five directions against the
certificate's, with `lines`, `value`, `segment_row_items`).

### The medium, (VOL) of formulation 9.5

A region filled by a homogeneous medium of extinction `sigma_t`, albedo `varpi` (a colour) and phase
function `p` (Henyey-Greenstein, mean cosine `g`) is the same kind, with the volume's elements
beside the patches.

**The boxes.** The region's own lattice cuts its free space into BOXES (found by a regular sample of
the region, four points a lattice cell along each axis, whose points inside a CLOSED SOLID are left
out (a closed mesh, opaque or transmitting: it DISPLACES the region's medium, the solid's own
medium, if it has one, being the law's; a point is inside when the first closed-mesh surface a ray
from it meets, in any of six fixed directions, is met from behind, and in none from the front); a
box has its volume (the sample's points in it times the volume one stands for: the volume of its
FREE SPACE, which is where light travels and collides, so that its exact measure `4 pi sigma_t |b|`
is the measure the lines can supply), centroid and the disc that holds it; a medium of extinction 0
has no box); every point of the free space belongs to a box: the box of its lattice cell, and where
that cell holds no point of the sample (it is thinner than the sample's spacing) the box whose cell
differs from it by the fewest planes, the nearest by centroid among those, so that no collision of
the medium goes to the sink; a box is a patch-like state: its leaving light is ONE unknown where
`g = 0` (isotropic), else a state for each of the `2 K x K` squares of the sphere (the two
hemispheres about +z and -z of the cell's frame); its measure is the measure of collisions in it,
`4 pi sigma_t |b|`.

**The tables** are made by the SAME lines of the whole cell: along a gap of length `L` in which
light travels, from a state `a` to a state `b`, with the boxes it crosses over `[t1, t2]`,
`[t3, t4]` (t from the gap's start), the flights between the states are the closed forms (VOL) of
9.5, each added to `G` for both its ends (`book_gap`).

Between two states `G[b, a] = w e^{-sigma_t L}`, `a` to a box
`w (e^{-sigma_t t1} - e^{-sigma_t t2})`, a box to `b`
`w (e^{-sigma_t (L - t2)} - e^{-sigma_t (L - t1)})`, a box to a later box
`w (e^{-sigma_t (t3 - t2)} - e^{-sigma_t (t4 - t2)} - e^{-sigma_t (t3 - t1)} + e^{-sigma_t (t4 - t1)})`
(the same form as `(e^{sigma t2} - e^{sigma t1})(e^{-sigma t3} - e^{-sigma t4})`, written with
decaying exponents), and a box with itself `w (sigma_t (t2 - t1) - 1 + e^{-sigma_t (t2 - t1)})`; the
columns sum to 1 with the sink (collided plus passed) and the tables are reciprocal in `nu_hat`.

**Inside a closed solid that transmits.** In a gap that lies INSIDE a closed solid that transmits
(the line has crossed the solid's surface from the front and not yet left it; a line that enters the
cell inside the solid, or whose first crossing of the mesh is a back one, began inside) the region's
medium does not exist: the gap is a flight with no attenuation, no collision and no box, and its
arrival booking is the whole weight; a reflection keeps the medium (it is another line), only a
transmission through the surface changes it, and a thin sheet (a surface of no closed mesh) changes
nothing.

The rows of an answer follow: a line that leaves an event of a piece of such a mesh toward its back
side has no passage weight and no collision row (a connection's segment, `transmit`,
is given no start event and is not cut by the solids: not done).

**What arrives at a patch.** The line's weight that arrives at a patch at the end of the gap is the
line's own weight `w`: the passed part `w e^{-sigma_t L}` and the flights from the boxes it crosses,
booked as the arrival along the line's direction at the surface (and, reversed, at the state that
began the gap) with the sum over the boxes of the pairs' own weights above (a box to the end
`w (e^{-sigma_t (L - t2)} - e^{-sigma_t (L - t1)})`; the start to a box, reversed,
`w (e^{-sigma_t t1} - e^{-sigma_t t2})`), which add to `w (1 - e^{-sigma_t L})` where the boxes tile
the gap (every point of the free space has a box).

The albedo is not in it: the weight is the pair's measure, the tables' geometry; what a collision
scatters is the box's `B = varpi p`, applied once to the light the box holds, so an arrival at a
surface from a box is the box's flight with the weight of the pair and the surface's response
averages over it as over any arrival (from the inside, `B_z`).

A line that ends inside opaque matter (a closed mesh clipped by a face) or meets no face (by
rounding; a convex region has none) books the rest of its weight apart: the first is named
(`Tau::matter_ends`, `matter_weight`: the gaps before it were booked as they were met and the matter
is no state), the second goes to the sink.

A surface inside the medium is a patch as before; the gap on each side of it has its own
attenuation.

**The response of a box** is `B = varpi p`, the phase function averaged over its squares (a density,
no branch; `B = varpi` for one state); the medium's branch is the PASSAGE, the block from in-entries
to out-entries `E_x` with its attenuation. The boxes are private unknowns beside the patches.

**The answer to a line, when the walk uses the rows.** The answer to a line in the medium is as 9.5
says when the walk uses the rows (`Line::rows` true: the look-up read's camera line, the lamp end's
regular lines and the map made from them, the relation's lines): its collided part is a ROW with no
draw and no walk, written on the leaving unknowns of the boxes it crosses,
`varpi (e^{-sigma_t t1} - e^{-sigma_t t2})` on box `b` (times, for squares, the share of `p` into
each square; for radiance the row on `arrival_field` as below), and the line goes on with the weight
`e^{-sigma_t L}`: a pass with that weight, an emission's radiance and an event's value times it, the
surface's row `e^{-sigma_t L}` times its weight, the event's lines carrying it in the handle's
`carried`.

**The answer in a walk by lines alone.** For a walk by lines alone (`Line::rows` false, 5.1: the
particle tally, the share at rays, the read by lines) the cell gives by lines what the row would
have said: the line flies the free distance of its own key (the keyed uniform of the line's key with
its start and direction, the free flight of `material/medium.hpp` with density
`sigma_t e^{-sigma_t t}`); where that flight ends before the line's first meeting (a surface, the
face it leaves by) the answer is an EVENT at the collision, its handle (`collision` set) holding the
point and the direction of the line, with no ray line, and `line(handle, n, u)` its row drawn as one
line: from the collision, the direction drawn by the phase function with `u`, the weight the albedo,
the density the phase function's.

A line that meets its surface or leaves first goes on with the weight it had (its weight in
expectation is the complement of the collided part, `e^{-sigma_t L}`, as in (VOL)); a line that
starts at a collision is answered as one that starts inside the region.

The kernel of a collision is the phase function times the albedo toward the connection's direction,
its density the phase function's, so the particle tally and a read with the field share at rays
follow the medium by lines and a connection from a collision sees the transmittance of its segment.

A lobe sharper than a direction square is not given as a ray line by the kind (the rows take it at
the square's resolution; its error is the class of the squares).

**The answer to a line that carries radiance.** The answer to a line that carries RADIANCE: the
passage as a line with its weight, and a row holding, for every box crossed,
`(e^{-sigma_t t1} - e^{-sigma_t t2}) varpi 4 pi p` toward the line, on the box's arriving states,
through the convex combination over neighbouring boxes (discs of the boxes that overlap).

The box's `arrival_field` is the mean radiance arriving, flux over the measure of collisions in the
box; for a box of one state it holds also every row laid on it over `varpi`, over the same measure
(as a uniform side's). The connection's transmittance (`transmit`) is `e^{-sigma_t}` times the
length of the segment inside the region.

The triangle cell the medium is added to is made WITHOUT the medium (the surfaces only: no flight is
drawn), and a region with a medium is no longer a cell a line crosses unchanged (PASSES_UNCHANGED is
not set).

### H. Second order (formulation 9.2, the first-moment form)

Without this part the kind holds each patch's leaving light and each in-entry's field as ONE number:
the error of that is first order and sits where the response varies on the element's own scale
(corners, edges, contacts).

Three parts make it second order; `FormulaCounts::order` is their switch (0: none, the first-order
kind, kept to compare; the programs' key `order=`, default 2, is also the frame's count of
corrections); `FormulaCounts::direction_tent` (key `tent=0`) turns the tent in direction off to
compare.

#### The tables: two-ended lines, handed out as a reciprocal sub-measure (`formula_tau.cpp`, `compute_tau`)

**The elements and their exact measures `e_a`.** An in-entry's measure; `pi` times a uniform side's
AREA (also under `deposit=weights`: the lines land on the patch's indicator function, and the
weights' measure `Patch::measure` is not a target they can meet, so it is used only for the
emitters' flux and the arrival's division), a square's share of it for a side of squares; a box's
collisions.

**The lines are two-ended**: every element has lines of its own. An in-entry's are its regular
lattice (`l_p x l_p` positions of its piece, `l_d x l_d` directions in its square); a state with a
surface of its own (not a box, not a surface lying in a face, whose entries' lines are its lines)
makes `l_p^2` points of its support (the fragment the point `(j + 1/2) / l_p^2` of the cumulative
area falls in, its centroid) and `l_d x l_d` directions in each square of the state (a uniform
side's state holds all `K x K`, a side of squares' its own), the state's exact measure shared over
them; a direction below the plane of the fragment it starts on is a direction the surface does not
hold and its share of the measure is the geometric sink's. A family of lines has a DENSITY
`q_x = n_x / e_x` (lines per unit of measure).

A line walks the whole cell and books every gap between two elements as a segment (the weight is the
same at both ends, so the pair table `G` is symmetric; a medium's boxes are crossed in closed form
(VOL)).

A gap may be found by the lines of the line's own family, by the family at the gap's start (when it
is not the line's origin) and by that at its end (the reverse line): the balance heuristic gives a
sample the weight `1 / (q_origin + q_start + q_end)`, so that a gap met by one line of a large
family whose end is a tiny state of its own density `n / e` weighs at most `e / n` and never the
large family's weight.

**The candidate `J`** is `G` (the two ends' sums of a pair taken as their mean, the sink's weights
`sigma`), scaled by one factor an element: `J_ab = f_a G_ab f_b`, `sigma_a` times `f_a`. Wanted are
factors by which every row, `r_a = sum_b J_ab + sigma_a`, is the element's exact measure `e_a`. They
are the least point of the convex function `1/2 sum_ab J_ab + sum_a sigma_a - sum_a e_a log f_a`,
whose slope in `log f_a` is `r_a - e_a`. Each connected component of the support graph, a PART, is
balanced by itself. Every change is made on the logarithms of the edges, where a pair's two factors
add up, and the rows are read from them over their largest term: no factor and no edge leaves the
type's range.

*The turn.* The elements of a part are put on two sides: in turn along the edges from the first one,
then each goes over to the side it has less weight with, until none gains by it by more than the
rounding of its row, in ten passes at most. The rows of one side are made exact while the other side
is held, then those of the other. Of a row the part `i` lies inside the element's own side and the
part `x` goes to the other side and to the sink; all of a side move together, so the factor solves

    f^2 i + f x = e        (f = e / x where i = 0, the root of e / i where x = 0).

Since `2 f_a f_b <= f_a^2 + f_b^2`, no turn raises the function above, whatever the sides: the cut
decides how fast it goes and nothing else. A turn of both sides costs one product of the table with a
vector.

*Why turns alone are slow.* Let `P` be the table with its rows made one, and `l` its eigenvalues. A
part whose elements lie on two sides that see only each other has `l` in pairs `+-l`, and a turn
leaves `l^2` of such an error: hardly less than all of it where `|l|` is near 1, that is where light
passes from one end of a part to the other by many elements. The work lies in parts that are nearly
two-sided: with each part counted by the products it takes, 1 to 7 % of the weight lies inside a side
(six scenes).

*Newton's step.* With `d` the change of `log f`, `R` the rows on the diagonal and `J` the candidate,

    (R (1 + m) + J) d = e - r,        m = sum_a |e_a - r_a| / sum_a e_a.

- `m` is the share of the part's measure that is still off balance. Many supports allow no exact
  scaling (some elements are met only by lines from elements of less measure): there the system
  without `m` has no bounded solution, the steps grow without end and the rest of the part stands
  still. With it no error is divided by less than `m`. As the balance is reached `m` goes to zero
  and the step becomes Newton's own.
- In a part of exactly two sides without a sink the factors of the sides may move against each
  other and change no edge. `e - r` is taken without its component along that motion; where the
  measures of the sides differ, this part of the error is no scaling's to remove. `m` is taken of
  what is left.
- The system is symmetric and positive. It is solved by conjugate gradients with its diagonal as the
  preconditioner, a product of the table with a vector a step, until the residual is `.2`
  (`NEWTON_INNER`) of what it was, or for as many steps as the part has elements, after which they
  are done in exact numbers. The next round has another system, so a closer solution is spent on one
  that is soon left: with `.1` the products rise by a quarter to two fifths, scene by scene, and the
  loss falls by 1 to 6 % (by 16 % in `blog_spheres`, where it is least). An edge too small for the
  type's normal numbers counts as zero in the system; it keeps its logarithm.
- The step is `t d` with `t = log(1 + w) / w`, `w` the largest growth `d_a + d_b` of an edge or `d_a`
  of a sink, and `t = 1` where nothing grows. The system reckons that an edge grows to `1 + w` times
  what it was, while `d` whole would make it `e^w`: so the edge that grows most grows as reckoned. An
  edge that shrinks shortens no step.

*A round* is a step and one turn after it, which makes the rows right again that the step left
furthest off. The first round is a turn alone. After each the loss of the hand-out below is computed
for the part, and the candidate of least loss is kept, `G` itself among them: a part of which `G`
loses nothing stays as it is.

*The end.* A part is done when a round lowers its loss by not more than `1e-4` (`ROUND_GAIN`) of the
part's OWN measure, or when its whole loss is not more than that. It is a tenth of the loss above
which a cell asks for more lines where nothing else is set (`LOSS_SHARE_DEFAULT`), so what a further
round could bring back is small beside what is let pass; it does not follow `loss_share`, which may
be set to 0 or so high that no cell asks. The rule asks for the light and not for the rows, so it
also ends a part that has no balance, whose rows never come right. Being of the part's own measure,
it does not leave the many small parts of a cell unbalanced. The rounds have no other end and no
count: a part goes on only while each brings back such a share, and there is no more than the whole
measure to bring back.

**The hand-out from the kept candidate.** `D_ab = e_a J_ab / r_a`, the sink
`h_a = e_a sigma_a / r_a`, `H_ab = min(D_ab, D_ba)` and the quadrature LOSS
`l_a = sum_b (D_ab - H_ab)` (the whole `e_a` for an element with a target and no line at all); the
transfer is `P(b <- a) = H_ab / e_a`.

`H` is the unique edge-by-edge largest table with `0 <= H = H^T <= D`: what is refused goes to the
loss, never back to the source and never to another edge.

**What follows.** So every source's transfers, sink and loss sum to 1;
`e_a P(b <- a) = e_b P(a <- b)` (reciprocity in the exact measure the cell declares).
- The UNIFORM FURNACE `F_b = (1 / e_b) sum_a e_a P(b <- a) = 1 - (h_b + l_b) / e_b <= 1`: no element
  sends more than it receives and a constant radiance never brightens, whatever the lines found.
- Where the exact balance holds `H` is the balanced table and `l = 0`. The sink and the loss are two
  books (the cell's ledger prints the loss as its own line, `QUADRATURE LOSS`; the back end's ledger
  counts the missing share of a column as absorbed).
- Whether a balance exists is not claimed from rows that stay off: an element may be far from its
  measure because the rounds ended before it was reached. Only a part of two sides (no sink, no odd
  cycle) whose measures differ is PROVEN to have none (any symmetric table has the same total on
  both sides; counted), and its loss is at least the difference.
- *What no iteration brings back.* Of the loss at the end 85 to 98 % in five scenes, and 73 % in
  `blog_spheres`, is still there after 200 rounds of every part. It is the lines': an element was
  met too seldom, or only from elements that have too little to give it. Only more lines bring it
  back.

**The first moments follow the weights.** The moment of an accepted pair is the raw moment times
`H_ab / G_ab`, the refused part and the sink carry their own, and for every source the moments of
all its destinations, the sink and the loss sum to zero (centred about the mean place of all of
them); the conditional's denominator is `e_a`, the measure the cell declares and the correction's
`nu_hat` are `e_a` (the correction's `nu / nu_hat` is 1).

**The material's matrix `B`** (a column per arriving state: the mean over its arrivals, by the
lines' weights, of what the response carries to each leaving state; `B_x` the wide density part of
the arrivals from the entries, `B_z` the whole response of those from inside, each over its own
accumulated denominator) is built from the BOUNDED response above, so that every single arrival's
response is passive and every column is at most 1 by the weighted mean of non-negative terms,
whatever the arrivals, their directions and the squares; no column is cut afterwards.

The cell hands over the entry's MIXED share (the wide share `B_x S_x`, the largest channel, by
in-entry: `Tau::in_mixed`, printed as the largest under `breport` and in the ledger) for the
relation's `kept` to be added to.

**The kind's own tests at the end of the build.** They are (the cell throws with its name and the
element; one of them draws a share of the arrivals again with the complement of the law's lattice
shift: an arrival whose response is represented whole, no draw dropped, no budget without a draw, no
line on no state, stores the same total of branches and budgets whatever the shift).
- Every number finite and non-negative.
- Transfers, sink and loss sum to 1 (recomputed from the stored coefficients) within the rounding of
  the sum.
- Every reversed pair reciprocal in the exact measure.
- The furnace in `[0, 1]` and equal to `1 - sink - loss`.
- Per arrival, branches plus budgets at most 1 and non-negative per channel and represented + loss +
  dropped = branches + budgets.
- The columns of `B` at most 1 per channel and what a source sends (exits and `B S`) at most 1.

Each throws, none clips.

**The numbers** (`formula_constants.hpp`): `NEWTON_INNER`, `ROUND_GAIN`, `CUT_PASSES`, `LOOK_TURNS`
and the tests' tolerance (units of the last place per term), one sentence each.

**The measurement (key `breport`)** prints for each cell and by class of element (in-entries,
surface states, boxes), no element left out: the row sum over the measure, with the largest
element's measure, segments and largest single line over its measure, the geometric furnace, the two
directions' gap `|D_ab - D_ba| / (D_ab + D_ba)` and the refused part.

**A direction below the mean plane of a curved patch** (the squares are the hemisphere of the
patch's mean frame, a fragment is tilted from it) is given to the square at the hemisphere's edge
nearest to it, its tangential direction kept (the surface does send light there); the elements that
receive nothing (furnace 0) are the elements whose every line ends in the geometric sink (a side
that sees only the back of a one-sided surface), counted and told apart from loss under `breport`.

A fragment of a face-lying surface that is a sliver of its triangle (below `owned_sliver`, the
rounding of a clip) is no fragment and its patch is no state (`dropped_slivers`): no light can reach
or leave a state of no measure.

- *The loss of the balance is closed by lines, where it is* (`formula_closed.{hpp,cpp}`,
  `closed_tau`). The hand-out takes the smaller of the two directions' estimates, so what the
  balance cannot match only ever leaves the light, and the lines are a fixed lattice: the same part
  is lost in every stream and in every copy of the cell. With one line a side the round and the thin
  cells lose .4 to 5.5 % of their measure so, walls and floors nothing; light that passes many cells
  loses it at every one, and a vault was 1 % too dark by it. In a cell that loses more than
  `loss_share` of its measure (the key `bloss`, 1e-3) the elements that lose the most and hold nine
  tenths of the cell's loss together (`LOSS_HELD`) have their lines made anew with twice the places
  a side; `loss_rounds` times (`bmore`, 1; a second round doubles the directions a side, a third the
  places again).
  - *The lines of the other elements stand* (`KeptLines`), with the two ends of each of their gaps.
    **Elements with different numbers of lines still make a symmetric table with the right mean.** A
    gap between `x` and `y`, found by a line of the family `O`, has the ONE weight `1 / (q_O + q_x +
    q_y)`, booked at both its ends: `G_xy = G_yx` holds by that, whatever the counts. And the
    weights of all the families that can find a gap are their densities `q = n / e` over the sum of
    them: they add up to one for any densities (the balance heuristic), so the mean is the gap's
    measure. Where the counts change, only the `q` of that element changes: its own lines are new,
    and every other line with an end on it is weighed again by the new sum (`Collector::weigh_by`).
    No line is weighed by a count its ends do not have.
  - *The balance before elements may ask is cut short*: 16 turns (`LOOK_TURNS`) and no step, by which
    it is seen whether a cell loses. A cell that loses no more than the share is balanced to the end
    with the same lines, one that asked with the new ones; each balance begins from the lines' own
    table.
  - A cell that does not ask keeps the lines it had. Nothing is scaled up to hide a loss, and no pair
    gets what another was refused.
  - *Why these counts.* Five scenes, four streams each: the picture's mean rises by .17 to .76 %
    when every element asks that loses more than a share of its own measure, the same with a share
    of 2e-4, 1e-3 and 5e-3; with 2e-2 a part of it is lost. A second round (the directions) moved it
    by .04 % in `workshop` for 40 % more processor time. By connected component of the support graph
    nearly the whole of a round body asks, for it is one component; by element 22 to 44 %.
  - *Why nine tenths of the loss* (`LOSS_HELD`). The seconds lie in the cells that lose the most,
    and there few elements hold most of the loss: in the court of Sponza 29 % of the elements that
    lose more than 1e-3 of their measure hold nine tenths of it. Against all of these asking, nine
    tenths bring back 91 to 98 % of the measure that all bring back, scene by scene, for a fifth to
    two thirds of the added time of the tables (Sponza: 13 % more in place of 59 %). In the
    picture's mean it is 92 % in `workshop` (standard error 3) and 93 % in `arcade`, but 77 % (6) in
    a long hall of open rooms, whose picture stays .15 % darker. Where the light comes through many
    cells it adds up: the arcade of Sponza under the sun is 1.0 % (standard error .3, ten streams)
    darker than with all of them asking. With .85 the hall keeps 52 % and `workshop` 82 %; .95 costs
    Sponza's first frame 14 % in place of 11 % and gives the hall 80 %. A higher least loss of a
    cell (1e-2) saves nothing: the cells below it are cheap.
  - *What it does not cure.* With two lines a side everywhere the mean is .1 to .3 % higher still in
    three of the scenes, and most of that comes from cells that lose nothing. There the lines are
    few for another integral: the mean albedo of a textured side with a law, taken at the points the
    lines meet (`B`; a uniform side has its own points, C above). With one line a side the floor of
    `reading_room`, polished wood, reflects 2.3 % too little.
  - *The work of one cell is shared by the threads that have no cell of their own*, and no number
    depends on how many they are: each element's lines go into a list of its own; each sort of sum
    (the pairs, the sink, the arrivals, the law's lines) is added up by one thread in the elements'
    order; each column of the tables, of the material's matrix and of the operator is made from its
    own entries alone. A pass of the balance over a small table takes microseconds, less than handing
    it to other threads and waiting for them: a table, or a part of a larger one, of fewer than
    65,536 entries (`SLOTS_TOGETHER`) is balanced by one thread, parts beside each other. What is
    held at once is, for every cell at work, the lists of all its elements beside their sums.
  `breport=1` prints for each cell the lines at first, how many elements asked, the lines made and
  standing, and the loss before and after.

#### Sharing between cells of one geometry (`formula_patches.{hpp,cpp}`: `PatchShape`)

What the cell's GEOMETRY alone decides is made once and shared by every cell whose geometry is the
same: the lattice planes, the fragments, the partition of the fragments into patches and connected
surfaces with their supports and lookups, and the medium's boxes with their free-space volumes.

Two cells have the same geometry when the integers of their faces, entry pieces (and the entry
pieces' neighbours) and pieces (the face each lies in, one or two sided, which pieces are one
material and how the materials' numbers stand in order, which lie in one plane, which belong to one
mesh, which meshes are opaque matter) are equal and their numbers (the faces' origins and axes,
their polygons, the pieces' corners and frames, the entry pieces' polygons) are equal up to the
rounding allowance of the builder's key (`field_key_same`, build_field.hpp); a material is in the
key only by its rank among the cell's, so that two balls of two materials share when their pieces
are cut alike, and cells whose patches would be numbered in another order do not (whichever is made
first would number the other's, and the sums would hang on it by a rounding).

What a material decides is each cell's own: its patches' material, albedo (the mean of the base
colour over its open surface, a texture read where the cell stands), emission and whether the
response is uniform in direction, and a box's measure and response; the supports `fix_support` fixes
are the cell's own too.

A scene of five equal balls makes the patches once.

#### A surface patch is read by itself (`PatchSet::reconstruction_nodes`, `arrival_slopes`, `stencil_slope`)

The read value at a point of a surface patch is `u(x) = S + g . (x - c)`: its own solved mean `S`,
and its own slope `g` about its AREA centroid `c` (the fragments' area-weighted centroid), so that
the mean of the read over the patch IS `S` (conservation per patch: no light moves from one patch to
another by the read). A medium box keeps its blend.

**The slope.** `g` is the least-squares slope over the patch's stencil (`Patch::neighbours`: the
patches joined to it by OPEN surface within the reach: the shortest path over open surface between
the centroids, straight where it is open and around the corners of the covered parts where it is
not; an opening within the reach keeps the connection, a wall beyond it cuts it; the neighbour of a
neighbour is tested the same way), CONSTRAINED, not scaled: per colour channel the minimiser of the
same least-squares residual subject to (C1) the patch's own piece at each neighbour's centroid
within the range of the stencil's means (the patch included) and (C2) no negative value at any
vertex of the patch's fragments.

It is the projection of the fit onto the admissible convex polygon in the metric of the fit:
continuous in the data, equal to the fit wherever the fit is admissible, so an affine field that is
not negative on the patch is reproduced exactly wherever the stencil has full rank in the plane
(also at the rim, where the stencil is one-sided), and a neighbour across the gradient whose mean
equals the patch's does not collapse the slope. (C2) binds only on the vertices of the CONVEX HULL,
in the patch's plane, of its fragments' vertices (the constraint is linear in the vertex; the hull
is made once with the patch: tens of vertices for a tessellated floor of thousands).

**How it is found.** It is found exactly by CUTTING PLANES: the working set of constraints starts
empty; the nearest point to the fit over the working set is the best, over the subsets of at most
two of its members, of the feasible points of the intersection of their lines (the point of a line
nearest to the fit in the metric, or the corner of two); then the most violated constraint of the
whole set (one scan, beyond the rounding) joins the working set, until none is violated: a member of
the working set holds by construction, so every pass adds a new constraint and the last point,
feasible for the whole set and optimal over a subset of it, is the minimiser (the constraints are a
few tens: a pass is one scan of them); the feasibility tolerance is the rounding of the evaluation,
4 eps times the magnitudes of its terms (no empirical threshold); a stencil on one line (rank 1)
gives the slope along it, clamped to its interval, and none across it.

The identities are a property program, `patch_reconstruction` (`apps/frontend/formula/properties/`,
double precision): conservation over every patch of a built-in scene, a constant and an affine field
by class of stencil (two-sided, one-sided, rank-deficient), the three counter-examples of a limiter
(the unit square with means 1, 5, 1; a neighbour across the gradient; two one-sided stencils with
the continuity sweep) and random affine data with the vertex order reversed.

The reach of a patch's own stencil is its OWN size in each of its two axes (a strip 0.04 x 0.14 had
a disc 2.7 times its width and reached rows it does not touch); the support never crosses a part's
border or a contact line.

**The products.** The product `slopes` is the slope by arriving state `a` and surface axis `k` at
`2 a + k` (irradiance per length along the patch's `t1`, `t2`; 0 for a side of squares or a box); a
RADIANCE row at a point holds, beside `phi_r (rho / pi)` (`phi_r` 1 on a surface patch) on
`arrival_field`, `phi_r (x - c_r)_k (rho / pi)` on `slopes`, so the read needs no change.

**The deposit is in the tables' basis.** The geometric tables are made with the patches' INDICATOR
functions and balanced to the patches' AREAS, so the unknown of a patch is its MEAN (its measure,
`Patch::measure`, is its area) and a line's light belongs to the patch it covers; a second basis
(the reconstruction's weights as the functions of the unknowns) would ask the geometric coupling,
the material's matrix, the balance, the moments and the sources all to be remade in it.

A LIGHT line that meets a uniform side writes its density part's row on the leaving unknowns of the
patches.

**The setting `deposit`.** One setting, `FormulaCounts::deposit` (the programs' key `deposit=`).
- HIT, the whole light to the patch hit.
- FOOTPRINT (the default), a line that has a BEAM (`Line::beam_u`, `beam_v`, with `beam_growth_u`,
  `beam_growth_v`: the parallelogram, perpendicular to the direction and centred on the line, of the
  cross-section the line stands for at its start, its edges changing per unit length) is split among
  the patches of the same connected surface, side and material (the support of the light rows:
  within one part of a face) by the OVERLAP AREA of its footprint (the beam at the hit distance,
  clipped against the fragments of each patch that face the line, projected along the line onto the
  plane perpendicular to it) with each patch; the part that falls on no such patch stays with the
  hit patch, the overlaps never exceed the beam (folds of a curved surface are scaled to it), and a
  patch the beam does not overlap gets nothing; a line with no beam is HIT.
- WEIGHTS keeps the reconstruction's weights `phi_r` and, as the measure, their integral `m_r` (a
  lattice of `K x K` points of the area-preserving map on every fan triangle of every fragment;
  `Patch::measure` then differs from the area): a
  SECOND basis, kept only as a comparison value; in it a uniform light gives a uniform field and the
  measures sum to the area, but the tables are not made in it.

FOOTPRINT is the consistent form of the weights' purpose (a lattice of lines against the patches'
lattice beats into a grid if every line is a point): the measure stays the area.

The read's reconstruction is what it is: a post-process of the patches' means, not the transpose of
the deposit.

**The neighbours of a surface lying in a face** are the pieces of ONE part of the face (the
assembly's neighbours: never across a part's boundary): the part of a face that touches another
cell's solid is not lit like the exposed part, and joining them blended a dark neighbour into the
wall's corner (the scallops).

#### The first-moment correction (`formula_correction.{hpp,cpp}`, the frame's `correction.cpp`, `FrameCounts::order`)

With the LIGHT expanded to first order in an element `E`, `u(x) = u_E + g_E . (x - x_E)`, the
response's error for a target `t` is `c_t = (nu(E) / nu_hat(E)) M_tE . g_E`,
`M_tE = sum of w (x - x_E)` over the lines of `E` that reach `t`.

**The moment**, the response's first moment in the element, is made by the SAME lines as the tables
(`Column::arrive_mom`, `out_mom`, `sink_mom`): for a leaving state the slots of the product
`neighbours` (five: a patch's two surface axes, the place of the line's end on the patch relative to
its centroid; a medium box's three axes of the cell frame, the place of its collisions along the
segment (exact for a segment from or to a surface, the middle of the chord between two boxes); and,
for a state of a side or box of squares, the two axes of its direction square, the place of the
line's direction in the square relative to the square's centre), four for an in-entry (two of
position on its piece, two of direction in its square, in the square's coordinates), for `S_x`,
`E_x` (four) and `S_z`, `E_z` (the slots).

A box's state and a side of squares' state have slopes along all their axes (the box's in its three
coordinates and, when its phase function is not isotropic, in its square's two, the stencils those
of the product `neighbours`), limited as the patches' are; a state that holds the whole hemisphere
or the whole sphere has no direction axes.

The moments between two boxes of one segment are the means of the two factors of the pair's measure
(it factorises, `sigma e^{sigma x} dx sigma e^{-sigma y} dy`): the source end at the near box's far
side less the mean depth of a collision backwards from it, the destination end at the far box's near
side plus the mean depth forwards, and for a box with itself the means
`(x^2 / 2 - 1 + e^{-x} (1 + x)) / (x (x - 1 + e^{-x}))` of its chord `T` (`x = sigma_t T`; 2/3 for a
thin box, 1/2 for a thick one) from each side; a surface lying in a face keeps its two axes.

The direction axes of a side of squares are the squares of ITS OWN hemisphere: the neighbours of a
square are the squares beside it in that frame and at the horizon the stencil is one-sided (a
neighbouring patch's squares are in another frame, whose squares are not these directions, and
beyond the horizon there is no light but the sink's), which is the derived form; a state that holds
the whole hemisphere (a uniform side: its response, so its leaving light, is uniform in direction by
definition) or the whole sphere has no direction axes.

The position moments of an in-entry are in the face's own scaled coordinates (`s |eu|`, `t |ev|`:
lengths along the face's two orthogonal axes), the same frame as the correction's widths and
spacings.

**The mean place.** `x_E` is the mean place of ALL the element's lines, so the moments of all its
destinations and the sink add to zero: the correction only moves light, and the largest deviation of
the lines' mean place from the element's own exact mean place (the piece's area centroid, the centre
of the square, the patch's centroid), over the element's width along the axis, is printed as the
energy residual: the error of the lines' quadrature of the first moment, not a rounding (the sum of
the centred moments is zero by construction).

**The slope `g_E`** is the slope of the solved density (flux over the element's true measure) along
each axis: from the neighbours of an in-entry (the pieces of the same part by their centres, the
squares of its piece by `1/K`) and of a patch state (the product `neighbours`), the central
difference by the spacings, the one-sided difference where one neighbour is missing, LIMITED by the
monotone limiter (`monotone_scale`, `core/slope_limit.hpp`: the linear light over the element,
`sum_a |g_a| r_a` with the element's REACH `r_a` along each axis, the distance from its place (the
area centroid, the square's centre) to the FARTHER side, the same reach as the arrival slopes',
stays within the range of the values of the element and of the neighbours its slopes are taken from;
ONE scale for the three channels, the smallest; a jump of the light has no slope), a patch's two
surface slopes being the least-squares fit over its neighbours (`PatchSet::slope_fit`: a diagonal
neighbour is counted by its own offset in both axes, not put on the axis it lies nearest, as the
pair stencil of the product `neighbours` does for the read).

The cell gives the correction as the named products `correction_private` (by leaving unknown: `B_x`
applied to the in-entries' arrival correction and `B_z` to the patches') and `correction_out` (by
out-entry: the `c` of `E_x` and `E_z`), and holds the arrivals' correction in `arrival_field`. The
frame (6) solves again with them as sources.

A corner INSIDE one cell is first order without this term; a cell whose every in-entry sends its
light to one patch has no moments (the corners of `room`, where each slab holds one wall and the
room's air is the empty space's table, are the empty space's).

### I. The response split by scale (formulation 9.1)

`split_law` classes a line of the law as a BRANCH only where two numbers give it one direction (an
exact delta); the density lines (every other) are classed again, by their lobe against what the
field holds.

**Narrow or wide.** `narrow_lines` (`formula_law.cpp`): for a density line, `Omega` is the
reciprocal of the MEAN of its density (the `LineDraw::density` of the law's own draws) over the
regular `l_u x l_u` lattice of its numbers (the draws are distributed by the density, so the mean
density is the integral of its square: the solid angle its mass spreads over, to which every draw
contributes and no peak between two lattice points is missed), and the line is NARROW when its
PROJECTED solid angle `Omega c` is below the square's own measure `pi / K^2` (`c` the
density-weighted mean of the MAGNITUDE of the cosine of the draws' directions with the patch's
normal: a square away from the normal covers more solid angle for the same projected measure, so the
comparison is of projected measures; a lobe that leaves to the other side of the surface, a
transmission, is projected on the same normal: with the sign its cosine was 0 and the lobe wide,
unless the law's branch, keyed by the event's piece, put a reflected draw in the lattice and made it
narrow, so that one law and one direction were narrow on one triangle of a quad and wide on the
other, and two mirror faces gave tables that were not mirror images), else WIDE.

No length and no tuned number enter: the diffuse (cosine) line has `Omega` = 3.24 (the
hemisphere's), a metal of roughness .16 .11 .045 .025 .012 (alpha = roughness squared, GGX) has
`Omega` many orders below `pi / 16` = 0.196 at `K` = 4 (about 1e-2 down to 1e-7 by the peak): all
five narrow, none wide.

**The wide part.** The WIDE part is the field's as before, but read and written through the BILINEAR
TENT over the four nearest squares' centres of the same side (`PatchSet::tent`: linear in direction,
a missing centre at the edge of the hemisphere's square gives its weight to the one beside it; a
direction below the mean plane of a curved patch has the one square that `state_of` gives it, with
weight one; non-negative, summing to one): a radiance row at an event puts each lattice draw's
weight on the tent's states of the arrival, a light line writes its density row on the tent's states
of the leaving unknowns (the transpose: the same weights).

**The narrow part.** The NARROW part goes by LINES: the answer's `a.lines` is the branches and,
after them, the `l_u x l_u` draws of each narrow line (`Handle::narrow` the bits, `Handle::shift`
the lattice's shift from the answer's own line key, so that neighbouring pixels do not share one set
of directions: grain, not copies; each line has `1 / l_u^2` of the lobe's weight and meets the
emitters as EMIT and reads the field at its next event); `line(handle, a.lines, u)` then draws the
WIDE density only (the one line the rows stand for in a walk by lines alone).

**The lamp is counted once**, and every lobe of the law is in exactly one of two places: the NARROW
lobes are public slots (`line_kernel`: `l_u^2` slots a lobe, each with its share `1 / l_u^2`), and
the WIDE ones, with the field-law line, are the cell's `kernel` (the contract's own sentence: what
has no line is in the kernel). The triangle kind's `kernel` is the diffuse term alone (the line `n`
of the law: its lobes were always its own ray lines there), so the formula kind's `kernel` at an
event with the field form is the base's term plus the law's own response (`LobeKernelFn`, the
function `line_kernel` uses) of every WIDE lobe, `kernel + sum of the slots / carried` being the
law's whole continuous response toward the direction, a lobe in the slots or in the kernel by the
one bit `Handle::narrow` and never both or neither (a lobe exactly at the limit `Omega c = pi / K^2`
is wide, the comparison being strict).

The line `n` is not drawn where its budget is 0 in every channel while another wide lobe is there (a
frosted dielectric's, a pure metal's): it would take its draws at weight 0 and its cosine density is
not the base's kernel's there.

**The density of the kernel.** `kernel.density` is the density with which the field-law line draws
the direction: the mean over the drawn wide lobes of their own densities by their shares (the line
draws one of them by its share of what the event answers, `LobeBudgetFn`'s budgets over their sum,
the first number going on within it, then its law; where a metallic-roughness law's reflections and
its diffuse base are both wide they are drawn as that law whole, `WholeLineFn`, for line 0 alone is
drawn by the whole law already and picked beside the base it would leave the gloss half of its
share), and the line's draw carries that density and the weight `carried x kernel.value / density`
(one-sample mixture), so that `weight x density` is the kernel's value; a sample the law failed to
make (density 0) stays a draw of weight 0.

`RayPart::density(handle, direction)` (`LawDensity`: the field-law line's density toward the direction times the weight the line
carries there, per unit arriving weight) is `carried x kernel.value`, `known` where every wide lobe answers `LobeKernelFn`. The check of
the certificate holds an event against it; no stage of the back end asks it. A cell also says whether it holds a
medium that scatters (`RayPart::holds_medium`), which the read asks before it shares a lamp's light between lines and
connections.
With the line `n` alone wide (a Lambert, a mirror, a glass, a surface whose lobes are all narrow)
every one of these is the base's; a handle with no field form and a medium's collision keep the
base's kernel.

The connection therefore never adds the narrow part and always the wide one.

**The tables.** B_x (light from the in-entries) holds the wide density only, since the relation's
lines carry the narrow part and the branches; B_z (light that starts inside the cell, which no line
starts) holds the whole response.

The mass of the response by part (branches, wide density, narrow density; arrival-weighted) is
printed by `solve_truth` (`formula response`): the three add to the law's mass.

A lobe whose lattice directions coincide is a branch already.

**The cost.** A camera event on a narrow side is `l_u^2` more lines; the reader follows the whole
lattice the first time a chain meets one and ONE drawn line of it afterwards (`Handle::lattice`,
5.1), and a walk by lines alone draws one. The classification and the response come from the same
draws (`respond_by_scale`: no draw twice).

The tent is an argument (`FormulaCounts::direction_tent`, key `tent=0`: one square a direction, to
compare).

**The wide share of a narrow lobe is not built.** A lobe narrower than a square still has a tail
that a square holds. For GGX the share of the mass beyond the reflected direction's half angle
`2 theta_h` is `alpha^2 / (alpha^2 + tan^2 theta_h)`; with the half width of a square, about 18
degrees (`theta_h` = 9 degrees), it is 2.6 percent for roughness .16, 0.6 percent for .11 and under
1e-4 for the others: the field could hold that share and the lines the core, but the share is too
small to take noise from a lobe's lattice (the lattice's grain of the roughest ball fell by 12
percent, not by a third, when `l_u` went from 4 to 6, and not at all on the smoother balls: their
grain is the reflected scene's, not the lobe's), so the split stays whole by lines.

**The law's lattice.** `l_u` 4 to 6 costs 2.25 times the lines an event and, with the response's
draws, 1.4 times the frame. The law's `l_u^2` draws of a wide lobe are laid on the `K^2` squares of
a side, so that fewer draws than squares leave squares without light (K 16 with `l_u` 4: at least
240 of 256; a plate's receiver at the reflection read 7 to 10 % too much): the programs take `l_u` =
`K` where `lu` is not given, and a given `lu` counts.

### J. Field in, rays out: the leaving lines of a private unknown (`formula_leaving.{hpp,cpp}`, `RayPart::leaving`)

A cell's exit is field and rays at once; the kind's tables send a patch's leaving light out only
projected on the out-entries, so the cell gives, for every leaving state of its private set (a patch
side's, a medium box's), the lines of the state's OWN measure: the i-th of n is the i-th place of a
rank-one lattice rule over the state's support and its direction law: the stratum i of n of the
support's area (shifted by `u.x`), a second coordinate and a direction from the golden-ratio and
plastic-number sequences of i (shifted by `u.x` and `u.y`), so that for ANY n all n lines have the
weight `1 / n` and none repeats a stratum.

**The places.** The places are the state's support: the patch's fragments by area (each fanned into
triangles; the stratum picks the fragment and the triangle), a box's regular sample (the lattice its
volume was counted on).

**The directions.** The directions are the state's law.
- A uniform side, the cosine-weighted hemisphere about the fragment's own side, whole (all `K x K`
  squares).
- A side of squares, its own direction square of the patch's frame.
- A box, the sphere (isotropic) or its own square of the two hemispheres.

The weights add to what one unit of the state sends out, 1 a channel (arriving states, out-entries
and sink together, the column of the tables); the one exception is a line of a side of squares whose
direction lies below the plane of the fragment it starts on (weight 0: the tables never send light
there, so a state's weights add to the share of its square above the fragment).

**The handle.** The handle is the cell's own, made from the PIECE and never by a probe that can
fail.
- For a surface lying in a face the base cell's answer to a line entering by that face at the place
  (the piece's event at distance 0), so that `answer` takes the leaving line from that event and,
  the direction looking out of the cell, the cell leaves AT ONCE through the piece's own face (an
  exit, weight 1 / n, not an event inside).
- For any other patch the cell's answer to a probe from the side along the minus normal, tried at
  the place with the piece's own reach (a quarter of the piece's width, never the fragment's: a
  fragment of area 1e-34 has no usable reach), at a hundredth of it, at the piece's centroid, and
  from the piece's front at its centroid (a leaving line's handle does not name the side).
- For a box the collision at the place.

EVERY draw carries a handle the base cell can answer, a draw of weight 0 included (a collision
handle, which the cell answers as a line from a point inside): the relation asks every draw's answer
whatever its weight. A line with no event at any try (a hole of a partly covered surface) has weight
0.

### G. Legality

`legal()` holds a part made by a quadrature to its declared measure (5.1) and prints the difference
of `nu_hat` from the entries' own measure as a size, and `both_parts` for a part with private
unknowns prints the difference of the light that crosses untouched as a size with its class ((REL)
of 6.3) and does not decide.
