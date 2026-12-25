# How a kind of cell is written

What a cell is, and what the contract asks of it, is in [`contract.md`](contract.md) and in the readme's section on the
lighting cell; this page is the order in which to read and write one in the code.

A kind of cell is a folder `cpp/src/frontend/<kind>/` (headers in `cpp/include/bolt/frontend/<kind>/`)
that reads its own content and produces a **unified cell**, the type in
`cpp/include/bolt/unified/unified_cell.hpp`. The back end never sees the content. The specification is
`implementation.md` section 5; this page is the order to read and write it in.

## What a kind must hand over

- **A region and its bins** (`geometry`, `placement`): a convex region given by its faces, each face with
  its own axes and outward normal, and the cell's own bins on every face, in the cell's own frame.
  The kinds that stand on a convex region take it from `frontend/common/region_cell.cpp`
  (`region_cell(region, n, K)`: `n` positions and `K` x `K` direction squares on a face).
- **A declaration** (`declaration`): which parts it gives (`Gives::BOTH`, `FIELD_ONLY`, `RAYS_ONLY`), and for
  one part alone the premise (the part left out is zero or small) in words, with a test that measures it.
- **An operator**, in at least one form. The *field part* is the operator on the cell's entries as blocks
  (`field`, or the callback `express(entries)` that makes it on whatever entries the assembly gives the cell).
  The *ray part* is what the operator does to one line, as callables (`rays.answer`, `rays.transmit`, ...,
  `cpp/include/bolt/unified/ray_part.hpp`). A cell that gives rays only has its field part built by the
  framework (`unified/build_field.hpp`); a cell that gives the field only is given a ray part by the framework
  (`backend/carry/rays_from_field.hpp`: a line that reaches it lands in the entry that holds it).

The cell must be a **legal operator** (`unified/legal.hpp`, run by the programs `legal_scene` and
`arrangement_legal`): linear, non-negative, creating no light (every column of the field part sums to at most
1), reciprocal, with all emission in its source, and its field part agreeing with its ray part.

## What a kind may hand over

- **A source** (`source`): the emitters' light in both forms. Emission is only here and in the answers'
  emit items; no operator creates light.
- **Abilities** (`abilities`): a flag exists only where a shortcut across the cell's boundary is mathematically
  the same as the general path (`LENDS_TRIANGLES`, `PASSES_UNCHANGED`, `FLAT_MIRRORS`, `ANALYTIC_SOURCE`,
  `ANALYTIC_KERNEL`, `SOURCE_FIELD`, `SOURCE_ONLY`, `PRIVATE_UNKNOWNS`, `EMPTY`, `DIFFUSE_SURFACE_POINT`: the certificate that an event is a plain diffuse surface point, which the read uses to compute the incident integral once per surface point; `DIFFUSE_SUPPORT`: every met side of the lent triangles is opaque and purely diffuse with a constant albedo a triangle, which the optional angular read uses; it certifies the response law, not constant illumination); every stage that uses a
  shortcut has an identity that it equals the general path.
- **Callbacks** (`callbacks`): private items the cell declares by name, each saying when it runs (once before
  the loop, inside it, once after it), what it takes and which named products it makes. The back end calls by
  the declaration and knows no content. An item may also say what one element of a product is made of (`row`): the
  weights on the cell's in-entries and private unknowns, and on what lines laid on a private unknown. It is what a
  stage uses that needs a row of the cell before there is a solution (the gaze, [`gaze.md`](gaze.md) 3).
- **Costs** (`declaration.costs`): the most entries of a row, the most lines of an event, the lines an entry
  was made with.

## The shortest kind: the table

`frontend/table` is a cell that is only a table: its operator is given on its own bins, with no ray part, no
source and no ability. Its files:

| file | what it is |
| --- | --- |
| `cpp/include/bolt/frontend/table/table_cell.hpp` | the class `TableCell`: made `from_triplets` (the operator as `T[out, in]` on the cell's own entries) or `from_kernel` (a density per measure of two entries), and `unified()` |
| `cpp/src/frontend/table/table_cell.cpp` | about 200 lines: `make_state` takes the region's placement and geometry from `region_cell` and declares `Gives::FIELD_ONLY` with its premise; `express(entries)` re-expresses the table on whatever entries the assembly gives (by area, so that a column's sum is the table's own); `unified()` hands over the cell with `callbacks.express` set |
| `cpp/src/frontend/table/CMakeLists.txt` | the module (`bolt_module`) and its program (`bolt_app`) |
| `cpp/apps/frontend/table/render_table.cpp` | the program that renders the hand-made room with its floor replaced by a table |

To write a new kind: copy this folder's shape (a header, one or two sources, a build list), choose what the
kind gives, make its unified cell, check it with `legal()` (`unified/legal.hpp`), and add a program that shows its pictures against
an independent truth (a property program under `apps/frontend/<kind>/properties/` if it states a property of the kind:
`../CLAUDE.md` names the three natures of verifying content, and an exact identity says the bookkeeping is right, never
that a stage is right). The build finds a new folder under `src/frontend/` by itself (`cpp/CMakeLists.txt` globs
`src/frontend/*/CMakeLists.txt`); no line is added to a list of areas.

## The group: many cells that answer as one

`frontend/group` makes one cell of cells that lie in one box. It is made by lines inside the box
(`cpp/src/frontend/group/group_lines.cpp`): regular in place and direction over every entry of the box's faces, each followed from cell to
cell until it leaves or is absorbed; at an event one way goes on, drawn by what each sends. Its answer to a line has two parts, never mixed:

- **straight**: the share `tau` of the lines at that place and direction that meet nothing. The line goes on with its own direction and
  the weight `tau`. One number an entry of a fine lattice (8 x 8 places and 8 x 8 direction squares a face to begin with), so it may be fine.
- **scattered**: all that met anything, with all its bounces inside: a table `S` from in-entries to out-entries, coarse (`n` 2, `K` 4). Of
  a line the share `1 - tau` at its own place is scattered, and the table says where it goes.

The straight share of a coarse entry is the mean of its fine ones, for they are the same lines; what enters is what leaves straight, what
leaves scattered and what stays, to rounding. `S` is reciprocal in the measure by construction: every line that goes from `i` to `o` is also
one from the reverse of `o` to the reverse of `i`, and each counts half. A single column of `S` is therefore right to the noise of the lines;
the sum over all is exact. Nothing is clamped or scaled.

What leaves scattered is a private unknown of the cell, one for each out-entry of the table: `p = S x`, and it leaves whole. A line of
RADIANCE is so answered by a PASS of weight `tau` with a row of one item, as a line through a medium is; a line of LIGHT by the same PASS
with a row on what it brings. Where no row is wanted, one of the two is drawn. A connection takes `tau` where it enters. The cell lends no
triangles: a map of a lamp is not sure behind it and asks a line. A line cannot start
inside a closed one.

**With lamps inside** the group is a lamp. As many lines as the numbers of `tau` are counted from are sent from the lamps' surfaces (`Source::emit`), dealt
by power, so that no lamp is missed however small. Each has one of two ends that leave the box, kept apart as `tau` and the table are:

- **having met nothing**: its flux is laid on the fine lattice of `tau`, by place and direction. Over the measure it is the radiance `e`. A line of
  RADIANCE that enters there meets `e` beside what it lets through (`Answer::radiance` of a PASS): the share that goes on, the lamp that is
  met first and anything else that is met first are together all of the lines of the place and the direction.
- **after an event**: with all its bounces inside it is laid on the private unknown of the coarse table, as light that has met something
  (`SourceVector::scattered`). It is the lamps' own light and in no column of `S`, which is for light from outside.

What passes unhindered, `tau` and the lamps' own light, is asked by place and direction and needs every line. What comes after an event fills a coarse
table only: of the lines that met something one in `GroupCounts::one_in` goes on. They are drawn together, not each by itself: of the `n` lines of one
in-entry that met something, line `i` carrying `w_i` there (the mean over the channels) and all of them `W`, `m = n / one_in` rounded up go on, taken at even
steps `(u + k) W / m` of the running sum, and each carries `W / m` in its own colour. So what goes on is `W` in every column, what a column's own lines give is
never over 1, and the books close to rounding (a single channel does so on the mean only). Of a lamp the lines of one stretch of 256 are drawn so.

The table is the mean of each line and its reverse, and the reverse half of a column is made of other columns' lines: by their noise a column of the table can
be over 1, with every line followed too (1.03 between bright walls; with one in 8, 1.10). In the nodes of a swarm, which are solved with, none was.
So a column's own lines are bounded, and the finished table is not; it is left so, for without the mean the table would lose its exact reciprocity, which is worth
more than a bound on single columns.
Who reads the table: the price of a node, which takes from it only how much the node gives back of even light; and the solve, for the nodes the camera sees
themselves, as in a swarm of small bodies. A node that only looks and lamps come to opens over the price and never joins. Toward a point the group draws a place
of the fine lattice by what it sends there, and one in eight evenly, so that no place it can be met at has the chance 0.

*Alike groups.* A group whose members are those of another, in the same places to each other, in the same order and with the same lamps and counts, takes
the other's lines for its own (`AlikeGroups`): only a shift may lie between them, and lengths are compared as the asset store does, within what a move
rounds (`moved_length`). The lines are always those of the first by number, so nothing hangs on who asks first, and what is made of them
(the operator) is shared as with cells. The copies have one error in common, the same everywhere they stand, as copies of a cell have; it is no new kind of
error, for the numbers of a line hang on the stream and its entry alone, so copies had it before too, but for rounding. In a town of repeated houses eight
times over 863 tables are 281; among bodies that all differ none is saved.

A scene names sets of groups in its regions file ([`scenes.md`](scenes.md)); `render_gaze` closes one with `groups=SET`.

## How a scene names a kind

A scene (`cpp/include/bolt/scene/types.hpp`) names no kind. `cpp/include/bolt/frontend/triangles/scene_unified.hpp`
makes the cells of a scene: one cell of the triangle kind for each region (the formula kind where it accepts
the region's content, the line-built form otherwise; the key `kind=lines` of `read_scene` asks for the
line-built form for every region), a region's medium (`scene.media`) filling its cell, and the empty space's
cell with the scene's lamps without geometry and its sky. The analytic, emitter and table kinds are made in code
from a region and their own parameters (the programs `render_analytic`, `render_emitter`, `render_table` do
it); a scene file does not select them.
