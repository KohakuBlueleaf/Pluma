# 3. The interface: faces, parts, bins, entries

Cells speak to each other only through their faces. The interface divides each face into the bins
that the solve holds a number for, and says which bin of one cell is which bin of the other, so that
light handed over is neither lost nor spread. The rules M1 to M3 say what a bin is; A1 to A3 say how
many a cell has.

**Faces.** Each face of a region is a planar convex polygon with the region's outward normal.

**Parts.** A face is first divided by what is on its other side, so that every face is shared by
exactly two cells, part by part (A3):
- for every other region that touches it (a coplanar face with opposite normal), the **shared
  part** is the intersection of the two polygons, computed exactly; it is ONE object, held
  once, referred to by both cells;
- what is left is the **exposed part**, shared with the empty space.

**Open support.** Within a part, light can cross only where the face is not inside opaque
matter. The **blocked** set of a part is the cross-section of the closed meshes by the face's
plane (exact polygons from slicing the meshes), taken on the side of the cell that owns them.
A surface that lies in the plane does not block: it is content at distance 0 (section 2).
The open support of a part is the part minus its blocked set. Only closed opaque meshes block: inside
them there is no light, whatever the rest of the scene is. A wall that is not closed blocks nothing; it
divides (the cuts, below).

**Contact classes.** A surface that lies in the plane does not block, but it is not nothing:
light that reaches the face where such a surface lies meets it at distance 0, and light that
reaches the face where none lies crosses. So each cell gives, for each face, its **in-plane
footprint**: the exact polygons of its own content's surfaces that lie in the face's plane
(within the coplanarity threshold of ownership, section 2) on the cell's side of it. The
footprints of the part's two cells (of its one cell, for an exposed part) divide the open
support into **contact classes**: neither footprint, the first cell's only, the second's only,
both. They are the part's, the same from both sides. Nothing is dropped: every class keeps its
pieces and entries (whether a surface lets light through, glass on a board, is the operator's).

**Cuts.** A surface that crosses the plane divides the face too. Take a wall that ends in the open,
without a closed back: the face runs through it, one part of the face lies in the lit room and the
other in the wall, and a bin that holds both hands on a mean of the two. Let a share `f` of a bin be
lit, and let light go on from that same share only. Of what arrives, `f` goes on; the bin holds the
mean `f` everywhere and lets the mean `f` of it go on, so it gives `f^2`. At `f = .8` a fifth of the
light is lost, at every such bin on its way.

A **cut** is the segment in which a one-sided surface of one of the part's two cells (of its one cell,
for an exposed part) crosses the plane of the face, held to the part. It has a front and a back: the
sides of the surface, seen in the plane. A triangle that meets the plane in an edge is a cut like one that
crosses it: a wall that ends on the face, a box that stands on it. A surface that lies in the plane is no
cut but footprint; one that only touches the plane with a corner is none; a two-sided surface is none, for
neither of its sides is a back. A corner lies in the plane when its distance from it is under
`surface_cut_plane` of the face's longer side.

A point of the part is **behind** when the nearest cut shows it its back, and in front otherwise. Where
the nearest point is a common end of several cuts, they are taken together: the point is behind when it
lies against the sum of their normals, as the sign of a distance to a polygon is found. A cut's normal here
is its surface's normal laid into the plane and made a unit vector again, however steeply the surface
crosses. Each different normal counts once: a wall that both cells own is given by both, and one that stands
on the face with an edge by the triangles on both sides of the edge, and counted twice it could turn the sum
at a sharp corner. Two sheets back to back in one place have the sum 0, and the point is in front.

Rounding asks for three shares, all named members of `core/numerics.hpp` and none of them a length: cuts have
a common end when their nearest points lie within `surface_cut_end` of the distance to the nearest cut; two
normals are one when their cosine is within `surface_cut_front` of 1; and a point lies against the sum when
it does so by more than `surface_cut_side` of that distance.

A part that no surface crosses is in
front as a whole: there is nothing to divide. The rule compares distances with each other and contains no
length, so scaling the scene changes nothing; and it asks only the two cells that share the part.

What is behind is a class of its own. **Both classes keep their area, their pieces and their entries;
nothing is cut away.** For being behind is a hint and no proof. In a square tube open at both ends, a
face through its middle lies behind the four walls, and light passes there from end to end: were it cut
away, no refinement would bring that light back. As a class it carries what passes, apart from the light
outside the tube.

So a wrong hint costs unknowns and no light. The division only makes the bins finer: a mean over each of
two parts of a bin is never farther from the light, in the mean square over the bin, than one mean over
both. The solve therefore goes to the same limit as the bins shrink, whether the hints are right or
wrong. That is a statement about how well the bins hold the light; the value of one pixel may still move
either way.

**The raster.** The border between front and behind is made by a raster of `m x m` squares over the
bounding rectangle of the face of the part's first cell, in that face's own two axes. The first cell is the
one with the lower number among the two, side a of the part above; an exposed part has only one. A square is behind
when its centre is; equal runs of squares in neighbouring rows are joined into one rectangle. The raster
belongs to the part, so both cells see one border, whoever asks for it. `m` is a count, given as an argument;
with 1 the one square is the whole face and nothing is divided.
As it grows the border goes to the exact one: the cuts themselves, and between them the curves of the
points as near to a cut that shows its front as to one that shows its back. The area on the wrong side
falls as `1 / m`. A finer raster costs polygons, and few entries. In single precision it ends at some 50
squares a side of a grid cell: a square smaller than that is under the sliver of a piece (`piece_sliver`,
`piece_polygon_sliver`) and is left out like any other sliver. A side of the cuts that is a sliver of the open support is no
class; its place stays with the other side.

The cuts divide each contact class, so a part has at most eight classes: the four of the footprints, each
in front and behind. A class is empty more often than not, and an empty one does not exist.

**Bins.** A face's position bins are its **pieces**; a piece is a place of the face over which
the cell's operator and the light that crosses it are held as one number. The mandatory rules hold
for every cell, whatever it is made of; by the automatic ones each cell sizes its pieces by its own
count, nothing of the scene's.

## Mandatory rules: what a piece is

**M1. A piece is one connected component of one grid cell of its cell's face with one part's
open support and ONE class: one contact class, on one side of the cuts.** So a piece is never larger than
the face and never spans
- two parts (two neighbours),
- two pieces of surface that do not touch,
- two places that differ by what lies in the plane (a box's bottom on a floor and the open ring
  around it): a bin that held both would hand the light of one place to another that it cannot
  reach, a leak that no stage after the interface can undo;
- a place in front of the nearest cut and one behind it, up to the raster of the cuts.

Grid cells are clipped by the face's polygon like by any part. Two polygons of a grid cell's share
belong to one piece when they share an edge of positive length. A piece whose area is below `piece_sliver`
of its grid cell's area (1e-12 under double precision) does not exist; its area belongs to no entry and is
reported.

**M2. No piece lies on both sides of the plane of a touching cell along that cell's contact.**
A cell that touches a face brings the planes of its own faces to it. Where such a plane
crosses the face, the two sides of the crossing see different things (one side looks at that
cell's face, the other past it), and the hand-over and the empty space's table are exact only
for light that is uniform over the piece that sends it: a piece that held both sides would
send one mean from every point of it. So:
- the crossing of one plane with the face is a line; the contacts of ALL cells whose faces
  lie in that plane are taken together along it;
- the line cuts from its first contact to its last, the openings between contacts included:
  a door or a slit between two stretches of wall in one plane is an opening IN that plane,
  and the floor under it is cut at both of the wall's faces like the floor beside it;
- beyond the last contact the line cuts nothing;
- in every grid cell that the cut stretch meets over a positive length, the grid cell's share
  is divided by the whole line, and its shares on the two sides belong to different pieces,
  those of shared parts too;
- the plane is a plane of a touching cell that runs ALONG that cell's contact (two of the
  contact's corners lie on it), whatever its angle to the face; a plane that crosses the face
  away from every contact cuts nothing; contacts on one line are merged whichever side their
  cells are on; a line that lies in the face's own boundary cuts nothing; each face is cut in
  its own grid by its own touching cells;
- around the foot of a box on a floor the exposed floor of a grid cell that holds a corner of
  the foot is three pieces: the part facing one side of the box, the part facing the other,
  and the corner that faces neither.

The rule is a statement about cells and faces and holds whichever way the scene is turned.
Where the cut stretch begins and ends, and which planes count, is a choice of where the bins lie,
which the mathematics leaves free. A cut changes only what an entry cannot hold (formulation 9.2,
(COV): it makes the receiving response uniform inside a piece where the content changes across the
plane), never what is solved.

**M3. A part shared by two cells has ONE set of pieces.** Each piece is one connected component
of (a grid cell of `c`'s face) and (a grid cell of `c'`'s face) and the part's open support, cut
by the lines of both faces (M2: a line of one face cuts the cells of the other that its stretch
meets, as it cuts its own). The position hand-over across the part is then the identity (3.2).

With two partitions of the same rays, the number of one cell would be the mean of the other's. The
hand-over would be `P = R A`, `A` the average of the sender's flux density over its own piece and `R`
the prolongation onto the receiver's pieces. Its error at the receiver's piece `j` is
`area(j) (mean_i f - mean_j f)`: zero only where the density `f` is uniform over the sender's piece
`i`, and an operator of norm 1 whatever the size of the pieces. With one partition `P = I` and the
term is exactly zero. The rule holds whichever of the two cells is the larger, and contains no
length.

Consequences:
- The cell with the coarser grid is given more pieces on that part (a grid cell of `c` is held
  as several pieces, those of the finer cell inside it); where the grids do not align the pieces
  may be thin: they are pieces like any other, with no merging by a length; a share of two grid
  cells under `piece_sliver` of the smaller one's area gives no piece, on either side.
- What either cell finds connected is connected. Whether two polygons share an edge is decided up to
  rounding, and each cell rounds in the coordinates of its own face: beside a slit whose width is
  near the rounding one cell may find one component where the other finds two. The two sides are
  paired by common area, and all that is joined through such pairs, in any number, is one piece on
  both sides (`twins`, build_pieces.cpp; `checks/backend/interface/slit.cpp`).
- What one cell cannot hold, neither holds. An opening narrower than the rounding of one cell's
  coordinates (0.2 mm in a wall 23 m long, in single precision) collapses to a line there and gives
  no piece on either side; its area is reported like that of any share too small to exist. A piece
  without a twin that is wider than that is an error and is refused.
- A cell's pieces on a shared part depend on its neighbour's grid: two cells of equal content
  (one operator, shared by the builder's key) share it only where their pieces are equal (the
  key holds the pieces, bit for bit).
- A cell given by a host with its own bins is the limit: its neighbour's pieces are cut to
  its own, and the hand-over across the part is the identity as everywhere.
- The set of polygons is the same whichever cell is taken first and however the scene and each
  cell are placed: a piece is held in a canonical form that no rounding can change (a vertex
  within `canonical_collinear` of the line through its neighbours, a distance and a fraction of
  the polygon's extent, is left out; a vertex within `canonical_vertex_merge` of another is that
  one; the polygons of a piece and the pieces of a grid cell are ordered by their centroids),
  and the two sides of a piece are matched by their overlap, not by their order, and have one
  area.

## Automatic rules: how a cell sizes its bins

**A1. The grid is made from one count `n` a cell.** Each cell cuts each of its faces by a grid
of `n_u x n_v` grid cells in the face's own two axes (counts, not lengths). The side of its grid
cells is `s = (the largest extent of any of its faces along either of that face's axes) / n`;
a face's grid lies over the bounding rectangle of its polygon in its own two axes, with
`max(1, round(extent / s))` cells along each. So the grid cells are as near to squares as counts
allow and of one size over all the cell's faces, whichever way the cell is turned and whatever
its shape (for a box: `max(1, round(n * extent / largest extent))` along each of its three
axes), and a smaller cell has smaller bins.

**A2. The directions through a face are `K x K` squares of equal projected solid angle.** The
squares are the concentric map of the unit square onto the unit disc: a direction `w` has the
disc point `(w . u, w . v)`, with `u, v` the unit vectors of the FACE'S OWN two axes (3.1), and
every square has `mu = pi / K^2`. They turn with the cell, so a cell's tables do not depend on
where the cell stands or how it is turned (EQV); directions into the cell and out of it use the
same axes, and the reverse of a direction is in the square mirrored through the centre.

**A3. `n` and `K` are each cell's own.** The run gives defaults and a region may carry its own;
nothing in the interface, the hand-over or the empty space's table assumes that two cells share
them. A slab whose surface lies in its face needs few direction squares (its out-light is the
same in every direction); a region with free space around its content (a ball in its box) needs
more, because light that crosses it keeps its direction only to a square's width. Across a
shared part the direction proportion `Q` (3.2) maps the squares of one cell's `K` to the
other's; the empty space's table lands each direction in the receiving cell's own squares. A
direction of the sending cell's rule that falls on an interior boundary of the receiving cell's
squares (within `square_boundary`) is shared equally by the two or four squares that meet there: rounding
decides nothing.

**The key `nk`: the counts from the geometry (off by default).** With `nk` = 1, for `read=lookup` on a
scene, the programs give each box region that carries no counts of its own a pair `(n, K)` from its
geometry, the run's `n` and `K` being ceilings.
1. From the centre of each face of the region, 4 x 4 directions equal in projected solid angle are
   followed to the first receiving plane of another convex region (a sizing probe, not a visibility
   test: 96 for a box, not counted in the cost table).
2. The linearised landing there gives two sums: `A`, how far the landing moves with the position
   inside a face, and `B`, how far it moves with the direction inside a square.
3. Each count is halved, while it stays even and not below its floor, as long as its own term
   (`A / n^2` or `B / K^2`) stays at most the larger of the two terms at the ceilings. The floor of
   `n` is the larger of 8 and the run's `n` times the region's size over the longest box's; that of
   `K` is 1, one square for the hemisphere.

A region that is not a box, that carries counts, or whose probes find no positive gap keeps the run's
counts. The key changes the discrete solve, and the read uses the same discrete solve as the cells'.
It is not a bound on the picture's error and not an optimum. It is refused with `read=lines` and with
a hand-written arrangement.

## What stays each cell's own

Its counts `n` and `K`, its grid on every face (on the exposed parts nothing but A1 and M1, M2
decides it), its direction squares and axes, the direction proportion `Q` of its shared parts,
and its operator at the pieces. The interface gives the cell its pieces; nothing after the
interface knows how they were cut: the hand-over, the empty space's table, the field form, the
solve and the read see pieces, polygons with their areas. A piece's neighbours (for the first
difference of 6.2) are the pieces of the same part that share an edge of positive length with it,
whatever their sizes; the interface gives them.

**Entries.** An entry is (cell, face, position piece, direction square, in or out). Its
measure is `nu = area x mu` (BIN). The unknown of an entry is its flux, the integral of the
radiance over it; its mean radiance is flux / nu.

**The entry of a point and a direction** (`find_entry`).
- *The piece* is found in the pieces of the point's grid cell by rule 0.4. Where rounding left the
  point on no piece, the nearest piece is taken when the point lies outside it by at most
  `entry_settle` of a grid cell's side (relative to the grid cell, in the face's own coordinates),
  and the settling is reported.
- *The square* is found without trigonometry beyond a series for the arctangent (error below 2e-7 of
  the disc radius) when the direction's square coordinate lies farther than the series' switch from
  every boundary between squares. The switch is `ATAN_CLEAR_OF_BOUNDARY` in `interface/locate.cpp`:
  1e-5, in units of a square's side, above the series' error in those units, 1.3e-7 K. Nearer, the
  exact route decides, and a direction within `square_boundary` of a square's side of a boundary is
  shared equally by the squares that meet there (A3).

## 3.1 The frame of a face

A face of a region has its own two axes (1.1; for a box: the region's two axes that span it, in
the order the scene's types give). Its frame is their unit vectors `u, v` and the outward
normal `n`. Nothing in the frame refers to the world's axes.

## 3.2 The hand-over across a shared part (HAND)

The out-light of cell `c` through a shared part is the in-light of the other cell `c'`: the
same rays. Each cell names them by its own position pieces and its own squares, so the
hand-over is the product of a position part and a direction part.
- **Position**: flux of piece `i` of `c` goes to the piece `j` of `c'` that is the same piece (M3: the
  twin); the proportion is 1.
- **Direction** (the `Q` of the formulation): the two faces' axes differ by an isometry `S` of
  the plane (`disc' = S disc`), and flux of square `k` of `c` goes to the squares `k'` of `c'` in
  the proportions `mu(k and S^-1 k') / mu`. They are computed by a lattice of `m x m` midpoints
  in each square of `c` (uniform in projected solid angle), each counted in the square of `c'`
  that holds its image, so a column sums to 1 exactly. When `S` is one of the eight symmetries
  of the square the result is a permutation, and it must come out as one exactly.

The value for (piece `j`, square `k'`) from (piece `i`, square `k`) is the product of the two
proportions; the proportions of one out-entry sum to 1. When the two faces' axes agree and
the two `K` are equal the hand-over is the identity. No light crosses from a shared part to
the exposed part or back: they are different parts.

*How it is held.* The direction part is made once for a part, a square of `c` at a time: the
lattice's images are gathered by the receiving square, and only the squares that receive a positive
share are kept, in the order of the receiving index. The two directions are merged by (sending
square, receiving square) into one pattern, which every position piece and its twin applies. The
weights and their order are those of the dense `K^2 x K^2` matrix.
