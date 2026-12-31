# Pluma-Gaze: the solve that starts from the measurement

This is the specification of `cpp/{include/bolt,src}/backend/gaze/`. The full solve
([`solve.md`](implementation/solve.md) 6) makes the relations of all cells before anyone asks for
light, solves them, and is then read. Gaze starts from the camera. The light sought, the cells, their
operators and the split of the light into field and rays are the same; what differs is which part of
the equation is ever written down, when, and from which side its integrals are taken (so the two finite
systems are not equal number by number).

> The measurement fixes the lighting cells that join the solve; those cells choose the sources that
> give light; the sources then drive the solve.

## 1. What it starts from

A frame starts from three things and nothing else:

- **the cells**, each with its operator in its own frame. The operator belongs to the object: it does
  not change when the object, a lamp, the camera or another object moves. It is made at the first time
  the cell is met and kept (its **asset**; its cost is reported apart from the frame's);
- **an index of space**: which region a line or a bundle meets first, and which regions touch;
- **an index of the sources**.

An asset is found again by what the cell says of itself (`Declaration::content`) and by how its faces are
cut. So the content id holds everything that decides the operator: every number of its materials, its
medium, what its textures hold. Two cells with one id are one operator; a kind that cannot promise this
gives 0, and its asset is made anew. Two cells are one where all that a move leaves equal is equal and their
own-frame lengths agree within what a move rounds: 4 units of rounding of the largest world coordinate of
either (.1 mm at 200 m in single precision). What a cell emits is a sum over areas, so where its kind names no lengths (a closed group) its power is compared
within twice that distance over the shortest side of its faces, as a share. Each is compared with the cell that made the asset, never with
one that only shares it, so differences do not add up along a row. The asset of alike cells is made at the
place of one of them, so it must not depend on the threads which: a loop on many threads that may meet cells
without an asset (`World::in_parallel`) breaks off a task that does; when the loop has ended, the lowest number
of the alike ones asked for makes their asset, and those tasks run again. While a loop runs nothing is made, so
what it finds and what it lacks are the same on any number of threads, and so are the frame's counts and choices:
its cells, faces and lines. The light is the same up to rounding. Two
programs that ask in another order can still differ by the last places and by the draws of the unknowns that are
numbered otherwise; they are compared to the bit with every asset asked for in the order of the cells' numbers
before the first frame. A cell that was turned is not found again: its own frame keeps the world's axes, so its numbers
are others.

Below that distance two surfaces can still be two for the operator. Two that face the same way cannot: under
the tolerance of a plane, some sixty times wider, the scene is refused as one surface given twice. Two that
lie against each other, facing opposite ways, can, and which is in front decides what is seen: for every
such pair the id holds the side. The tolerance of a plane follows the largest coordinate of the scene; where
a scene grows so far that two near planes become one, the operator is another and its asset is made anew.

How a face is cut depends on what touches that face, there where it touches: a box on a floor is not concerned
by the other boxes on it, but for one that stands in a grid cell of the floor with it, since the border of a
contact goes on through the grid cells it meets. The floor is concerned by all; one that carries a whole world is
a cell as large as the world, and a scene cuts it into regions.

How a cell's faces are cut is kept as well: the key of an asset cannot be known without it, and for faces
with many round contacts it costs more than all the rest of a frame. It is found again only where everything
it was made from is the same to the bit: the cell, the cells that decide its cut, their places and their
numbers, and the raster of the cuts (`cutside`).

An object that moves leaves a cut behind in every frame, and with one that stands on others also their
assets. So a program says how many frames an asset or a cut is kept that no frame asks for
(`AssetStore::let_go`); what is let go is made again when it is asked for. In the workshop a jar that moves on
its shelf has three assets made in every frame, the shelf's, its own and that of the jar beside it, and every
frame that is kept holds about 150 MB.
The assets that a frame asks for at once are made at the same time, the dearest first by a count known before (the
in-entries by the depth of a tree over the cell's pieces, and the pieces); a thread that finds no cell left takes up
loops of the cells still being made. What the lines find is added up in the order of the entries, so an asset does not
depend on the threads.

A cell is bound to its entries when its operator is made. One whose asset was found and not made is therefore
answered through the asset, in the solve and in the read: the asset holds the bound cell, and the frame gives
it its place. That holds for every cell the frame has asked for an asset, whether it joined the solve or not, and
for every line, those of the sources included: the cell itself has made nothing and would answer otherwise, and
the frame would depend on what was kept.

No light is kept from an earlier frame, and no relation between two cells. Everything of that kind is
made in the frame, when it is asked for, and dropped at its end.

**No step walks the world.** Nothing loops over all cells, entries or sources, and no array has the
world's number of entries. Of the lamps the solve takes those that its region has met (section 7). A structure keyed by cell or entry is a map that holds what was touched. The
counters of section 9 say how many cells and entries were touched. The aim, held by measurement and not by a
theorem, is that for one camera they do not grow when the world is made larger behind what is seen (a mirror,
an open view or a new strong source can bring more of it in, and then should).

## 2. The equation, and the measure in which it is bounded

Entries, their measure `nu`, blocks and private unknowns are those of `implementation/interface.md` 3 and `implementation/unified_cell.md` 5. Three
kinds of light leave a cell by an out-entry, and each light belongs to exactly one of them, by **where its
last broad event was**:

- **reflected**, `y`: its last broad event was in this cell, also where a mirror of the cell turned it
  afterwards;
- **through**, `z`: it came from outside and met no broad event in this cell: it passed, or was turned by a
  mirror, glass or a narrow lobe;
- **emitted**, `e`: it is the cell's own emission, after any scattering inside the cell.

For the cell `c`, with `x` the flux on its in-entries and `p` its private unknowns,

    p = S x + M p          y = O x + E p          z: section 5
    e = e_y + E (I - M)^-1 e_p                                      known with the cell, no unknown

`p` and `y` hold no emission. For an in-entry `i` that is asked (section 4)

    x_i = sum_j (mu_ij / nu_j) y_j  +  T_i  +  a_i                                           (LOOK)

`j` runs over the out-entries `i` sees first, `mu_ij` is the measure of `i`'s lines that come from `j`,
`T_i` is the reflected light that comes through the cells seen first (section 5), and `a_i` is all light that
arrives from sources (section 7). An entry that is not asked has `a_i` alone.

**The cell's blocks.** `S`, `M`, `O`, `E` are the cell's MIXED blocks and one more of the cell's own. A
formula cell's MIXED blocks hold broad events and its KEPT block free passage; what its mirrors take at the
first event is one number an in-entry (`FieldPart::first_rays`). Light that a sharp surface of the cell turns
onto a broad surface of the same cell, from an in-entry or from a private unknown, and light of a private
unknown that a sharp surface turns out of the cell, is in none of them unless the part says so. It is made
once with the asset, by regular lines, and added to these blocks. How much it is stands in `first_rays`,
which the cell's own blocks left out; the lines say only where it goes, so what is added is what was missing.
Where none of an entry's lines meets anything sharp, further ones are drawn over the whole entry until one does, and
that one stands for its light: it is drawn as the others that met something were, and how much light it carries stands
in `first_rays`. With one line a side a clear pane lost 7 % of the light it turns without them. After 256 tries (key
`further`) the rest is unknown (`Asset::turned_missed`, and the report): an entry of whose light a share `w` is
turned misses `w (1 - w)^256` of it by chance, under 1/690. More than that means that the cell's table, a mean over its patches,
gives the entry light that its own lines never find. The operator moves with the object.

**The bound.** Fluxes are stored; the bound is stated in radiance, on the receiver's side. Let `m` be what
every unknown holds when radiance 1 arrives by every in-entry of its cell: `nu` on entries, and on the
private unknowns the solution of `m_p = S nu + M m_p` (a colour each; computed, not taken from a
declaration). An unknown with `m = 0` receives nothing from outside; it takes no part in the bounds.

    (B1)  sum_j mu_ij + sky_i + lost_i   =  nu_i           every line of an entry has one origin
    (B2)  r_j   = (O nu + E m_p)_j / nu_j                  the REFLECTED SHARE of an out-entry
          phi_j = the part of nu_j that is through         the THROUGH SHARE, by the largest channel of
                                                           what passing and turning leave of a line
          r_j + phi_j  <=  1
    (B3)  the weights of T_i sum to  sum_j mu_ij phi_j     what comes through is fixed before any line

`phi_j` is one number, not a colour. It is read on the reversed in-entry of `j`: of the lines that enter by
it, the part that leaves the cell again without a broad event, which is the column of the free passage `K` and
what of `first_rays` is turned out. For a reciprocal cell that is the row `(K nu)_j / nu_j`; of a block made
by lines the column is held by the conservation of flux, so `phi_j <= 1`, while the row holds only to the
noise of those lines.

What is turned out is found by lines from the first event on, each counted by its own largest channel, as the
lines of an entry are drawn later. They branch at glass, and weak branches are thinned. Thinning by itself keeps
only the mean: a branch that survives carries more, and in clear glass, where nearly all leaves, one draw would
then give more than arrived. So **every draw keeps the total**: what a dropped branch carried goes to the
strongest of its event, and what a survivor gains is taken from it; none survives so rarely that the strongest
could not give it. The mean of every branch is the same, and since no event gives more by its ray lines than
arrives, `phi_j` stays between 0 and 1 without a clamp. The same holds for a lobe's lattice, of which one line
goes on after the first a line meets: it is drawn by what each of its lines carries, with what they carry
together. One case is outside of this: branches of different colours can add up to more than 1 by the largest
channel of each. There `phi_j` above 1 is still refused.

**Light that goes round inside a cell.** A smooth surface gives all it gets, in one channel, from one direction
square to another. Two surfaces of a pane can so hand light round that in truth never got in: a parallel pane lets
nothing in that it cannot let out, but a square holds directions of both kinds. Two things follow for the private
unknowns, a channel at a time, and both are settled when the asset is made (`world_shut.cpp`, `world_rings.cpp`).

- *From some unknowns light can neither leave the cell nor be absorbed*: no way from there leads to an exit or to a
  loss, a share below 1/2048 being none. What fell in there would stay for ever and light nothing. The transfers
  into them are left out, and their share of uniform light is booked beside the asset (`Asset::shut_in`). Both
  conditions are needed: a closed room that is one cell has no exits at all, and its picture is made of light that
  never leaves it. That light is absorbed in the end, so it stays.
- *In some rings light goes round very often before it leaves.* An unknown that gives more than half of what it
  holds to one other has only one such successor, so these form rings of their own. With `G` the transfers inside a
  ring, `p = f + G p + ...` is `p = (I - G)^-1 (f + ...)`: every round is summed in closed form in the blocks that
  lead to the ring, and so is what a source's line lays there. Nothing is left out. Only the waves are fewer: a
  pane .4 above a matte board of its size took 11,471 rounds to settle to 3.4e-4, and takes 256. Those that are
  left are no rings: light goes sideways through the pane, and each unknown gives to three or four others. To sum
  that as well would be to tabulate the cell, so it is left to the waves. In a frame with such a cell they are many,
  379 in a room with this one, and cheap, for hardly another cell moves in them.

Three statements follow, and they are not the same one.

1. *The measure is divided.* (B1) and (B3): what an entry receives is a mean of radiances with weights
   that sum to at most 1, whatever the number of lines.
2. *A response does not amplify.* (B2), and the same for the row a line reads at its end: with radiance 1
   arriving everywhere, the radiance it reads is at most the largest `r_j / (1 - phi_j)`.
3. *The loop contracts*, from both. Let `J` carry light that only passes or turns and `B` carry one broad
   response, both in radiance with the private unknowns eliminated (which needs the spectral radius of
   `M` below 1). If `J 1 <= 1`, the spectral radius of `J` is below 1 (no closed path passes for ever
   without loss) and `B 1 <= kappa (1 - J 1)` with `kappa = max r_j / (1 - phi_j) < 1` over the entries
   with `phi_j < 1`, then `(I - J)^-1 B 1 <= kappa 1`.

`kappa` is the factor of the transport **from one broad response to the next**. It is no bound on one
application of the equation, nor on one wave of a program: with `x = y + z`, `y = .4 x`, `z = .5 x` it is .8
while the unreduced iteration has the spectral radius .949. The waves are therefore stopped by section 6's
bound, which is read from the waves themselves. The bound of a sender's columns (flux out of flux in) and
the bound of a receiver's rows do not combine into a contraction either; all sums are stated on one side.

**What is enforced and what is reported.** (B1), (B3) and `phi_j <= 1` are made by this stage and hold by
construction; one that is missed by more than `numerics().gaze_row_excess` is a fault and stops the run with
the entry's name. (B2) and the row at a line's end belong to the cell as its builder made it. A builder's columns
conserve flux, and its rows then hold only to its quadrature: some out-entries of a real cell are above 1.
They are measured with the asset and printed; nothing is rescaled to make a sum come out right.
Statement 3 has conditions, and a real cell can miss them: where the printed `r_j / (1 - phi_j)` is above 1 it
promises nothing, and that the solve converges is what its waves show.

## 3. The measurement asks

The instrument is divided into beams of a fixed angular width (`GazeCounts::beam_degrees`), whatever the
number of pixels. A beam is a set of regular lines with weights that sum to 1. Each is followed through
passes, mirrors and glass to its first broad event, an emitter, or out of the scene. The event's row (the
answer to a line that carries `RADIANCE`) says on which unknowns of its cell the beam's value depends. Where
a cell answers with an element of a product of its callbacks, the callback gives that element as the
combination of in-entries and private unknowns it is (`Callback::row`); a cell that cannot is refused by
name. The rows are non-negative, so the cells are made at order 0. The cell is then in the solve.

**Demand** `w` of an unknown: with the transport held fixed, how much the measurement changes for a unit of
flux put on it, `w = c + A^T w` with `c` the instrument's rows. It is not a light and it is found before any
light is.

An object narrower than the spacing of the lines can be missed. The read's own lines then find it unknown
(section 8). It is found for certain once the read's front half is done here, which is the next step of the
design and not of this text.

## 4. An asked entry looks out

A face of a cell in the solve is asked when what it could change exceeds the **price** `lambda`:

    D(face) = max over channels of  sum over its in-entries of  w_i nu_i  >  lambda s_c

`D` is the change of the measurement, in beams and summed over them, if the light arriving on the face rose
by one unit of radiance. `s_c` is 1, and for a cell the instrument sees directly the smaller of 1 and the
cell's own part of the measurement (the weights of its first events summed): a cell looked at directly is
asked in full however small it is in the picture. A face is asked at most once and stays asked. The price
falls as section 6 says; at 0 every entry that has any demand is asked.

The asked entries of a face then look out together, from its own side. For each of the `s x s` directions of a
square the face's points are carried along the direction to the first face they meet, by a raster with depth.
A piece that fills its grid cell has the `q x q` points of a lattice there, any other its own `q x q`, each for an
equal part of its area; a point carries `nu_i / (s^2 q^2)`, so (B1) holds by counting. The point's place on the
face met gives the piece, the direction its square (divided where it lies on a boundary, never counted twice).
Across a shared face it is the hand-over, by the directions of the receiver's square (the full solve's is by the
sender's: the same measure, another quadrature). It gives `mu_ij`, `sky_i`, `lost_i`.

What is regular and what is drawn: the square is divided into `s x s` cells with one direction in each, and the
lattice of each direction is shifted to one of `s x s` places within the lattice's own cell. Which place goes with
which direction is a fixed rule that makes any two of the four numbers (two of the direction, two of the place)
even over `s x s`: the `s^2 q^2` places of an entry are all different, and no side of the piece goes with a side of
the square. (There is one for odd `s` and for 4, 8, 16, ...; for another even `s` every place is drawn by itself.)
Drawn are, by the stream, each direction and each place within its own cell, and a turn of the places as a whole
for every face and square. So a look is right in the mean over them. Its error falls with the number `s^2 q^2` of
its lines, a little faster than the root; a small lamp or an opening asks for directions, not for points. (Directions
and places on one lattice with a single turn, nothing else drawn, are worse: the edges of a lamp and of an
opening often run along the axes, and a whole row falls on one side of them at once.)

**A sky with nearly all its light in a few degrees** is found by few directions of a look, and as all pieces of a side
share the look's directions, the whole side is too bright or too dark at once: a tint that changes with the stream, not
grain. What counts is the number of directions a side of the whole square, `look_side` times the `K` of the cell. What one
stream scatters by, the mean of an asked side, for a sky like a clear evening's and one twenty times brighter in the
lowest 11 degrees than above (24 streams, cells of 4 bins and `K` 4):

| | `look_side` 4 | 8 | 16 |
|---|---|---|---|
| two boards, evening sky | 1.6 % | .8 % | .2 % |
| a room with one side open, evening sky | 2.8 % | 1.7 % | .5 % |
| two boards, bright horizon | 13 % | 7.7 % | 2.4 % |
| a room with one side open, bright horizon | 32 % | 13 % | 4.0 % |

With `K` 2 the evening sky gives 5.0 and 11.5 % at 4, 2.0 and 3.5 % at 8, .6 and 1.4 % at 16. Directions of their own for
every piece would make no piece better: the same error would differ from piece to piece and show as patches, for up to
as many times the drawings of the regions as pieces share a direction.

Nothing here depends on the order in which cells were touched, nor on the threads: cells are taken in the
order of their numbers in the world, never of their first meeting.

## 5. What comes through

Of the light from `j`, the seen cell's own operator says which share its broad surfaces sent (`y_j`) and
which share only came through (`phi_j`). **How much comes through is thereby fixed:** its weight is
`P_i = sum_j mu_ij phi_j`. What is not known is where it comes from. Each asked entry finds that in exactly
one of two ways:

- **by lines** of the entry, from those that leave the seen cell again without a broad event in it. At every
  point of the look that meets an out-entry with `phi_j > 0` one way through the cell is drawn, with a chance `c`
  in proportion to what its branches send; one that ends on a broad surface of that cell, at once or after its
  mirrors, brings nothing: the look has answered it. The lines are taken from all these points in proportion to
  the measure of the point times `q / c`, `q` the largest channel of the weight that passing and turning leave,
  and each carries `(P_i / N) (weight / q)`. No way is refused, so one that lets little through has its due. The
  sum is never above `P_i`; it is right in the mean but for the usual ratio of sums, which falls with the number
  of points. A line goes on through further passes and turns to its first broad event, an emitter or out of the
  scene. The number follows the demand,
  `N = ceil(D_i / line_price)`, frozen with the choice of the way before the first is drawn;
- **in the field**, open only where nothing seen turns light and the row `(K nu)_j / nu_j` of every
  out-entry seen is at most 1: the seen cell's `z = K x` takes part like `y`, and these rows stand for `phi_j`
  in `P_i`. No line is drawn. The light is averaged over the entry it passes, so an edge seen through an opening is as
  coarse as the entry. The straight light of lamps does not go this way (section 7).

Every threshold on a line's weight (the cut, the survival of a sharp branch) is relative to the weight the
line started with: an entry's measure can be far below any absolute one. An entry with `P_i` at most
`gaze_row_excess` of `nu_i` draws none: that is less than (B1) allows it to miss, and is booked as unknown. One
that finds no way through at any of its points, tried again with other numbers up to `GazeCounts::max_tries`
times in all, takes the field's way for its free passage and books the rest as unknown.

The lines decide only where the light comes from, never how much there is: every drawn system, with many
lines or one, keeps the bounds of section 2, so the number of lines is a matter of accuracy. (The inverse of
a system drawn once has a bias of its own, which falls with the number of lines.) `phi_j` is the mean of the
out-entry; where `i` sees only a part of `j` the true share of that part can differ, an error of the entry's
size like every mean over an entry.

## 6. Demand goes back; the region grows

What `i` depends on receives demand: `w_j += w_i mu_ij / nu_j` on the seen out-entries, and the demand of
the line ends' rows on the unknowns of the cells they met. A cell applies the transposes of its own blocks
once a wave to the demand that has come in since the last, private unknowns included:

    w_p += E^T w_y + M^T w_p        w_x += O^T w_y + S^T w_p + K^T w_z

A cell joins the solve when what it holds could make a face of its own be asked, a channel at a time:

    T = sum_j nu_j (r_j w_y,j + phi_j w_z,j) + sum_k m_k w_p,k + sum_i nu_i w_x,i  >  lambda

By (B2) `T` bounds `D` of each of its faces, now and after any number of its private bounces. A cell that
reflects nothing does not join for demand it cannot use. Until it joins its demand is held. The increments
of a wave are those of the wave before, not of the cells already done in this one. One wave is a cell's
blocks and the looks of its entries: what arrived gives `w_x`, and the asked entries pass it on at once; a
private unknown takes one wave a bounce.

**When the waves end.** Every increment is non-negative. While no face is newly asked and no cell joins, the
transport is fixed. Let `W_n` be the sum of the increments of the last `L` waves. If at every coordinate
`W_n <= r W_(n-L)` with `r < 1`, then all that is still to come is at most

    R = r / (1 - r) W_n          coordinate by coordinate.

(`W_(n+1) = A^T W_n`, so the comparison repeats itself every `L` waves.) Sums over windows are compared and
not single waves, because demand that goes round a loop comes back to a coordinate only every few waves; `L`
is 1 and doubles until a window proves something. The waves end when, with `w + R` in the place of `w`, no
face not asked of a cell in the solve is over the price and no other cell has `T` over it. Two things are
left out of the comparison: an unknown with `m = 0`, whose demand reaches no in-entry; and what joined or
was asked in the wave in which its whole demand came, for which nothing changes in the waves before. Nor
does demand that is held need a comparison: it is passed on to nobody, and since every increment is `A^T` of
the one before, what still comes to it is bounded by the same `r / (1 - r) W_n` as soon as the comparison
holds at the unknowns that pass on. So a cell that is not in the solve keeps its demand by unknown, for the
wave in which it joins, and of each wave only the one number by which its `T` grew. Demand held from an
earlier wave that is released, by a cell that joins or a face that is asked, starts the comparison again. A
ratio not below 1 says only that nothing is proven yet; a run that proves nothing within
`GazeCounts::max_waves` waves is stopped and says so. At the price 0 the waves end when `R` is under
`numerics().solve_stop` of `w`.

A cell that never joins is **unknown**: it still blocks light and lets it through. It is not black, and
nothing is put in its place. A line of the read or of a look may propose demand; it never puts a cell into
the solve by itself.

**What is left out.** The demand held in the end, on faces not asked and on cells that did not join, times
the brightest radiance that arrives there, bounds the light that is missing. Printed is the demand held, in
beams, and not this bound: one very bright entry beside a lamp sets it, and at `held_most` .03 it allowed
3.9 times the light the measurement reads in the workshop and 829 times in the district. The light is
missing smoothly and makes the picture darker, never brighter.

A price on one face at a time does not bound that sum: many faces each just under it can hold much together, and a
surface cut into more faces would be asked less. So the price is not the last word. `H`, the sum of `D` over the faces
not asked and of `T` over the cells touched that did not join, is what the measurement could still change by, in beams;
it is read from what was touched and from nothing else. As soon as `H` is over `GazeCounts::held_most` times `B` the
price is halved, as often as it takes, and the waves go on from where they are: demand only grows, so waiting would not
bring `H` back. Nothing asked is taken back. The faces are thereby asked in the order of their demand, and what a run
leaves out is stated in one number that does not depend on how the world is cut. `held_most` is the quality knob,
`price` where it starts.

A price for each entry that would look out, with a joining priced by the values of the cell's blocks, asks
fewer entries for the same share held and is slower: a cell costs more than its blocks. In the district, 10
% fewer entries stood beside 1,376 cells for 1,143, and the frame took 5.9 % longer.

`B = sum_k c_k m_k` over the instrument's own rows is what the measurement reads when radiance 1 arrives at
everything it sees. It counts one broad response and not all bounces: all demand grows as 1 / (1 - albedo),
and a share of it would let a picture grow darker the brighter its walls are. For light that is even, .15 to
.5 of `H / B` is missing. **`H / B` is no estimate of the light missing where a bright source is behind what
was not asked:** with a bright lamp at the far end of ten panes, 13.5 % of the light was missing with 2.7 %
of `B` held, and 23.5 % with 7.8 %.

## 7. The sources, and the solve they drive

**The cells choose the sources.** All light of a source enters a cell in the solve as `a_i`, the flux on its
in-entries, or is laid on its surfaces by the source's own lines; it is never in `y`. So no question arises
whether a lamp's cell is itself in the solve: what it emits is taken here, what it reflects is taken there,
and each is counted once.

**The region finds its lamps as it finds its cells.** The looks and lines of sections 4 and 5 are a trace of the world: what they
came to is the part of it that this measurement needs, and that part stands for the whole. So a lamp takes part in what follows when
it is **met**: when a look of an asked face, or of a block, has come to its cell; when a line of section 5 has ended on it or found
its light; or when it is near a piece with demand (below). The solve reads the index of the
sources from the met lamps upward: a branch without one is left out, and nothing below it is read. The branches that stay
are as they are in the index, with the box, the power and the number of ALL their lamps. So a lamp that is met or lost changes no
branch that stays. (With the power and the box of the met ones alone every branch above such a lamp changed, up to the root, and with it the
chances at pieces the lamp has nothing to do with: whole areas of the district below flickered 8 % more on a slow walk.)

*What is lost.* A lamp that nothing met gives nothing in this step, and no draw makes up for it: this is a part left out, not one that
is right in the mean. It is small where the looks of so many faces have not found the lamp once. Below is what the lamps not met would have given: their
lines laid as well, at a tenth of the price, in % of the light that the lines to all lamps bring, by the demand; 8 streams, `normal`. (Of near lamps only
the part that their lines bring is in it.)

| | lamps | met, by stream | light of the others: mean, least and most |
|---|---|---|---|
| Sponza by lanterns, a hall | 6, 52 | all | 0 |
| a district | 655 to 669 | 654 to 669 | .001, 0 and .005 |
| 8 times the district | 2,867 to 2,916 | 1,675 to 1,796 | .021, .011 and .034 |

The number of lamps in the world moves with the stream too, for a node that is open counts as the lamps in it.
Which lamps are met hangs on the stream. What the lost lamps leave dark can be one small place, which a share of the whole does not show.

*Late lamps.* The sources begin before the waves have ended (below). A lamp that is met only after that is covered when they have, by
the pieces that are not laid anew, at the price the others had: the late lamps make a tree of their own for them. In 157 frames of
the scenes below and of the larger district there was none.

Of a source with a field form two parts reach an entry, and they are taken by two different steps:

- **its straight light**, by free passage only. What such a source sends is `e` of its cell, on the faces of
  the cell's region: the emission after any scattering inside, so that a shade that glows gives light where
  its bulb is hidden. For one piece of a face and one lamp it is parted by whether the lamp's cell is the
  first region met or another is passed before it, and each part has one answer:

  | the entry, on its piece | lamp's cell met first | another region passed before it |
  |---|---|---|
  | *near lamp*, asked by lines | the look | the entry's own lines, where they met the lamp without a turn |
  | *near lamp*, asked in the field | the look | connections |
  | *near lamp*, not asked | the look | connections that pass another region |
  | *other lamp*, asked by lines or not asked | connections | connections |
  | *other lamp*, asked in the field | connections | connections |

  *Why not in the field.* What a cell passes on so is averaged over a piece of its face and a square of directions. Scattered light bears that; a lamp's
  light comes from one narrow direction and would be spread over the whole square: beside a ball in its box the lit floor had half of its light, the
  ball's shadow twice, and 1.0 % of the floor's light lay elsewhere. So a cell passes on `K (a - l)` of the light `a` of the sources on its
  in-entries (`CellSource::onward`), `l` the straight light of lamps in it: what of `a` came from the emission of a lamp's cell by a look, a line that was not
  turned or a connection. Its broad surfaces answer to all of `a`. And the entries behind it get the lamps by connections, which take what the cell lets
  through of a straight segment. The sky, which is wide, passes on in the field, and so does what the lines met after a turn. The light of lamps by turns
  from their own side is never laid on an in-entry: its lines go through the cells to where they land. On the floor of `blog_spheres` (8 streams
  against 24 with fifty times the lines) the whole light is then .04 % off (se .20), that under the balls' boxes .7 % in place of 5.9 %, and a small patch
  there 16 % in place of 25 %, with 1.6 % more connections (`checks/backend/gaze/past_the_field`).

  Where connections answer for what is passed, what the entry's lines met of that lamp without a turn is
  left out. A lamp is **near** a piece when its region touches it, is closer to it than the piece is wide, or
  spans at least the share `GazeCounts::lamp_share` of the hemisphere from it, by solid angle
  (`World::sources_near`; there are few, for each takes its share). From such a lamp a connection is right in the mean only,
  and from one in the piece's own plane it brings nothing, both its cosines being 0. A lamp that spans little of
  the hemisphere is not near, however fine the look: which of the look's directions meet it changes with every
  stream, and the light of a whole lamp with them.
  - *The look* gives `sum_j (mu_ij / nu_j) e_j`. A piece that was not asked does it for its near lamps alone,
    passes no demand and draws no line.
  - *A connection* is a line from a point on the piece to a point on the faces of the lamp's cell, with the radiance
    `e_j / nu_j` of the out-entry that holds that point and direction, times the transmittance of the segment between the
    two regions. Its flux is put on the in-entry that holds the point and the direction. **Every piece covers all
    lamps met:** a strong one has lines of its own, for certain; the weak ones share a line, and which of them it goes to is
    decided by a number.

    *Where it ends on the lamp.* Of each side of the lamp's region that faces the point on the piece, the line aims at the
    rectangle about the pieces that send light, chosen by its solid angle from there times its mean radiance, and in it
    evenly by the solid angle. What it brings is divided by the density of that, so one line brings at most what the lamp
    can send, however near it is. A piece of a side that sends anything is in the rectangle, be it the emitter's or that
    of a shade that glows by scattered light, so nothing the lamp sends is out of reach and the mean is right for every
    lamp; and a part with little light is met seldom and brings no more for it. (By the solid angle of the whole sides the
    error by piece was twice as large in the hall of the table below and 1.6 times in the district: a small emitter in a
    large region was mostly missed.) A lamp that sends its light by its own lines (below) states no form on entries: every side of it is aimed at whole.

    *What is strong.* A met lamp or a branch `N` of the index that holds one has at a piece `a` the **size**

        s_N(a) = P_N / (pi d^2) min(1, (h + r) / d),    d = max(distance of the middle of a from the box of N, r / 2),   r = sqrt(A_a)     (SIZE)

    with `P_N` the sum of the powers of all lamps in it, its box the one about their regions, `h` how far that box reaches before
    the plane of the piece; it is 0 where `h <= -r`, for then nothing of it lies before the piece. The size is what the lamps
    would send there at the nearest, with nothing in the way. A branch without a met lamp has the size 0. Its **worth** is what that changes in the measurement:

        U_N(a) = G_a s_N(a),    G_a = A_a <w>_a,    <w>_a the mean demand of the piece's in-entries (and of the channels)                  (WORTH)

    *Who has how many lines.* With `c` the price of a line, a branch is opened from the root down while `U_N(a) > c`.
    What stands then covers every met lamp once (COVER):

    - a lamp by itself has `ceil(U / c)` lines, at least one, each for an equal part of it: nothing is left to chance;
    - a branch with `U <= c` has **one** line, and that is a draw. It goes down to one of its lamps, at a fork with the
      sides `L` and `R` to `L` with the chance `s_L / (s_L + s_R)`, and what it brings is divided by the product `p` of
      the chances on its way.

    *No line stands for more than the price.* The size of a branch is never less than those of its two sides together: the
    powers add up, or one side counts for nothing, and a box inside a box is no nearer and reaches no farther before the plane, so with `d` and `h` of the
    branch in the place of its sides' own each of the two only grows,
    `s_L + s_R <= (P_L + P_R) / (pi d^2) min(1, (h + r) / d) = s_N`. So along the way down the chances telescope:

        p = prod s_child / (s_L + s_R)  >=  prod s_child / s_parent = s_lamp / s_N,      hence   G s_lamp / p <= G s_N = U_N <= c           (PROMISE)

    and a lamp by itself has `U / ceil(U / c) <= c` a line. The index's own bound (13) does not do here. It caps a branch by
    the radiance of its brightest lamp, and two sides that are each at the cap are more than their branch: a line then
    stood for up to 8.8 prices. The promise is one about sizes. A size is a measure and no strict bound: a line can bring
    more where a corner of the piece is much nearer to the lamp than its middle, or where a lamp shines far stronger one
    way than in the mean.

    *Why the mean is right.* Each branch and each lamp that stands has a number `u` in [0, 1). At a fork whose first side has
    the chance `q` the line goes there where `u < q` and goes on with `u / q`, else to the other with
    `(u - q) / (1 - q)`: both are even again. The further lines of a lamp have `u` plus the `k`-th number of the binary
    radical inverse, modulo 1, each even by itself. The points on piece and lamp are those of a lattice moved by numbers of
    the stream. Over the streams a branch's line comes to a lamp with the chance `p` and is divided by it, so the mean is the
    light of every met lamp in it, whatever hides them. Who is opened hangs on sizes and demand and on none of these numbers.
    Nothing is scaled and nothing left out: a branch without a line is one that lies behind the piece. The size knows
    nothing of walls: a bright lamp that nothing sees costs its own lines and takes none from the others. Each run
    prints what was left to the draws: the share of all worth in branches with one line, and of it the worth of the lamps
    that no line went to.

    *The price.* With `T` the worth of all lamps met at all pieces with demand together, and `W` the demand of all these faces,

        c = T source_price / W = T / n,      n = W / source_price                                                                  (PRICE)

    So `n` lines are asked for, one for each `source_price` of the demand, and they lie where the lamps are worth most. There are
    more of them than `n`, for a lamp or a branch that is worth less than `c` at a piece still has its one line. Neither the unit
    of length nor the strength of the lamps changes who has how many. (As a share of the mean worth of a piece the price made
    the number of lines follow that of the pieces, and a scene of few large faces had next to none.)

    For `T` the middle piece of a face stands for all of the face's, but for the lamps that are nearer to it than the face
    reaches from it: these every piece is asked about. That gives .94 to 1.00 of the sum over every piece in six scenes,
    for a tenth of its time in the district. (With the middle piece for all lamps it was 29 times the sum in `blog_spheres`,
    whose lamp is close to the middle of a large face, and .30 of it in `workshop`.)

    The price moves with the camera and the region. That changes only the lines of those whose worth lies between the old
    price and the new, and what they stand for is about one price each.

    *What the count buys.* Let `X` be what one line brings to a part of the measurement, whichever part, and let it lie in
    `[0, c]`. Then `E X^2 <= c E X`. Lines of different pieces, lamps and branches have numbers of their own, so they are
    independent and their variances add. With `L` the light which that part gets by them, the sum of all `E X`,

        variance <= c L,      relative error <= sqrt(c / L) = sqrt(T / (n L))                                                      (ERROR)

    So four times the lines halve the bound, and a part that gets little of what the lamps could send, `L` far under `T`, is the
    worse for it. The proof has holes:

    - `X <= c` holds for the sizes (PROMISE) and not strictly for the light. A corner of a piece can be much nearer to the lamp than
      its middle, a lamp can shine far stronger one way than in the mean, and the entry that the line falls on can have more
      demand than the mean of its piece, by which the worth is taken.
    - The further lines of one lamp at one piece are not independent: they lie evenly. Points that lie evenly are as a rule better
      than independent ones, and where the light is smooth over them much better; that they are never worse is not proved here.
    - It is the error of this step alone, for a given region. That of the looks, of the waves and of the read is not in it.

    `source_price` itself, .01 in `normal`, is a choice and no result: nothing here says how small the error should be.

    *Why nothing jumps.* The number `u` hangs on the stream, on the piece, and on the lamp the line ends on or, for a
    branch, on its box and on how many lamps it holds: on no place in a list, no frame and no camera. The box alone is
    not enough. A lamp that reaches round the others gives a child the very box of its parent; the child would then get
    the parent's number, which is known to have led to the other side and is no longer even, and the mean would be wrong.
    A child holds fewer lamps than its parent, so the two differ. (It happens at 5 of the 667 forks of the district below,
    and at none in the two other scenes.) Where a branch opens, the side its line went to keeps `u` and with it the line,
    and only the other side gets a number of its own; a lamp that gets a line more keeps the others where they are, each
    a little lighter. A lamp that is met or lost changes one fork, the lowest that holds it with another met one, and the price by
    its own worth; the lines elsewhere stay. What a closed node of the world holds is counted and its power summed as if it stood open, so
    opening it leaves the numbers and the chances above it as they were.

    *Why the demand may weigh here.* Draws dealt over a face by the demand all go elsewhere when the demand moves, for the
    borders between lamps and pieces shift under every one of them: a step of a millimetre gave a face other lamps, and its
    light jumped as a whole. Here no line's way knows the demand. The chances at a fork are of sizes alone, that is of the
    places of the piece and the lamps, and the points hang on the piece and the lamp. The demand says only how many lines
    there are, and one more leaves the others.

    *Pieces laid anew.* The sources begin before the waves have ended, and the few pieces that changed since are laid once
    more (below). They are laid at the price the others had (`LampLedger::line_worth`): the sum over those few pieces
    would give another.

    *Near lamps* have lines like any other, for the light the look does not bring, and are in `T`. They span much of the
    hemisphere, so they have many: in the first table below .32 of .42 million in `blog_spheres`, .29 of .69 in the hall,
    .37 of 1.86 in the district. Where such a line meets the lamp
    first it ends there, for the look has brought that light.

    *What it does.* One frame, 960 x 540, `normal`. "Draws" is what stood here before: as many lamps drawn from the index in proportion to their
    bounds, half of the draws to the lamps the face had seen. Segments are those that were followed; the seconds are those of this step with the
    sky's connections in a later frame, wall clock, 48 threads, medians.

    | | draws, about | lines laid | segments, draws | segments, lines | seconds, draws | seconds, lines |
    |---|---|---|---|---|---|---|
    | 6 lamps, Sponza | 65,000 | 146,788 | 54,676 | 94,879 | .059 | .040 |
    | 52 lamps, a hall | 430,000 | 685,602 | 330,900 | 322,632 | .107 | .047 |
    | 668 lamps, a district | 450,000 | 1,856,578 | 373,101 | 901,396 | .176 | .183 |
    | `blog_spheres` | 420,000 | 423,372 | 344,919 | 87,633 | .154 | .023 |
    | `workshop` | 470,000 | 474,150 | 359,762 | 134,562 | .132 | .023 |
    | `reading_room` | 610,000 | 616,163 | 140,488 | 56,126 | .291 | .034 |

    Many lines end before their segment: at a lamp met first, behind a side, or on a way along which the lamp sends nothing.
    In `arcade`, which has no lamp with extent, nothing changes. In the district the lines are four times what is asked for: its
    pieces have many lamps and branches that are worth less than a price, and each of these has its one line.

    The seconds are of lines to all lamps. Taken by turns, finding the met ones added about .005 in the first three.

    That only met lamps have lines saves none of them. In the five others of these scenes every lamp is met and all lines are those to all lamps. In
    the district 8 times as large, where 1,675 of 2,881 are met, there are 2,728,535 lines and 1,467,425 segments; with all lamps it was 2,719,050
    and 1,416,682. Two things add lines there: the price is 4 % lower, for `T` is less, and a branch is weighed with lamps that are not met, so it is
    opened sooner. What is saved is that this step reads none of the lamps not met; the index itself still holds them all.

    The errors with more lines, over 8 streams, by piece and by whole face, in % of all light of the lamps there without that of near lamps:

    | `n` | 6 lamps, Sponza | 52 lamps, a hall | 668 lamps, a district |
    |---|---|---|---|
    | draws | 28 / 7.9 | 16 / 3.7 | 34 / 11 |
    | 300,000 | 5.5 / 1.3 | 10 / 2.1 | 18 / 4.2 |
    | 1,000,000 | 3.0 / .7 | 5.9 / 1.2 | 12 / 2.7 |
    | 3,000,000 | 1.7 / .4 | 3.4 / .7 | 7.7 / 1.8 |

    (ERROR) lets ten times the lines take the error down by 3.2; by piece it falls by 3.2, 2.9 and 2.3. `normal` asks for 65,000, 430,000 and 450,000
    lines in these three.
- **its turned light**, by a mirror, glass or a narrow lobe that the line met BEFORE it entered the lamp's cell:
  what the lines of section 5 meet after such a turn. For a face that was not asked it is unknown. A lamp whose own
  cell turns light has no part here: its own lines bring what is turned there (below).

  A face has few such lines, and a ball shows it the lamp small: one that finds it lights a whole patch, and most find none. In a frame that
  sends the lamps' light by turns from the lamps ([`read_halves.md`](read_halves.md) 3c), the solve takes that light from there too
  (`gaze::add_turned`). A line of an entry keeps which way it came to the lamp and what turned it last (`EmissionMet::way`, `turned_by`), the
  same words by which a line of the read is told what to leave out. What it met so waits (`GazeCounts::turned_later`) until the pairs of a lamp and a cell are
  known. For the pairs that are brought it is dropped; that of the others is added as ever. The light of the pairs is laid where the line of
  each tile landed, as that of a source without extent is (below), in the cells of the solve alone, and kept as `TURNED` (11). Nothing has to be
  known earlier for it: the sources begin while the region is still being found, the pairs are chosen by the demand of the whole region, and
  the light is driven after both. A lamp by its own lines is left out, for these bring all of its light.

  *What it does.* `blog_spheres`, 16 streams, the light on the patches over the streams: the two patches of the ceiling over the mirroring ball have between
  .035 and .161 by the lines of the faces, between .038 and .049 so (.044 is the middle of 24 frames with fifty times the lines). The spread of a
  patch falls from 37 to 17 % on the ceiling, from 75 to 20 % on the floor and from 20 to 2 % on the red wall; with the light by one lobe too
  (`turnedlobes`) it falls from 15 to 2 % on the green wall by the gold ball. Held against the lamp unfolded in a mirror
  (`checks/backend/gaze/turned_solve`): .3 % off.

So a line keeps what it met apart, by source cell and by whether it was turned on the way. The emission of a
cell that a line meets is the emitter itself and what the cell's own surfaces scatter of it: at an end on a
lit shade the known part of the row belongs to it, and is left out with it.

- *A lamp whose light has no form on entries* (`Asset::emits_by_lines`) sends its light by its own lines: the cell
  gives no such form, or asks for its rays, as a formula cell does where its table has a line that an event sent on as
  a line (a mirror, glass, a coat, a straight pass, a narrow lobe). What of that light meets a broad surface of the
  lamp's own cell first belongs to the cell and not to a frame: it is followed once, with the asset, through the cell
  alone, as many lines for each private unknown as the asset's other lines have for an entry. What they lay, `l`, is
  settled inside, `p = l + M p`, and `e = l_y + E p` is that cell's emission: the glow of its shade, which looks,
  connections and ends take like the `e` of any lamp. The error those lines leave is kept with the asset, and no
  further frame averages it out: of the glow of one shade, 5.3 % at 4 bins and 4 squares, .7 % at 8 and 8, with one
  line a side. All else, what leaves the cell straight or turned, is taken like a source without extent below: the
  lamp's own lines bring it in the frame, end where they meet a broad surface of their own cell first, and no look,
  connection or line counts it again. They are found by a look that meets the lamp's cell or by a connection that
  comes to it with nothing in the way, by any face of the solve, and then serve all. A connection goes only to a lamp that was
  met, so a lamp of this kind that nothing met sends no line at all, neither to the faces nor by a mirror. One that a look met is
  found by that look, and the connections find only those that are near a piece without being seen by a look, or that a line met.
  A frame can miss such a one too, and
  nothing divides by the chance of that. But a line that stands for a branch of worth `U_N <= c` goes to the lamp with a
  chance `p >= U / U_N >= U / c` (PROMISE), or the lamp has lines of its own. So with `x` the sum of `U / c` over the
  pieces that see it whole, it is missed with a chance of at most `e^-x`, and what the mean is short of is at most
  `x c e^-x <= c / e`: about a third of one line's price, for each such lamp. Nothing says where such lines go: they start
  evenly by the lamp's power, and only what they find divides them (below), so beside a small part of a large world most of
  them are lost.
  (The Field read of a floor of coarse bins reads the light of a lamp by its lines 6 % short in the full solve and 10
  to 14 % in the gaze at 8 bins a side, and right at 32: the read of the bins, not the solve, whose floor is right to
  .5 %.)
- *The sky*: to an asked face its look gives the directions that meet no region. What of the sky comes through a cell
  that is met first is taken as a lamp's light is, by the last row of the table: by the entry's own lines; or, for an
  entry that takes the field's way, in `z` of that cell if it is in the solve, else by connections. To a face not
  asked connections bring all of it. A connection to the sky is a direction drawn by the sky's own law, or by the
  cosine where it has none. The sky has no place to aim at: these connections stay draws, one for every `source_price`
  of the demand on the face, and none of them goes to a lamp.
- *A cell's own lamp on its own surfaces.* `p` holds no emission, so where a row reads a private unknown
  (a line's end, and the camera's first event) the emission that the cell's own lamp put there,
  `(I - M)^-1 e_p`, is read beside it as known light.
- *A source without extent* (a point, a spot, a sun, also one with an angular width) cannot be met. Its own
  lines start from it, are aimed at what the cells in the solve span as seen from it and not at the scene,
  and are followed to their first broad event; they are laid on the cells in the solve and dropped elsewhere.
  No connection, no look and no line takes it again. The law of a spot is summed over 8 x 8 parts of what one
  line stands for, an error that more lines take away and more frames do not: 1.7 % of the light of a spot
  that ramps from .1 to .15 radians with one line on its whole cone, .3 % with ten. Because a line of section 5 reads what ARRIVES at its end
  and not what was laid there, the same light is also kept before the response, by private unknown or, in a
  cell whose rows are on in-entries, by the in-entry the lines crossed. What a source inside a cell's own
  region brings to such a cell is booked as unknown. What would reach the region from it by a mirror outside
  the span is not looked for: a run says that there is such a source, not how much light that is.
  *Where more lines go is said by the lines themselves.* No face says where light goes that turns on its way. The lines are
  sent in rounds. In the first each tile has one line, whose light is laid like any other's. A tile is then *divided* into
  its quarters, each with a line of the next round, and so on with the quarters, where one line may be wrong by more than
  its share. Light counts by what it changes the measurement by.
  - *Any light: the share `s = line_price / B` of the light that all lines of the first round bring together*, with `B` what the
    measurement reads under radiance 1 (section 6). It is the price as a look's line has it: that line stands for `line_price`
    beams of the `B`, under even light for the share `s` of the measurement. What one line adds to the scatter of the
    picture goes with the square of its tile's share of the whole, however many other lines there are, so the limit is a
    share of the whole and no multiple of the even share, which would divide a scene the finer the more lines it has
    already. Two things have to be over it, *the light to be expected in the tile* and *how far the lines about it lie apart*:
    a line stands for its tile by the light of one place, and where all places have the same light it is right with one line,
    however much that is. So the smaller of the two is held against the share. A tile far over it is divided several times at
    once, into 4, 16, 64, until no part is expected to be over it.
  - *Light after a sharp turn* (of a source that has no sheet: any light): *an even share* of the first round's lines, one
    division a round. The finer of the two holds.

  A divided tile has two estimates of the same light: its own line, and its `n` parts. They are joined by the numbers of
  their lines, whose densities stand in that ratio at every way of the tile: `1 / (n + 1)` and `n / (n + 1)`, and what the parts
  count is parted again where one of them is divided. So every line carries light.

  *Why the lines that the faces ask for do not do alone.* Every face is given one at least, so a small face sets the size of
  the tiles before it whatever it asks. In the arcade of Sponza under the sun 79 % of the light that the measurement gets from
  these lines lay in tiles set by a face that asked for less than one. A lower price only catches up with that at first: at a
  quarter of it over half of the light still lay in tiles as large as before. Of 8,000 lines 24 brought half of the light
  of a shaded wall, each by one patch in the sun, and the wall had soft blotches in their colours.

  **What is to be expected in a tile is told by the lines beside it, never by its own.** Were a tile divided for what
  its own line found, that line would count little when it found much and whole when it found little, and the light
  would be short: on a row of tiles with one bright spot by 4 % where the spot covers six tiles, by 36 % where it covers
  a third of one. The expected light is therefore the mean density of the others in the smallest square of the division
  that holds any; against the share `s` the largest of that and of the densities in the next two squares round it, for
  beside the edge of a shadow the nearest lines can all be dark. How far they lie apart is `sqrt(<f^2> - <f>^2)` of
  their densities `f`, weighted by their tiles, times the tile, and the largest over the same three squares. The light
  of all lines that it is compared with leaves the tile's own line out as well. Then a line's weight and its light are
  independent, and by induction from the last round every tile's estimate is right in the mean whatever the lines before
  it found (the check `line_tiles`). The price: a spot smaller than a tile is seen only by its own line and draws its
  neighbours' lines instead, and what that line brings lands whole on one patch: where such light comes rarely, a soft
  bright patch in the shade. *Tiles are finer where the lines can meet mirrors and glass*, by what the cells say and by
  no line of the frame. With `r` the largest share of the light entering by a face that a sharp surface behind it sends
  on (`R` of section 2, `first_rays`), a tile that can meet such faces may stand for `1 / (6 r)` of what it might for
  all the faces it can meet, and never for more than that. So what is turned of one line is at most a sixth of what a
  line may carry there; a varnish that turns 5 % asks for nothing. The 6 is a count: a tile stands for between a quarter
  and the whole of what it may, so 4 divides nothing where the turning cell's own demand has made the tiles small
  already, and with it the shade of `arcade` still had such a patch in one frame of 32; with 6 none that lines sent
  beforehand, and thrown away, did not have as often; with 8 `workshop` sends an eighth more lines. The four corners of
  a tile, over which light that no read finds is spread (section 8), go the ways of all landings of the tile's line in
  one walk that parts where they do (`follow_ways`): behind glass a line lands dozens of times, and nearly all of their
  ways is common. At 480 x 270 and `normal`, against lines sent beforehand and as many again after them:

  | | lines | segments | scatter on a patch: direct, turned, unfound |
  |---|---|---|---|
  | `arcade` | 124,000 to 67,200 | 141,000 to 80,000 | .96, -, .43 |
  | `workshop` | 44,800 to 31,400 | 269,000 to 262,000 | .92, .48, .41 |
  | `reading_room` | 654,000 to 340,700 | 1,266,000 to 646,000 | .97, 1.05, - |

  Divided for light after a turn alone, for any light by its share of the whole as well, and as it is, only where the lines
  about a tile lie apart too; 480 x 270, `normal`, the scatter over 8 streams of areas 17 pixels wide, over their light:

  | | lines | scatter by areas |
  |---|---|---|
  | Sponza's arcade, sun | 23,700, 44,800, 39,000 | .231, .201, .203 |
  | its gallery | 22,700, 33,800, 31,100 | .109, .086, .082 |
  | its court | 44,800, 60,800, 52,800 | .079, .079, .078 |
  | `arcade` | 64,800, 106,900, 71,800 | .011, .011, .011 |
  | `reading_room` | 341,800, 404,300, 366,300 | .039, .039, .039 |
  | `workshop` | 31,200, 67,800, 34,300 | .069, .069, .069 |

  The means are level. What the lines about a tile all miss, a thin shadow or a thin strip of light, does not divide
  it: the light stays right in the mean, and a tile with `q` times its share of light, of which such a thing takes the part
  `a`, is wrong by `q sqrt(a (1 - a))` shares, never by more than `q / 2`. Of the tiles that this leaves whole nearly all
  hold less than 4 shares (99 % in `arcade`, all in the workshop, the court and the gallery, 89 % in the reading room), none 16.
  In Sponza's arcade, where the shade has its light from a few places in the sun, the last two are level within 1.2 % over
  16 streams.
  The number of these lines follows the same price as a look's (`line_price`), and so does their cost: the
  reading room at 32 x 18 with every cell in the solve and nothing asked follows 16 million lines at the price
  1e-3, 99 s of a frame on 12 threads, and 18,000 at the price 1, 31 s, with the mean within .4 %.

**The sources begin before the waves of demand have ended.** The last waves mostly prove that nothing more
comes. After the first `GazeCounts::still_waves` waves in a row in which no entry looked out, no cell joined
and the price did not fall (two in `render_gaze`: one wave can change nothing between two that do, and after
two in a row a few entries were all that came), the light on the in-entries (looks, connections, the sky) is
laid on the region as it stands, by a second team of threads beside the waves. What changes afterwards is
laid anew when the waves have ended, a piece of a face at a time: the pieces of a cell that joined since;
those with demand on an entry that had none; those of a face asked since, whose light had come to them as to
a face not asked; and those with an entry that takes in the field what comes through a cell that joined
since, for connections had brought the light past that cell and now its `z` does. What such a piece had is
taken away, so nothing is counted twice. The lines of the sources without extent are aimed at the whole
region, and follow last. The demand that decides how many connections a piece gets is the one of the wave the
sources began at; it changes their noise and not their mean. Which wave that is follows from the counts of
the region alone, so the result does not depend on the threads. For the same reason each team asks a view of
the world of its own for assets (section 1): the second sees those that were there and kept when it began,
and none that is made while it runs, and keeps what it makes to itself; so an asset is at times made twice.
When both have ended, those are kept where none alike is, and a cell that the sources alone met keeps the
asset they used. No light is laid on such a cell, for a cell in the solve had its asset before the sources
began.

**The sources drive the solve.** The light starts from what was found: `d_0 = b` with `b` the fluxes above,
`u = d_0`. A wave takes the unknowns whose light changed in the last wave, applies their cells' blocks and
the relations that read them, and gives the next change; `u` is the sum. An unknown that no light reaches is
never touched. The increments are non-negative and the transport is fixed, so section 6's comparison of
windows bounds the rest `R` here too. The waves end when at every unknown, a channel each, the rest is
under `numerics().solve_stop` of the light that is there. Against the brightest unknown, or against the light
of a whole face, a lamp would end them while the shadow beside it is still dark; and the result would depend
on how faces are cut.

Most unknowns come to rest long before the last. When a window bounds what an unknown can still get by half of
what the stop still allows, and few would stay open, it is *closed*: what its last wave brought is still sent on,
and no more is taken in. The light left out of a closed unknown is missing, by at most the same share, from what
it sends to the others; so with `c` the largest share left out of a closed one and `r` the rest of the open ones,
the waves end when `(1 + c)(1 + r) - 1` is under the stop.

At the end the emission is added: the read is given `y + e` on the out-entries and `p + (I - M)^-1 e_p` on the
private unknowns.

The order is a choice. Demand first and light after it is this version's, but for the overlap above; it needs
no light to decide the region.

## 8. What the read is given

The read is the full solve's, unchanged in what it computes. It is given the solution on the cells in the
solve. For a cell that is not, the assembly holds no entries. The read's interface has arrays by cell, and
the read prepares things for every cell when it is made; that work belongs to the read, is named and counted
apart, and is not the gaze's. When a line of the read meets a broad surface of a cell not in the solve, the
light there is unknown: the read adds what it does know (the sources' direct light), and adds the weight it
could not answer to a second picture, **`unknown`**, in the pixel's units. The two pictures are always
written together. `unknown` is held by unknown and not by cell only: an unknown of a cell in the solve that
nothing asked for and nothing lit is unknown too, and an element of a product counts by the part of it that
is made of such ones. A face that received demand and was not asked holds its direct light only, and that is
not marked in the picture: it is in the share of demand held (section 6).

*Nothing is copied by unknown.* The entries of a cell follow each other in the numbering, so a first number a cell is enough.
The solution stays with the cells (`FieldSolution::by_cell`): an unknown is said when a row of the read asks for it, and one inside
a block (section 13) asks its block, whose one number it takes by its share, with what the cell emits by itself on top. Only the
callbacks of a cell are given its light by unknown, cell by cell, for as long as they run. The rows on the unknowns that the states of
the Flight record are do not depend on the light: they are made once and kept with the asset.

**For the Flight read** the frame also gives the scattered light by patch, where the history was recorded (section
11): the record of [`readers.md`](implementation/readers.md) 7.1, "What the solve hands to Flight". It is made by the
cell's own callback, the one that makes `arrival_field` of all light, run once more on `x_C` in the place of `x` and
`p_C` in the place of `p`. Direct and turned light are left out, for that read measures them itself. A patch is *open*
where what it lacks is not known: it is made of an unknown that nothing asked for and that holds no scattered light,
or it holds no scattered light itself and the larger part of what can reach it comes by faces that received demand and
were not asked, for such a face holds its direct light only. (A small box far away has such faces, and a whole patch
of it can fill some pixels.) An open patch takes no part in the fit of its neighbours, neither with a point nor in the
spacing and the metric of the chart, and on a side of squares not in the nodes of its direction. An event that nothing
round it can answer is read by the Ray rule. It is made for every cell in the solve.

**For the Ray read and the Flight read** the frame gives the light that no line of theirs finds
(`gaze::unfound_light`, section 11): that of a sun without a width, a point or a spot that met a mirror or smooth
glass first. It has the form of `carry/unfound/unfound.hpp`, by unknown and by the places it comes from
([`read_halves.md`](read_halves.md) 3a). The frame's own lines (section 7) bring it: each says at every event it comes
to what turned it and where its light comes from. **The line decides what is laid, and with how much light; the four
corners of the tile it stands for only decide over what that light is spread.** They are sent the same way, through
the same cells and the same ray slots, and where all four come to one surface with the line, its light is laid evenly
between them, so that a receiver is lit as a whole and not patch by patch. Where one of them goes another way, and
behind a narrow lobe, the light stays where the line landed. So the light is right in the mean whatever is smaller
than a tile, a mirror, a hole or a bar; what the spreading adds is a blur of the size of the tile's footprint. Corners
that decided whether light is laid would not do: they are the same in every frame, and what lies between them is never
seen. A finer picture of this light is bought with more lines (`line_price`). On the 79 pixels of the arcade (480 x
270) that it changes by over 10 %, it adds 21.3 at `normal` and 21.7 with 170 times as many lines, where the walk of
`read_halves.md` 3a in its first form, whose fixed corners decided, goes from 22.6 to 21.9 on cells 12 times finer. It
is kept in the cells where a line of the measurement has a broad event and nowhere else: a line of the read that goes
on takes the whole solved light at its end, this light in it.

**The lamps' light by sharp turns** comes from the lamps too, in the frame of the gaze and its read (12):
[`read_halves.md`](read_halves.md) 3c. The solve gives it the number of the tiles, and takes the light where their lines
landed (above, "its turned light"). Its keys are `turnedpoints` (0: the lines of the events find this light),
`turnedmost`, `turnedmoves`, `turnedspeck`, `turnedfound`, `turnedsmallest`, `turnedlevels`, `turnedlobes` (1: the light
by one lobe with a width too), `turnedbare` (1: of points, spots and suns as well, by one lobe and by several, for the
picture alone) and `turnedsolve` (0: it goes to the picture alone).

**The lamps' maps.** The reads take the light that comes straight from a lamp by what the lamp sees: a map for each
piece of it, made by raster from the piece's middle, in which the edge of a blocker is widened to the penumbra of the
piece ([`read.md`](implementation/read.md) 7.2). They are made once a frame, after the sources, for the lamps
with extent whose light the solve took and which a read takes each for itself (`lamps_for_themselves`): all of them
where the world has no more than an event may connect to, else those that span `lampnear` of the hemisphere at a place
where a line of the measurement has a broad event. The lamps that are drawn have none and stay with connections; so do
the sky and the sources without extent. In the frame of the gaze and its read the camera's events in a group know most
lamps whole or hidden and ask the others by connections ([`readers.md`](implementation/readers.md) 7.1, "The edge of a
shadow"), so there the maps are for the events in no group alone, on curved surfaces above all; where there are none, no
map is made. What a map is not sure of goes by a line, as with the full solve. The size of a map goes by
the pieces that receive the light, there the exposed ones, here those of the faces asked
(`asked_pieces`).

**How many maps a lamp has goes by its use.** A map costs the same whether half the picture looks it up or a few
pixels do. The use of a lamp is the number of lines its maps take the place of in this picture: the events of the
measurement at which a read takes the lamp for itself, times the camera lines that a line of the measurement stands
for. The lamp has P x P maps a piece, P the largest of `mapside`, half of it and so on down to 1 for which the lattice
points of its maps together are no more than `mapprice` times its use (4, a count of the program); where 1 is too many
it has none and stays with connections (`map_side`). So all maps together have at most `mapprice` points for each line
they save, whatever the size of the world. The price counts points. A map has also a part of its cost that goes by the
triangles of the world and not by its size, which are set up and joined into surfaces for each of its five views: in
`workshop`, with 267,000 triangles, a map takes some .05 s on a thread, in `hall` some .001 s.

## 9. What a run prints, and what is held against it

Printed by every run: cells and entries in the solve, faces asked and stopped, cells with demand; looks and what they
drew, the entries they stand for and the items of their rows (section 13); lines and their segments; connections; the lamps met,
of how many, and those met late;
blocks' multiply-adds for demand and for light; waves and the rest that ended them; the demand held; the largest `r +
phi` and the number above 1, the largest row; the measure lost in looks; the cells met and how many of them never
joined; the assets made (their cost is in the seconds of the step that met them first); the weight unknown.

The solve takes counts and has no preset. `render_gaze` offers three, `quality=fast|normal|fine`; each sets `held_most`,
`price`, `line_price`, `mapside`, the most maps a side of a lamp's piece (section 8), the lines of Quill's places,
`cutside`, the squares a side of the raster by which open walls divide a face (`implementation/interface.md`, cuts),
`sourceprice`, the demand for which a face has a line to the lamps and a connection to the sky (section 7), and `apart`: `rule` with `normal`, which is section 13, `all` with the two others. `by=gaze` and `by=full` always tell all
apart. One of them given by hand is taken as given, and the run prints which came from where. `mapside` is 1, 2 and 4:
more maps make a half shadow softer and cost their time once a frame. `cutside` is 24, 24 and 96: in Sponza by lanterns
24 makes the first frame 10 % dearer and a later one 5.5 % than faces left whole, and 96 makes them 33 % and 11 % dearer and the
scattered light .7 to .9 points of 100 brighter than 24 (`limits.md`). The full solve takes the same count. `sourceprice` is .04, .01 and .0025: a
quarter and four times the lines and connections of `normal`. The price starts so high that `held_most` alone
decides how much is asked; with `apart=rule` it starts at .15625, so that the first waves do not lay out what the next
ones divide. Second frame, 480 x 270, one stream; the light is the picture's mean over that of the same read with nearly
everything asked (`price` and `line_price` 1e-3), then the root mean square of the differences of 8 x 8 blocks over the
mean:

| | fast | normal, where none is given | fine |
|---|---|---|---|
| `held_most`, `price`, `line_price` | .03, 10, .1 | .01, 10, .1 | .003, 10, .01 |
| `hall` | .9948, .0120 | .9993, .0081 | 1.0000, .0060 |
| `workshop` | .9960, .0095 | .9990, .0045 | 1.0022, .0044 |
| `district` | .9952, .0150 | .9971, .0122 | .9988, .0101 |
| `arcade` | .9905, .0176 | .9989, .0036 | 1.0002, .0008 |
| `reading_room` | 1.0012, .0053 | 1.0021, .0049 | 1.0014, .0020 |
| light missing on the first of ten panes with a bright lamp at the far end | 13.5 % | 1.7 % | none |

Another stream moves the blocks by .03 to .07 and the mean by up to .7 %; `normal` and `fine` differ by less than .01
in their blocks and .3 % in the mean. A `line_price` of .1 loses no light against .01 in the arcade and the reading
room, the two with the most lines from sources without extent: the means differ by at most .08 %, blocks of 30 x 30
pixels by .1 % to .5 %, and what differs with one stream is not what differs with the next (correlation .2 and -.6).
The table was made with `apart=all`, before the faces were divided at the cuts. `normal` with `rule` beside it, the same measure with Flight, two streams, each against its own
reference:

| | `apart=all` | `apart=rule` |
|---|---|---|
| `hall` | .9981, .0117 and .9997, .0113 | 1.0016, .0122 and .9986, .0119 |
| `workshop` | .9975, .0128 and .9980, .0178 | .9962, .0244 and .9987, .0272 |
| `district` | .9984, .0211 and .9979, .0234 | .9963, .0248 and 1.0003, .0269 |
| `arcade` | 1.0001, .0041 and .9972, .0069 | 1.0010, .0053 and .9979, .0075 |
| `reading_room` | .9983, .0054 and 1.0016, .0056 | .9981, .0057 and 1.0011, .0055 |

The reference of one stream lies .016 to .063 in its blocks from that of the other, so all of these are below what another stream changes.

The last row of the first table is the case section 6 warns of: `fast` is not for a scene whose brightest light lies far behind what is
seen.

A result is compared with truths that do not come from this code:

1. a closed form or a hand calculation on cells made by hand;
2. at the price 0, the full solve with the same reader. They are two quadratures of one light and need not
   agree number by number; where they differ, the path tracer, with its own noise, is the third;
3. the picture beside the path tracer's: first its shape (shadows in place, no pattern of the entries, no
   patch, no missing light), then the errors of blocks;
4. the world doubled, four and eight times larger behind the same view: the light is the same in the mean
   over streams, but for the lamps that nothing met (section 7). It is not the same number by number: what is added and not met has no part in the price of a
   line, but it can cut the index of the sources elsewhere, and with it the branches the weak lamps lie in; so it is held as a mean change with its standard error,
   beside the size from which a change is told. The counters of the solve hardly move at one price;
   what is held is a share, and a larger world can bring it over `held_most`, which halves the price once more
   and asks more. Those of the index (connections, regions and sources tested, the cells met that never join)
   move with the world, and grow more slowly than it;
5. an object, a lamp or the camera moved and a new frame made from nothing: the same work, and no cell's
   asset made again, except where two touching cells moved against each other (the assets are kept in a store
   that outlives the frame's world and is keyed by the cell and its contacts, not by its place);
6. at the price 0 and with every entry asked, the work before the read beside the full solve's: the aim is
   not to be above it;
7. two ways that should make one picture (`apart=rule` and `apart=all`, a stage before and after a change): what lasts of
   their difference, over several streams or the frames of a slow film, by blocks of 10 x 10 pixels, the largest of it and
   where (`tools/lasting.py`). A surface that loses the light of its lamps in every frame shows there; the mean of the picture and
   the scatter from frame to frame do not tell it.

## 10. Files

The public headers are the twelve of `include/bolt/backend/gaze/`. The sources lie in folders by what they do:

| folder or file | holds |
|---|---|
| `types.hpp` | the names of entries, demands, relations; the counts |
| `world/` | the three things of section 1: the cells and their assets, the index of space, the index of the sources; the entries of a cell made from it and the cells that touch it; the shares and sums of section 2 |
| `look/` | sections 4 and 5: the look of an entry, what comes through, and the row it makes |
| `demand/` | section 6, and of section 13 all that goes with the waves: `telling_apart` (what the world does when a node opens), `waves_apart` (the waves between blocks, which are divided while they go), `operator_levels` (the trees of blocks, the operator between every two of their nodes, and what of it stands in a cut), `lamp_nodes` (what closing a node with lamps costs those who see it in part), `entry_groups` (the groups of a face, and the shares by which light and demand pass between a group and its entries) |
| `sources/` | the first half of section 7: `lamps/`, which lines a piece has to the lamps and where they end; `points/`, connections and the sky; the lines of sources without extent; `lit_region`, the region and its sources, the second beginning before the first has ended |
| `drive/` | the second half of section 7; `drive_blocks`, its links and sources brought to the blocks that stand, and the light brought back |
| `hand_over/` | section 8: the light in the form the read takes, and what the solve found of lamps and sky, and the patches with light |
| `instrument` | section 3 |
| `gaze` | the frame: sections 3 to 7 in order, and section 8's product |

The back end's rule holds here: no file includes anything of `frontend/`, `scene/`, `material/` or
`pathtracer/`. A cell is asked, never looked into.

## 11. The light by what a read finds again, recorded on request

A read that measures a part of the light again, at a point instead of over an entry, has to leave out what the
solve already holds of that part, and nothing more. With `GazeCounts::history` the solve keeps the light that
arrives **before the material** apart, while it runs, in classes. They are defined by what the read can do:

- **direct**, `x_D`: what a CONNECTION from the point finds, the source itself, through nothing but passes that a
  connection's transmittance holds;
- **turned**, `x_T`: what a LINE from the point finds after at least one sharp event, a mirror, glass or a narrow lobe.
  Of a source with extent: the emitter, whichever cell the sharp events were in, the source's own too. Of a source
  without extent: a line cannot meet it, but at a lobe the read connects the line's event to it; so what the source's
  light met FIRST decides, and it must be a lobe that has a density (`RayPart::line_kernel`). The chains a read walks
  are: the point, any sharp events, a lobe, the source;
- **scattered**, `x_C`: all light with a broad event behind it, the glow of a lamp's own shade too. A read does not find
  it and is given it;
- **unfound**: the light of a source without extent that met a mirror or a smooth interface first, and nothing broad
  since. No line and no connection finds it. It comes by the source's own lines alone and is in none of the solve's
  unknowns, so `x` has no part of it, and what a read takes of it is given apart (`carry/unfound/unfound.hpp`).

A sun with an angular width counts as a source with extent: a line that leaves the scene in its direction meets it.

The event counts and not the change of direction: a sun along the normal of a pane goes straight on, but no connection
passes the pane, so its light is unfound, as it is when the sun is tilted a little. The light of a lamp that comes
straight through its own cover glass is turned. A sheet that covers in part is passed by a connection, so what comes
through it is direct.

Only the line of a lamp knows what its own cell did to it; a form on entries is a mean that does not. So a lamp whose cell
turns light, or lets it pass a sheet, goes by its own lines (section 7), and the gaze refuses one that gives a form on
entries all the same. The price is in the read: all light of a small lamp behind its own cover glass is found only by a
line that happens to meet the lamp, as it is after the full solve. The way out is not built: since each such line is
known by its events, the record could hold that part and the read's lines leave it out.

They are kept for every in-entry, `x_D + x_T + x_C = x` of (LOOK). What the lines of sources without extent brought,
which `x` does not hold, is parted the same way, with the unfound beside the three: by in-entry crossed, and by
private unknown before the material and after it. Each class is summed by itself, as it comes; none is made as a
difference, so a small one beside a large one keeps its digits, and the sum is a check and not a definition.

**A broad response makes `x_C` of all three, and passing keeps each.** So what leaves a cell by a broad response needs
no class, and only what is laid from sources and what passes in the field's way has one:

| step | where | laid as |
|---|---|---|
| the emission of a lamp seen by the look, or at the end of a connection | sections 4, 7 | `e_D` direct, `e_C` scattered (below) |
| the sky of the look and of a connection | 4, 7 | direct |
| the sky met by a line of a look | 5 | turned if the line was turned on its way, else direct |
| the emission met by a line of a look | 5 | turned if a sharp event turned the line, else direct |
| what the row of a line's end reads, of its cell's own lamp too | 5, 7 | scattered |
| a line of a source without extent | 7 | direct; after its first sharp event turned if that is a lobe with a density, else unfound; scattered after a broad event, and on an in-entry of a cell that has no lines |
| a line of a lamp whose light has no form on entries | 7 | direct; after a sharp event turned; what meets a broad surface of its own cell first is in `e_C` |
| in each wave, `y` of a cell seen | 7 | scattered |
| in each wave, `z = K x` of a cell seen in the field | 7 | `K x_D`, `K x_T`, `K x_C`, each to its own |

**The emission of a cell with a lamp** is `e = e_y + E (I - M)^-1 e_p`, all of it after any event inside the cell. It is
parted with the asset, whether a run asks for the record or not, for an asset outlives the run that made it:

    e_D = e_y + E e_p          e_C = E (I - M)^-1 M e_p

A round in a ring (section 2) is one of these events: what an unknown of a ring holds beyond `e_p` has gone round and
belongs to `e_C`.

`e_C` is the glow of a shade. The same holds for what leaves by a private unknown: all of it is scattered but the cell's
own first emission, and the record gives it as `p_C = p + (I - M)^-1 M e_p`, after the material.

Of a lamp by its own lines (section 7) all of `e` and of the cell's `p` is scattered, for it begins with what those lines
laid at a broad event. What they brought to the cell's own surfaces is kept with the asset by history like the light of
any line, before the material and after it, and stands beside what the frame's lines bring there.

The field's way is open only where nothing seen turns light, so nothing changes its class there. By lines the class of
all source light is known before the first wave.

What is recorded are means over an entry. What a read leaves out must be this very deposit: another sample of the same
light does not cancel it. A face that was not asked has its direct light, what turned light its sources' own lines
brought, and no reflected light. An unknown that is closed (section 7) takes no more light of any class; what it lacks
is bounded as a share of `x`, not of each of the three.

But for the asset's two parts a run that does not ask for the record does none of this, and its light is the same to
the bit.

## 12. The gaze and the read in one frame

Section 8 hands the solve to a read that walks from the camera a second time. In the fused frame (`backend/fused`; the Ray,
the Flight and the Quill read) there is one walk, and what is done to the light optically is done once. A **beam of view** is followed from the
camera to the first broad surfaces it comes to, and there stand **records**. A record receives light like an entry of a
face, but it only takes: it sends nothing back and is no unknown of the loop. Only the back half knows pixels. A beam is
as wide as a pixel so far and has one line.

| step | what is done | from |
|---|---|---|
| 1 | the beams land: the walk of `front::World::land`, with the read's own lines and keys | [`read_halves.md`](read_halves.md) 4a |
| 2 | the beams ask (section 3): what the cells wrote for them is the instrument's row `c` | below; `measure` is not called |
| 3 | the region grows (sections 4 to 6) | unchanged |
| 4 | the sources lay their light on it (section 7), the lamps' maps are made and their light by sharp turns is sent (section 8), and the records are served: the lamps' light at each, and its continued lines to the places where they will read the solution (`front::World::serve`) | after the region, for only then is it known which cells are solved, which lamps their faces saw, and where the light comes from that no line finds |
| 5 | the light is driven (section 7) | unchanged; the records take no part |
| 6 | the records get the light of the sky (`front::World::sky`) and are read on the light that was driven (`front::Light`). Of the cells only those that a record names are made ready (`hand_light`). By Quill all in the solve are, and before the sky the places look out, for they bring a part of it ([`read_halves.md`](read_halves.md) 4d) | below |
| 7 | the back half: the answers become pixels | `weigh_pixels` |

No draw changes: the lines, their keys and the order of their sums are those of the two one after the other.

**The beams ask.** Every row that a cell writes for a beam, at its events and in the medium it crosses, says what the
picture depends on there: it is the row of section 3, which the Ray read makes and throws away, since its continued
lines take the place of the arrival, and the one that Flight reads the scattered light by. Its unit stays the beam of
section 3: a line weighs the solid angle it stands for over that of a square of `beam_degrees`, so `price`, `line_price`
and `held_most` mean the same at every size of the picture. (`measure` weighs its beams by equal steps of angle instead,
which counts the corners of a wide view more: its total is 8 to 13 % larger in the scenes measured.) The rows are summed
as they were written, elements of products too, and each sum is put on the unknowns once, so this part grows with the
cells and not with the picture. The continued lines ask nothing and let no cell join.

**The sky comes after the light.** It is the one thing that asks the world after step 5. Half of the draws to the broad
part of the sky go where a face found it open (`seen_sky`). For what comes through a cell in the field's way that is known only
from the light that arrived there; without it the floor under the chairs of `reading_room` has a quarter more noise. So
serving leaves these connections out, keeps the event and a place for their light in the record (`front::OpenSky`), and they are
made once, later, with the numbers they would have had. No line and no lobe takes a share of its own by the sky's density,
so nothing else waits for it.

**The lamps' maps** are those of section 8, chosen and made by the same code (`fused::LampMaps`). What a lamp's maps are worth is
known here and not estimated: the events that will look them up are those of the records that are in no group, each once
for every repetition, where the read
of section 8 scales up the measurement's events. A lamp near the limit can so have other maps, or none.

**Flight in the frame** goes the same way, by its own halves ([`read_halves.md`](read_halves.md) 4b). In step 4 a record takes `D` and sends
the lines that collect `T`; the row of the calibrating line is kept beside. The solve keeps the light by its history (section
11), and in step 6 `C` is read on the scattered part of it. Then the calibration goes over the records of all beams, one
repetition after the other, and only after it are there answers for the back half. So the records of all repetitions
stand at once, and only those that the first could not keep an event for land again. Two things are asked before their time:
which cells will have a record of the scattered light and which of its states may be open. The region says both (below); an
event that names such a state is *in doubt*, its lines keep what the Ray rule needs as well, and the light decides. An event
too many in doubt costs rows and changes nothing.

With the region asked for by `measure`, Flight fused is Flight after the solve, to the bit without a sky and to rounding with
one, in ten scenes and with several repetitions; hall and district differ by their alike cells as with Ray.

**What the region says of the scattered light before there is any** (`scattered_before`), for a read that takes it by patch
and follows its lines first (Flight): which cells will have such a record, and which of its states may be *open* (section 8). It
is the formula of section 8 on a cell with no light. A state is open by what the region left out and by what is dark; light
only takes terms out of those sums, so every state that is open in the end is named, and some more that the light shuts.
At 480 x 270 and `normal`, states open in the end and named before: `blog_spheres` 11,433 and 11,433, `arcade` 27,500 and
29,003, `reading_room` 413,042 and 413,135, `workshop` 65,819 and 69,084, `hall` 6,860 and 8,614, `district` 25,362 and
49,904. It takes .01 to .07 s.

**A cell is asked before the region is known.** A beam lands before any cell has joined, so it asks each cell as its
asset binds it, and a cell that has no asset yet gets one there; the beams of that block of pixels then land again from
nothing. Every cell also writes the rows of what a beam crosses. Those of a cell that does not join are left out when the
record is served. One difference remains: in a medium of such a cell the beam is weakened by what it crosses on average, where the
read of section 8, which knows that the cell is not solved, stops it by a draw.

**What differs from the two one after the other.** With the region asked for by `measure` the picture is the same where
no two cells are alike, to the bit without a sky and to rounding with one, whose light is now a term of its own in the
sum; what follows is of that comparison. Where alike cells share an asset (section 1), the one asked for first makes it,
and that is now one that a beam meets: the asset is as good as the other, made by other lines. At 480 x 270 blocks of 8
x 8 pixels move so by .09 % of the mean in the hall, where another stream moves them by 13 %, and by 1.6 % in the
district. The point where a beam enters its first cell has to be taken in the cell it then asks: in the world's own
copy, which differs from the asset's by rounding, a few beams at edges started beside the surface they had met, and all
their lamps were dark.

**What stands in memory.** All beams land before the first is served, and all records stand while the light is driven, with the
events that still wait for the sky. The run prints both sizes.

## 13. What is told apart: one rule from the world to a square of a face

**The rule.** *Whatever answers as one is told apart where what sees it directly can tell its parts apart, or where the demand that comes to it
by other ways is over the price; nowhere else.* Whether the camera sees a thing plays no part beside that, nor how far away it is. The rule is
used twice: on a **node**, which stands for all cells in its box, and on a **block** of a cell's unknowns that lie side by side (squares of a face,
places of a surface inside), which holds one number for all of them. With
`GazeCounts::pixel` 0, or in a world without a tree, everything is told apart and nothing of this section happens.

- *Seen directly*: an angle, that of a pixel from the eye (`pixel`, `eye`). A node is opened where a beam comes to it and it spans more than one
  pixel, or where the eye stands in it. A block that a row of the measurement names is divided while its parts span more than one pixel.
- *Indirect demand*: all but what the rows of the measurement put there. A node that no beam came to is opened where its `T` (section 6) is over
  the price of the region, a block divided where what it looks out for in one direction square is. The demand of a node is the sum over what it holds, so
  nothing over the price is hidden in a closed one. The price is the one that falls until little enough is held.

The smaller price of a cell that is small in the picture (`s_c`, section 4) has no place beside this rule and is 1.

**The tree** (`ScaleTree`, made with the scene) is laid over all cells with a region. A node is a cell like any, a
closed group ([`cells.md`](cells.md)), and its lines are sent when it is first asked, by whoever asks and all threads
that have nothing left to do there. No other cell may reach into its box; it may stand against it, and boxes may share a
face. Cells are parted by planes that cut none of them, the most even first. Where no plane does (a road, awnings and
lamps that lie across each other), at most 128 cells are joined from below: two parts at a time, those with the smallest
box about both that no other part reaches into. A node falls into its largest parts until four stand, a few more where a
part cannot be a node or has fewer than four cells.

*Groups of few.* What stands is one, and for each open node its children less one. Most of these are not wanted: they come out because a brother is. In a
street of 19,263 cells, with nodes that were half as long as the one they lie in, 5,900 of the 7,391 cells that stood were in no solve and 3,091
nobody had looked at; with groups of few 4,644 stand for the same solve. There is no promise of a logarithm in this: what stands is measured, and the report
says for each level why its nodes are open and what became of their children.

**Lamps in a node.** A closed node with lamps is one lamp with an extent for whoever asks: its light `e`, by place and
direction of its box, is what the lamps inside send to where it leaves the box having met nothing, and what met
something first comes out by the coarse table of the group ([`cells.md`](cells.md)). Looks see it like the emission of
any cell, lines meet it where they enter the box, and a connection goes to a place of the box. The node states the
radiance of its brightest lamp (`SourceBounds::radiance`): without it no branch of the index above it had a bound, and a
lamp in one of them was passed over in the lists of the events and drawn with a chance far below what it gives. (The
bound's cosine is at most the farthest that a corner of the box lies in front of the face's plane, over the least
distance: both are of the box, so a branch never promises less than a part of it. Taken by the sphere round the box it
did, for a part's sphere can stick out of its branch's.) The index of the lamps is that of what stands: the lamps inside
are not in it, and when the node opens it goes and they come, so no light is there twice.

The index has the shape of the tree, whatever is open. A node with lamps anywhere inside is one place in the branch of the node it lies in, among the other
places there, which are cut at the middle of their number by the boxes that they have open or closed. A closed node is a source in its place; an
open one is there the branch of what it holds, under the node's own bound. So
all branches above are the same to the last bit, and a number that led to another lamp leads to it still, with the same rest. (Cut at the middle of
the number of what stands, one lamp more moved the cut at the root and every cut below it: a face's draws all went to other lamps, and the
light of the whole picture stepped when one small node opened.) The lines of the solve weigh a branch by the size of section 7 and not by its bound. A world without a tree is one branch.

The node's own bound is a sum of two. The light of its lamps comes from the box of the lamps inside, however deep they
lie, with their power and the radiance of the brightest. What else in the node sends on may come from anywhere in the
node's box, so its cosine is that of the node's box; its distance is taken from the lamps, where it began. How much is
sent on is known only when the node is made, so the whole power of the lamps stands for it. All of this belongs to the
node and is the same open or closed; it is 0 only where neither box lies in front of the face. (By the node's box alone
a node much wider than its lamps promised far more than they give to a face beside it, and the lamps of other nodes were
drawn there with a chance far below their share. With the distance to the node's box for what is sent on, a branch can
promise less than a part of it, for there no radiance is stated.) The part sent on is a weight for the draws and no
strict bound: a face against the node's side can get more.

Whether such a box, or a branch of the index with one in it, is hidden is asked by the wide tile of events (32 x 32
pixels) and not again by its narrower ones, which seldom know more (one question in twenty). The light that was
scattered inside is C of section 11, what leaves unhindered D. Whether the reads *draw* among the lamps is decided once,
by the world where the beams landed: what a line gave up of a lamp there has to be asked for in the same way later.

*When a node may stand* (`lamp_nodes`). A closed node pays in the reads alone: they ask for one lamp where they would ask for all those inside. To the waves it
is a detour, for what looks at it goes on when it opens, and its form has to be made. So a node with fewer than two lamps inside, however deep, is open from the
start. Of the others each saves the pairs of a receiver and a lamp

    s_N = (lamps inside - 1) x (receivers that it lies before)  /  (all pairs of a receiver and a lamp before it)

as a share of all, and takes from what may be held (section 6) what closing it costs, `c_N` below. It is open from the
start where it takes a larger share than it saves, `c_N > s_N x (what may be held)`, or saves nothing. Both sides are
shares and known before the first look, so no look goes to such a node and its form is never made. A node that passes is
compared with the price like all others. (Without this a hall of 343 cells opened all of its 86 nodes in the end, after
ten forms and 8,025 looks that went on; in a district of 19,263 cells the forms were 267, and are 117.)

*Who can tell its inside apart* (`lamp_nodes`). For whoever sees such a node whole, or not at all, moving the lamps about in it changes nothing. Who sees
the share `f` of it may be wrong by `f (1 - f)` of its light at most, for the light may stand all in the part that is seen or all in the other. And who
stands nearer to the box than it is wide tells the places of the fine lattice apart, which counts as `f = 1/2`. So a closed node costs

    sum over the receivers r of   w_r  (b_rN / sum_k b_rk)  f (1 - f)

beams, `w_r` the weight of the receiver in the picture, `b_rk` the bound of the lamp `k` there (`SourceIndex`), the
lamps in the world where the beams landed. Every part is a share, so neither the size of the world nor the strength of
its lamps matters. The receivers are the first events, those of 64 pixels by one of them; for one node 128 are drawn by
what it may cost them, and `f` is counted from 8 lines to places of the box. This is added to what the node's indirect
demand is compared with, and to what counts as held; so a strong lamp that is seen in part opens its node, one that is
hidden or seen whole costs nothing. When a node opens, the nodes with lamps inside are priced as soon as they stand, and
opened in the same wave where that is over the price.

**Boxes that touch.** Contacts cut the faces of a cell into pieces, so what a cell's entries are must not follow what is open. Every cell keeps the
entries that it has when all nodes are open, by the contacts of that world, whatever stands now; some pieces are then finer than they
need be, which is right as well. A node's own faces are cut by nothing. A closed node stands in the place of the cells inside it: a piece
that is shared with one of them looks out as an open piece does and meets the box at the distance 0, and what looks out of the box
lands the same way on a piece of the cell outside, so that a contact is handed over once from either side.

**What stands.** A cell stands when all nodes it lies in are open, and, if it is a node, it is closed. Only what stands has a region; every cell
keeps its number (`World::open`). The beams land on a world where every node is open that spans more than a pixel; what they did not come to is
closed again. A pixel that meets closed nodes is a bundle of lines ([`read_halves.md`](read_halves.md) 4c).

**While the waves go.** The price falls before a wave looks out, not after: it only falls, and what is held is known by
then, so whatever is over the lowered price is certain to be opened, joined or asked, and no look comes to it as it was.
(In a hall of 343 cells 54,771 points of looks went on from an opened node with this, 98,448 without.) A node whose
demand comes over the price does not join: it is opened in that wave, and what it held is taken back. The looks that
ended on it go on: every point from its place on the box, along its direction, to what it meets first; nothing else is
looked at again, and the lines of these entries are drawn anew. A block whose demand comes over the price is divided and
its parts look out, but not before its cell has nearly come to rest: when a wave brings the cell less than a tenth of
what it holds. Until then it passes on by the rows it has, for it would be divided again by the next waves. A cell at
rest is compared with the price less the share that the last wave brought, so that a block does not creep over the price
long after; the waves do not end while a cell waits.

*What was told apart is taken back, not begun again.* The waves are linear in the demand. A row that goes had passed on
`P`, and `-P` is passed on once more by it, as an increment of this wave like any other; the rows in its place pass on
all that they hold. The receivers pass the difference on by themselves, and what the waves end with is the demand of the
transport that is driven. A cell whose blocks are divided begins again by itself in that wave. What came from outside is
known by unknown and its own rounds only add to it, so parts that are over the price by that alone are divided together,
over all levels, before it begins. All that has come to it from outside is taken at the new blocks, its own rounds are
made, and of its rows those of the blocks that stayed pass on what is new to them. A cell that joined, or a face that
was asked, for a demand that is taken back later stays: that costs a little and is not wrong. Increments can so be
negative. Section 6 compares their sizes: a wave of sizes is at most `A^T` of the sizes before it. After something was
told apart the comparison starts again, as when a face is asked.

A closed node that a beam came to stands in the records of the picture and is not opened by demand. The sources begin beside the
waves, as section 7 has it, when some waves in a row have told nothing apart. The pieces whose block was divided after that are laid again with
those that were asked since; where a node opened after that all are, for the world is another.

### Blocks

At the level `l` the grid of a face is cut into blocks of `2^l x 2^l` grid cells; a **group** is made of the pieces of one block that hang
together inside it and belong to one part of the face (`CellEntries::neighbours`), with one direction square. The border of a contact stays
a border, and two direction squares are never one. A face begins whole and is divided block by block, so blocks of several levels lie on it.

**A group looks out once**, when the first of its entries has demand. Let `nu_G` be the sum of the measures of its entries. Its look has
the `s x s` directions of section 4 and `Q x Q` points, `Q = 2 q`, twice an entry's a side: on a lattice of the merged spacing where the group fills
its block, by its own area elsewhere. A point carries `nu_G / (s^2 Q^2)`, so (B1) holds for the group by counting, `sum_j mu_Gj + sky_G +
lost_G = nu_G`. So light that is even stays even across a border of coarse and fine: none is made or lost there. The lines of section 5 are
the group's, `N` by its whole demand. (With `q` points a small bright spot that one of them met by chance was laid on all places of the group: a soft
glow of up to 40 % on a patch of the picture, in every third or fourth one. Entries that look by themselves err as much, but each by itself.)

**The levels of a face look together.** Blocks of several levels on one face that are asked in one wave with one direction square go through its `s x s`
directions once. Each level has its own lattice of points, and a region met on the way is brought to the face once, its planes and its shadow, and is
held against the points of every level. A level finds what it finds alone, to the bit; the points are what the levels save, and the directions
and the regions are no longer paid for them again. (In a hall 522,672 directions became 402,192 and 1.67 million regions 1.43; its entries by themselves
take 413,712 and 1.46 million.)

**The row belongs to the group**, and stands under its first entry. With `X_G` the flux it brings, for the entries `i` of `G`

    x_i  = (nu_i / nu_G) X_G                      the radiance is even inside the group              (DEAL)
    W_G  = sum_i (nu_i / nu_G) w_i                 w_j += W_G mu_Gj / nu_j                            (GATHER)

GATHER is the transpose of DEAL, so `sum_i nu_i w_i = nu_G W_G`: the demand of the group, in beams, is the sum of its entries'. Both are
made of one list of shares.

**A near lamp belongs to the group.** What is near (section 7) is asked of a block as a whole, by the box of all its pieces, and the
table of section 7 holds for it as for an entry: its look brings the lamp met first, its lines what they meet behind another region, and
connections the rest. A block of a face that was not asked looks at its near lamps once, as an entry does there. No entry of a block looks by
itself, for nobody asks any more which of them a light fell on. What is read
from the row is even over the group. Connections, the lines of sources without extent and the lamps' own lines lay their light on the
entries they come to, as on any face.

### The operator by blocks

What an entry holds inside a merged block is one number, so the operator is served between blocks. Over the pieces of a cell, and over the places
of each private set, stands a **tree of blocks** (`PlaceTree`): the pieces by the blocks above; the places of a private set, which its cell names with
their surface and their middle (`PrivateSet::places`), by blocks of `2^l x 2^l` of a grid on their own surface, as wide as the places are on the
mean. As for the pieces, a block holds what hangs together inside it: places joined by open surface (`PrivatePlace::neighbours`), never across what
covers it or across the border of a contact, for what lies on the two sides of a wall has nothing of each other's light; and where the surface
is curved, only places whose normals lie within a direction square of each other. A set whose cell names no places
stays by unknown. Direction squares are never merged. In-entries and out-entries have the tree of the pieces each, and are divided each by
itself.

For every block of the operator and every pair of nodes `G` (out) and `H` (in) of two levels that stand together in some cell's cut the asset
keeps, once, when a cut first asks for that pair of levels,

    R(G, H) = sum_{i in G} sum_{j in H} R_ij (m_j / m_H)                      light: X_G = sum_H R(G, H) X_H      (LEVELS)

with `m` the measure (`nu`; of a private unknown what it holds under radiance 1; a share is their ratio and never goes
by `1 / m_H`, for a place that light hardly reaches holds as little as a number can be small, and that has no
reciprocal), so light is dealt by (DEAL) and summed, and the same numbers transposed are (GATHER): `W_H = sum_G R(G, H)
W_G`. The transpose is so the transpose by making. All pairs together take `(4/3)^2` of the finest where the table is
full; where it is sparse its values hardly fall together in the larger blocks and every pair of levels holds nearly as
much as the finest, so that only those are made that are used. What stands of a cell is a **cut** of its trees
(`CellCut`), of several levels side by side, and each pair of blocks is served once, at the levels the two have. The
rounds of the rings are in the blocks before they are summed; what sources lay on private unknowns takes them by unknown
first. The pairs lie in groups of columns, each group with its columns to itself, so the transpose of a large table is
shared by whole groups among the threads that have nothing left to do: every sum runs in the same order whoever adds it
up, and the numbers do not depend on the threads. A table of (LEVELS) is shared in the same way when it is made, by
whole columns.

**Where blocks save nothing.** The multiply-adds of a cut and those of the cell's operator as it is are both counts. Where the cut has more than
half of the latter, as in a cell the picture shows from near, the cell is driven **by unknown**, by its operator as it is, and stays so. The pairs are
counted from the operator's values alone, block after block and no further than up to that half, before any table of (LEVELS) is made: these cells have the
largest operators, and none is made for them. Its rows are
the blocks' all the same: what a row holds is (GATHER) of its entries' demand, what it brings is dealt to them (DEAL). A division then changes rows
alone and nothing begins again. An entry that nothing asks for takes no light by its block there, as it takes none by itself, so that section 8
finds it unknown; its demand is 0, and the pair stays transposed. The numbers between blocks are made only for a cell that uses them.

The rule divides all trees alike. A cell joins whole. A node of the in-entries is divided where its row has, in one direction square, more than the
price of indirect demand, on a face that is asked; a node of the out-entries where what leaves there has; a node of a private set where what
it holds has. Where a row of the measurement names an unknown, the nodes over it are divided while their parts span more than a pixel.

The relations name entries, and lead to the node that stands with the entry's share `nu_j / nu_H`; links of a row that
lead to the same node are one. Both kinds of waves go between nodes only. When they have ended the light stays with the
nodes (section 8), and the demand is given to the unknowns again, even inside every node, for whoever reads it by entry
(sections 7 and 8).

### What it costs and what it saves

Wall clock time of a later frame, 960 x 540, one repetition, 24 threads, the scene's setup not in it. The machine had
other work, which can only add time, so the least of 36 frames and the median of their lowest quarter are given, `all`
and `rule` by turns. Measured at version `cb101155`:

| | reader | least, s: all, rule | lowest quarter, s: all, rule | |
|---|---|---|---|---|
| `hall` | Flight | 1.97, 2.06 | 1.98, 2.08 | + 4.9 % |
| `hall` | Quill | 2.59, 2.64 | 2.60, 2.65 | + 2.1 % |
| `district` | Flight | 5.92, 6.06 | 5.95, 6.12 | + 2.9 % |
| a gallery | Flight | 6.56, 6.78 | 6.62, 6.81 | + 2.9 % |
| an arcade with six lanterns | Flight | 8.00, 8.19 | 8.05, 8.20 | + 1.9 % |
| an arcade with six lanterns | Quill | 9.65, 9.82 | 9.69, 9.85 | + 1.7 % |
| `reading_room` | Flight | 8.31, 8.17 | 8.34, 8.21 | - 1.6 % |
| `reading_room` | Quill | 10.03, 9.88 | 10.07, 9.90 | - 1.7 % |
| `district_x8`, 19,263 cells | Flight | 10.60, 8.45 | 10.68, 8.48 | - 20.5 % |

The first frame, which also makes the forms of the nodes, takes 15.8 % longer in `district_x8` and between 7 % less and
2 % more elsewhere.
