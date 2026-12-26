# 9. Checks, in the order the stages are built

What is expected of each stage, and how the evidence is read.

**How to read the evidence.** The table describes physical expectations and past
experiments, not a list of CTest targets or universal pass thresholds. Implementation
checks live in `cpp/checks`; property programs under `cpp/apps` report measurements.
Inspect the unfiltered picture at fixed exposure as well as its error statistics.
- **Exact identities** hold to rounding and say only that the bookkeeping is right:
  conservation (a column's sum, a ledger), one thing computed two ways with the same random
  numbers, a rigid motion. They are kept where exactness is the claim and are never the
  evidence that a stage is right.
- **Against an independent truth.** Every stage's product is compared with the same quantity
  obtained by another route (particles counted on the faces; the picture of the same unified
  cells followed by lines only), with the standard error of both and by blocks, so that a
  shape is told from scatter. This is the evidence that a stage is right.
- **Over operators, not over one kind.** Every stage of the back end runs on the hand-written
  unified cells (a table alone, a mirror, glass, a narrow lobe, scattering inside a volume, a
  source alone, private unknowns, one part alone, one operator placed twice) as well as on
  the kinds of the front end.
- **The premise of every approximation is measured.** Where a stage treats light as uniform
  over a piece or a square, a test gives it light that is not, states the error it should
  make, and measures it at two or three counts of bins: an error that does not fall as the
  bins get finer calls for checking the discretisation, reference and active refinement limits.
  For the empty table, vary the actual subdivision bound `c` in `empty_table(itf, s, c)`
  at fixed `s`, reporting directions and cap hits. Vary `s` separately at fixed `c`.
  Report weighted reciprocity and uniform-radiance row error separately from column
  closure. Neither error is required to decrease strictly at every step.

| stage | expectation or comparison |
| --- | --- |
| geometry | polygon intersection and difference areas add up to 1e-12; the square map's `mu` is `pi / K^2`; a direction and its reverse are in mirrored squares |
| ownership | every surface point has exactly one owner; clipped pieces' areas sum to the triangle's |
| traced = control | same random numbers: the two pictures agree path by path (to 1e-9 of a pixel); the furnace by the walk's own form is exact to rounding; next-event estimation and the walk's own form agree within their noise on every scene; in this comparison, and in the comparison of a moved scene's picture with the plain one, the walks are cut after 32 events (the check's own number): two computations of one path differ by rounding, a diffuse bounce multiplies that difference (about 1.6 times an event, measured), and beyond some forty events it has grown to the size of a piece: a longer comparison would measure that growth and not the code |
| interface | parts of a face sum to its area; pieces of a part sum to its open support; hand-over columns sum to 1; the direction hand-over is a permutation for the eight symmetries; a scene turned and moved as a whole gives the same entries and tables to rounding |
| empty table | `sum G + sink = 1` for every out-entry, to 1e-12 in units of the entry's grid cell (`abs(sum - 1) x area(piece) / area(grid cell)`: rounding scales with the face's coordinates, not with a piece that is a small share of its grid cell; the number a piece is printed when above 1e-12); measure the departure of `G nu` from symmetry under reversal (reciprocity) and the difference from dense lines |
| field form | columns sum to 1 with `absorbed`; non-negative; a rigid motion of the cell gives the same table |
| solve | the ledger closes; entries agree with the particles within their errors; the furnace box is `Le / (1 - rho)` |
| read | `e = 0` equals the control; `e` in {0.01, 0.02, 0.05} are shown beside it with their counts of segments; in the furnace every `D` is 0 to the field form's own noise |
| invariance | the whole chain on a scene scaled by 10 and turned by 37 degrees gives the same pictures |

## The bench of the read's forms

This is `read_bench` (`apps/backend/read/read_bench.cpp`). A read has forms (the gather's, the
direct light's: keys of `read_scene`'s table, each value a form that stands apart from the others),
and a form is judged by the error it leaves against what it costs, on one and the same solved field.

The bench solves ONE frame once (the frame's keys, as `read_scene`) and makes the read many times on
it, one setting each (a comma list of read keys: `gather=rank,g=8`), after a reference setting
chosen by the user (`gather=lines,lat=4,reps=64`, or the same form at a finer lattice); so every
difference between two pictures is the read's alone, with no change of the field, the lamps or the
random numbers of the frame.

For each setting it writes the picture and the signed difference to the reference (the whole
picture, both as `.npy`) and one row of a table (printed and written as text). The row holds:

- The ratio of the means.
- The rms of the relative difference.
- The same after a low-pass of 4 pixels (the systematic part, which averaging does not remove).
- The largest low-pass deviation.
- The read's cost in the cost table's classes (segments, raster cells, look-ups, lines; SPACE, made
  once for the frame, apart from PIXEL, growing with the pixels) and the read's seconds.
- The direct term's counts a pixel (bins summed, cut, undecided and lines sent).

Errors are on the sum of the channels and relative to the mean of the reference in the region;
`box=x0,y0,x1,y1` restricts the table to a region (a wall above an object, a penumbra).

The keys of the settings, their defaults and their refusals are the table of
`apps/common/read_keys.hpp`, which `read_scene` reads as well; a key that made the frame is refused
in a setting.
