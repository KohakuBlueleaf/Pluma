# The Ray read in two halves

The solve gives means over entries. A camera line asks for something else, so the read goes back to
the world once more: which surface, which lamps, what the surface sees. That part is measurement, as
the solve is. What is left turns the measured into pixels. This page cuts the Ray read
(`reader=ray`: `push=1`, `gather=split`, no projected leaves; [`implementation.md`](implementation.md)
7.1) along that line, into three parts:

    FRONT A    asks the world      camera lines -> record              needs the cells, the lamps' maps
    FRONT B    reads the light     record -> one answer a camera line  needs the solution
    BACK       the instrument      answers -> pixels                   needs neither

After A the world can be put away, after B the solution too. The cut lies inside each line's read, not
between the solve and the read.

## 1. The words, and what a line is

**The front half of the read is A and B together.** Measurement is the solve and the front half: the solve gives
what the entries hold, A asks the world where a camera line's light comes from, B reads what is held there. **The
back half is the instrument's weights** and nothing else: it turns answers of lines into pixels.

Write `i` for a camera line with its repetition, `j` for the events and segments its paths meet. The
read's answer is

    L_i = sum over the runs r of i, in order,  s_r ( e_r1 + e_r2 + ... )                       (R)

A **run** is one path followed until it ends or its light is read: the camera's own line, one sharp
branch, one line of the lattice of an event. `s_r` is its share of the camera line. A term `e` is either
**light**, a colour the world gave (an emission, a lamp's direct light, the sky), or a **row**, weights on
unknowns whose values only the solution has. A finds `s`, the light and the rows; B puts the values in and
sums. All random numbers are keyed by what they decide, so none depends on when it is drawn or on
what was read before: this is what lets the two parts be separated without changing one bit.

## 2. Every operation, and where it falls

`In the code`: the place today, in `camera_read.cpp`, `reader.cpp`, `connect.cpp`, `lights.cpp`,
`reconstruct.cpp`.

| # | operation | in the code | part | needs | leaves behind |
|---|---|---|---|---|---|
| 1 | which lines: a lattice of positions in each pixel, the key of each | `lookup_render`, `trace_meeting` | the instrument asks, A is given it | the camera | origin, direction, key |
| 2 | the first meeting of every line, by the camera's raster | `raster_camera`, `meeting_of` | A | the cells' triangles and faces | cell, face, place |
| 3 | the sky's beams proven for the first events (a walk of every camera line to its first event, scenes with a sky only) | `certify_first_events` | A | the cells, the lamps' maps | used by 9, not kept |
| 4 | the way through empty space and from cell to cell; the cuts by weight and by count | `run`: EMPTY, `across` | A | the index of space, the channels | nothing |
| 5 | a cell's answer to the line: pass, turn, event, emitter, end | `rays.answer` | A | the cell | the row it wrote (6, 12) |
| 6 | the light a medium scatters into a segment crossed | `read_segment_row` | A keeps the row, B reads it | cell / solution | ROW |
| 7 | light met on the way: an emitter, the environment, the emission of an event | EMIT, `a.value`, `counted`, `taken_by_map` | A | the cell | LIGHT |
| 8 | a cell with no ray part, or that gives the field only: the light leaving its face | `face_read` | A keeps the place, B reads the out-field there | cell / solution | FACE |
| 9 | the lamps' direct light at an event the weight goes on from: the maps, the connections, the sky's broad part, the lamps no line can hit (through sharp slots) | `LightMaps::direct`, `Connector::connection`, `broad`, `discrete_slots` | A | the event's kernel, the maps, the segments' transmittance | LIGHT |
| 10 | the sharp branches: which go on, with what weight; a surface lamp seen through one | `lines_that_go_on`, `selected`, `slot_child`, `split_surface` | A | the cell's lines and kernel | a run each; LIGHT |
| 11 | the lattice of continued lines at a camera event | the `g x g` rule | A | the cell's law | a run each |
| 12 | the row of the event where a continued line ends | the row of `rays.answer` | A | the cell | ROW |
| 12a | the row of a camera event, whose arrival the lattice replaces: read only on the light those lines cannot find (section 3a) | the row of `rays.answer` | A keeps the row, B reads it | the cell / the unfound light | ROW |
| 12b | the same light where the event's patch has a list of places: the event's response toward each | `Lamps::response` | A, B reads the strengths | the event's kernel, the places / their strengths | ROW, by place |
| 13 | the control of a continued line at its first crossing | `shell_stop` | A keeps the crossing, B decides | **the solution** | CONTROL |
| 14 | a row times the solution; an in-entry through the reconstruction | `read_row`, `reconstruct.cpp` | B | the solution, the entries and their faces | the value |
| 15 | the sum (R), and the estimates beside it (delta, span, the parts) | `L = L + ...`, `LookupTally` | B | nothing more | **the answer of the line** |
| 16 | the mean over a pixel's lines, the repetitions, the standard error, the parts | the end of `lookup_render` | BACK | the answers | the picture |
| 17 | the display's curve | `write_picture` | outside, unchanged | the picture | a file |

Two things that look like light and are not. *The lamps' maps* are made before the solve's loop from
geometry alone. *Structural darkness* (`FieldSolution::dark`, which tells the reconstruction where it may
join two pieces) is a property of the operators; B alone uses it.

## 3. Where A depends on the field's light

**In one place: the control (13).** With `shell=2`, the Ray read's default, a line of the lattice stops at
its first crossing with probability `1 - p` and takes the solved radiance `b` there for what it would have
found; `p = max(1/2, 2 max d / max b)`, `d` the first differences of the solution; where `p` would reach 1 there
is no test. It is tried first on the in-entry the line leaves its cell by (`xu`), and, where that gave no
test, on the out-entry of the cell it comes to (`u`). It reads `xu`, `u`, `d_pos`, `d_dir`, and it decides two things: whether the
rest of the path exists, and the factor `1/p` on its share.

Every other decision of the walk was gone through and uses no value of the solution:

- the cuts by weight and by count, the choice among sharp branches, the slot of a lobe: the line's own
  weight and key;
- whether an event is read or pushed through: the number of pushes, and whether the cell wrote a row,
  which is a matter of its kind and not of the row's value;
- whether a line is repeated (`reps > 1`): whether a number was drawn for it. The control is never the
  only draw of a line, its lattice is one already;
- `max_events`: the scene's largest albedo;
- a table cell's own ray part draws from the cell's operator, not from the solution.

**What follows for doing A before the solve.**

1. A cannot stop the line. It follows every line of the lattice to its end and notes, where the test
   stands, the crossing (cell, side, entry), the line's weight there and the number drawn. B computes `p`,
   and either takes `b` and leaves out the rest of the line's runs, or takes `(1 - 1/p) b` and divides the
   share of the rest by `p`. The number is keyed, so B's decision is today's, bit by bit. The run and all
   that branched from it lie together in the record's order, so leaving them out is a jump.
2. The price is the rest of the lines that stop. Counted on one solution over the eighteen scenes at 480 x 270:
   between 2 % (the dining room) and 35 % of the lattice's lines stop, and following them to the end adds 0.6 %
   to 25 % to the read's segments (6 % in `workshop`, 7 % in `blog_spheres`, 8 % in `arcade`, 16 % in
   `enclosure`, 25 % in `steps`).
3. Once a line has been followed to its end, the control saves nothing and only adds noise. In a frame
   where A comes before the solve, B should take the lines as they are; that is another picture (the one
   of `shell=1` on the same directions), so it is not done here.
4. For the demand of the gaze the control would ask for light at two more entries a line, which are there
   only for the test. This is a second reason to leave it out there.
5. A cell that is not in the solve has no value for B: its weight goes to `unknown` (section 6 says what A must note
   for that), and no control stands there, for such a cell has no entry to test.
6. A row may hold weights of exactly zero. They stay in the record, because the estimate `span` ranges over
   them; whoever turns the record into demand leaves them out, or each becomes a starting point nobody
   asked for.

## 3a. The light no line can find

At a camera event the lines replace the arrival. A source without extent (a sun with no width, a point, a spot: its
`toward` says it is not reachable) cannot be hit, so its light is taken by the maps and connections, and through a lobe
of an event by `through_slots`. All three ask for a straight way to the source from the event beside it. Where that
event is a branch, a mirror or a smooth interface, there is none, and a branch has no response toward a
chosen point (`line_kernel` gives nothing). **So no line finds a path whose first event after such a source is a
branch**, whatever sharp events or narrow lobes come after it. A path whose first event is a lobe is found.

This light is called *unfound*: that of a source without extent whose first event is a branch, up to the first broad
event, before the material there. It is given beside the solved field (`ReadInputs::unfound`), and the read adds what the camera
event answers to it. Nothing is counted twice: a path with a broad event after the branch is not in it, and ends, as before, in
the row a continued line reads. The end of a continued line reads the whole solved light and needs nothing added.
It is not the class T, "turned", of the gaze and of Flight ([`implementation.md`](implementation.md) 6): T is what a line
does find again after a sharp event.

**The form of the record** (`backend/carry/unfound.hpp`), the same whoever fills it:

- *by unknown*: the light in the form of the solution, products and all. A row reads it as it reads the solution;
- *by place*: for each patch of a side the cell holds by direction squares, a list of where the light comes from, each
  with one colour, its strength. The strength times `spread` is the irradiance across the beam, as the mean over the
  patch; no response is in it.

A direction square cannot serve the second purpose. The glitter of a lobe narrower than a square is in no row, and
the square's light, spread over its projected angle, pi / 16, can show at most 8.8 on the plate below at roughness .2, where 124 is
right.

**What an entry is.** By flat mirrors all light of one source comes from one place, the source unfolded in them: at each
turn the place is put as far behind the turn as the light had come, along the new direction. A sun stays a direction. A
narrow lobe on the way is a new place. This is exact, and one source by one flat mirror is one entry a patch. By
glass or a curved mirror there is no such place: under a slab a point seems nearer in one plane than in the other, and
a mirror bent one way makes a line of light. There the four corners of a beam (below) disagree about the place, and
the entry is the direction at one point of the patch and how it turns from there, a matrix `T` that takes a step across
the light to the change of slope. A step `h` toward the light makes `T` into `(1 + hT)^-1 T` and the irradiance
`1 / det(1 + hT)` times as large, as for any wavefront; for a point and for a line of light this is exact, for others to first
order in the size of the patch. Where the light comes from nearer than four sizes of the patch (`unfound_near`), its falloff
cannot be carried over the patch: the entry is then the bare direction it has where it lands.

**Which of the two answers.** Both forms hold the same light, so one of them may answer. Where the patch of a camera
event has a list, the list does, with the whole response, broad and narrow; else the row does. The rule asks what the
side is, and never whether a lobe is narrow: the solve judges that from the light's direction and the read from the camera's,
and the two need not agree at one event. A cell names the patch (`Answer::patch`) on a side it holds by direction
squares whose response has a density; a matt side has nothing to gain and keeps its row, which is smoother.

**A long list is drawn from.** Behind a narrow lobe every line is a place of its own, and a patch can come to hold thousands.
A camera event takes at most `unfoundmost` (16) of its patch: all of them, once, where there are no more, else that many
draws by strength, each divided by its whole chance (`ArrivalPlaces::take`), and every repetition draws anew.

**How it is filled for a full solve** (`backend/carry/unfound_light`, the lattices from `backend/lamp/turning_sheets`). By a pass
of its own over the sources without extent, which the solve takes nothing from and which takes nothing from the solve. The lines
the solve lays are too few for it: their number follows from the error of the whole field, and a plate under a pane had 38 of its
64 patches lit.

*A lattice for each cell that turns light.* For every source, and every cell that may turn a line, the rectangle round
that cell's region as the source sees it is cut into cells, `unfoundside` along its longer side. A line counts only if its first event is in
the very cell its lattice is for. Every path of this light has one such first cell, so the lattices may overlap and nothing is laid
twice. One lattice over the whole world would step over every window as the world grows: with 128 cells a side the light
through a pane of 1 x 2 was gone when a ground of 80 lay round it. The program's log says how many cells may turn light
and how many of them no line met.

*The drawn line decides, the corners spread.* Each cell of a lattice has a line of its own, drawn in it, that carries all
the cell's light through every branch. Beside it go the lines of the cell's four corners, as long as they do what it does: the same cell,
the same number of branches, one surface. While they do, the light is laid over the patches between them; where they part, the
line goes on alone, and lays its light over the width the beam had there. The corners must not decide. They are the same points
whatever is drawn, so what lies between them is never seen, and what a corner happens to hit counts for all round it: a mirror of .4 x .4
under cells 1.4 wide sent .16 where .26 is right, in the mean of 512 frames. A line drawn in the cell meets the mirror as
often as the mirror is large, which is right in the mean for every size; the corners only take noise away.

A beam that carries little of its lattice cell's light goes on by a draw as in every other walk (`carry/goes_on.hpp`, below a
thousandth), so a pane keeps its second reflection; a line that has lost its beam, which is a draw as it is, already below `unfoundbranch`. The entries of a
patch are kept apart in `unfounddirs` cells of direction a side of a cube's face where they are not equal.

**Held against closed forms.** A plate of metal (base .9, 2 x 2, 64 patches) that a camera sees at its mirror direction, 64 x 64 pixels.
Its light comes by a mirror of base .9, through a pane of glass (thickness .1, base .99), or by a mirror bent to radius 4; it is a
sun of irradiance 3 at 45 degrees, or a spot 4.2 away. The closed form is the law's value `D G F / (4 mu_o)` toward the unfolded light times
the irradiance across the beam. Radiance in the middle, and the departure in the middle and of the plate's mean, in per
cent:

| light | .1 | .2 | .3 | .4 | .5 |
|---|---|---|---|---|---|
| a sun, direct | 416: 0, 0 | 138: 0, 0 | 34.8: +0.02, +0.25 | 11.5: +0.20, +1.09 | 4.68: +1.29, +3.49 |
| a sun by a mirror | 374: 0, 0 | 124: 0, -0.02 | 31.3: +0.02, +0.22 | 10.3: +0.20, +1.25 | 4.21: +1.29, +4.06 |
| a sun through a pane | 372: 0, +0.01 | 123: 0, +0.19 | 31.2: +0.02, +1.18 | 10.3: +0.23, +1.68 | 4.19: +1.42, +3.80 |
| a sun by a bent mirror | 99.8: +0.52, +0.48 | 38.9: -0.10, -0.03 | 10.3: -0.08, +0.33 | 3.42: +0.13, +1.43 | 1.4: +1.24, +4.24 |
| a spot, direct | 245: 0, 0 | 117: 0, 0 | 33.3: +0.02, +0.42 | 11.3: +0.20, +1.72 | 4.65: +1.30, +4.96 |
| a spot by a mirror | 221: +0.01, +0.01 | 105: +0.01, +0.01 | 30: +0.03, +0.41 | 10.2: +0.21, +1.68 | 4.19: +1.31, +4.90 |
| a spot through a pane | 226: +0.81, +1.19 | 106: +0.14, +1.11 | 30.4: +0.03, +0.93 | 10.3: +0.24, +2.39 | 4.25: +1.44, +5.73 |

*Direct* is the same light with nothing in its way, which the read has always found by connecting to it. Its departure at .4 and .5 is
no error: the material scatters a second time inside its surface, which the closed form leaves out. All rows are the list's, at every
roughness, narrow lobe or broad. By a flat mirror and through a pane the middle departs exactly as it does for direct light; the plate's mean differs by the
draws at the plate's edge. Before this light was given, all the rows but those of direct light were 0 up to roughness .3.

On matt receivers of albedo .1 the read gives what is right: .0608 by a mirror, also where mirror and receiver share one
cell, and .0874 under a pane. A mirror much smaller than a cell of its lattice sends .0752 where .0764 is right, over 8192 draws. A
sun that comes by a mirror and then by rough metal gives .0429 +- .0004 over fourteen lattices, where the same scene with the sun unfolded
gives .0420; one lattice of 48 a side scatters by some 7 %, for behind a lobe there are only single lines. These cases stand as a check,
`checks/backend/read/unfound_light`.

**What it costs.** Seconds, on a machine that others used; *before* is the first form of the pass, which had one lattice a source
of 128 a side, cut cells where corners parted, and laid the light at points that went by the triangles:

| scene | before, one thread | now, one thread | before, 24 threads | now, 24 threads |
|---|---|---|---|---|
| `workshop` | 77.9 | 6.6 | 8.2 | .50 |
| `arcade` | .8 | 2.2 | .26 | .16 |

A scene without a point, a spot or a sun, or with no cell that turns light, pays nothing and holds nothing.

Against the picture made with 512 cells a side (160 x 90, green): in `workshop` .042 % of the pixels are off by more than
1 % of white, before and now, and the mean by .005 %. In `arcade` they are .51 % where they were .26 %, and the mean is off by .015 %
where it was .05 %. These are whole patches of the floor at the borders of such light, which few of its beams reach: how much each gets
hangs on where the lines of a lattice of 48 fall.

**What is still not there.**

- *The Field read* has the row alone. It lacks the glitter of every lobe narrower than a direction square, of this light as of
  the rest; a wider one it shows blurred to the square and with 9 to 14 % of its light lost on the plate above.
- *The edge* of such light, a patch of sun behind a window, is as coarse as the cells' patches, in the row and in the list.
- *Noise at the borders.* With 48 cells a side some 6 % of the light that comes through a pane onto a matt plate falls on another patch than it should
  (against 512 cells a side); with 96 it is 3 %, at four times the cost. In `arcade`, where small and curved things turn 1/4000 of the light, more
  than half is misplaced so at 48.
- *Where it lies beside direct light* the seam is as wide as a patch, and in that band the sum can be up to 45 % too bright or half too dark.
- *A cell with no solved light* (`gaze.md` 8) has no row to read. A camera event there lacks this light, and `unknown`
  does not say so: it would have to book the weight of all that arrives, most of which the lines do find.
- *A cell that names no patch* (a scattering box made by hand, every kind but the formula cell) has its row, or, if it writes none, nothing.
- The readers that still go by `Reader::run` with lines at the camera event (Hybrid, `rank`, the split with leaves) are
  not repaired.

## 4. The record

One record holds the lines of a picture, or of any range of them. Everything is in the order in which
today's read adds it.

| part | holds | bytes |
|---|---|---|
| line | its first run, its repetition, whether a number was drawn for it, whether it was walked from the camera, the cell it meets first | 16 |
| run | the run it came from and what its share is divided by (so that a factor B finds goes on to its branches exactly as today), its first step, the first run that is not of its branch | 16 |
| step | its kind and its place in the list of that kind | 8 |
| step LIGHT | the colour; whether it belongs to the picture's part `value`, to `carried`, or to none | 12 |
| step ROW | the cell, its first weight and their number, which of the four kinds it is (a segment's, a line's end, a camera event's unfound light by unknown or by place: then its weights name places), the event's place in the cell (only an in-entry needs it) | 28 |
| step FACE | the cell, face, place, direction, weight | 40 |
| step CONTROL | the cell, side and entry, the weight, the number drawn | 28 |
| step UNKNOWN | the weight a cell with no solved light was to be read with | 12 |
| weight | set and index of the unknown, a colour | 20 |

No handle of a cell, no key and no ray is kept. B needs beside the record: the solution, the numbering, the
entries, the cells' product names, and, for a cell read through in-entries or on its faces, a copy of
its faces. A light of zero is not written: adding it changes nothing.

**Its size**, printed by `read_halves` and `read_scene` at 480 x 270 (one line a pixel, `g=2`); the last column is
measured for the last three and `blog_spheres`, for the others the same a line:

| scene | bytes a camera line | a picture 480 x 270 | a picture 1920 x 1080 |
|---|---|---|---|
| the dining room, overview and close | 245, 390 | 0.03, 0.05 GB | 0.5, 0.8 GB |
| the rooms with matt surfaces (three weights a row) | 730 to 760 | 0.10 GB | 1.6 GB |
| `blog_bleed`, `blog_spheres` | 1170, 1180 | 0.15 GB | 2.4 GB |
| `reading_room` | 3450 | 0.45 GB | 7.2 GB |
| `workshop` | 4030 | 0.52 GB | 8.4 GB |
| `arcade` (rows by direction: some 76 weights each) | 5050 | 0.65 GB | 10.5 GB |

The rows by direction make the size of the last three, nine tenths of it. A shorter row can only come from a
cell that writes one; merging equal unknowns here would change the order of the sum.

The size does not depend on the number of cells, lamps or bounces of the solve. It grows with the lines a
pixel and the repetitions.

**By default no picture's record is held.** `read_scene`, and every program that calls `lookup_render`, goes over the
picture in blocks of 64 pixels, the three parts for one block after another: a thread holds one block's record, 1.1 MB
at the most in `workshop`. The sizes of a whole picture above are what a program holds that asks everything before it
reads: `read_halves` does, to destroy the world in between, and a frame that asks before it solves would. Both use the
same functions and give the same picture, since no line knows of another.

## 4a. A in two steps: a line lands, its events are served

A camera line first LANDS: it is followed through mirrors, glass and lobes to its camera events and no further
(operations 4 to 8 on the way, the choice of the branches in 10). At each event stands a record of its own
(`front::Landed`). Later the events are SERVED: the sources' light (9), that through the slots (the rest of 10), the light no
line finds (12a, 12b), and the lattice of continued lines with their ends (11 to 13). The keys are the same, so are the draws, and the
runs of the finished record stand in the order they had, so the sums are those of one walk, bit by bit.

**Why the cut can lie there.** A run of a camera line ends at the first event it comes to, so what serves the event is
added at the end of that run, and the continued lines' runs follow it before the branches that left the event. Of the light
of a lamp seen in a narrow lobe the two parts fall on the two sides: what the line itself keeps, `p / (p + b)`, depends on
the lobe's density and on a lower bound of the lamp's, and is known when the line leaves (`Lamps::line_share`); the
connection through the lobe, which looks for lamps, belongs to serving (`Lamps::slot_light`).

**What a landing takes of the inputs**: the cells, the maps, the channels, which cells write rows, whether lamps are taken by place,
and whether light may arrive that no line finds. Not what a solve saw or laid: the lamps and the sky its faces saw, and where the unfound light
comes from. Those serving takes.

**What a record of an event holds**: the cell and its answer with the handle, the point, the weight, the key and the numbers of the line; what a
continued line has from its path (events and answers so far, its share, the gain of the branches drawn, whether a lobe's lattice is spent); the
open slots; the proof of the sky; and, where light may arrive that no line finds, the event's own row. It holds a handle, so the cells
must live until it is served.

**What neighbours know is made between the two.** When all lines of the first repetition have landed, their events are put
into groups by tiles of pixels and what is proven of the lamps for each is listed (`front::KnownLamps`;
[`implementation.md`](implementation.md) 7.1). It takes the cells and the index of the lamps, no light and no number. An
event keeps the name of its group; one of a later repetition finds the group again by its place. So the picture's landings
all stand before the first event is served, in `ray_render` and `flight_render` as in the fused frame.

Landing is the small part of A, 9 to 13 % of its seconds in four scenes (`reading_room` 9, `arcade` 10, `blog_spheres` 11, `workshop` 13). By the full
solve at 480 x 270 it holds 690 bytes a camera line in `blog_spheres`, 1,770 in `workshop`, 1,470 in `arcade`, 500 in `reading_room`. The lines of
the picture all land before the first of them is served; a repetition above the first lands and is served by itself.

The fused frame ([`gaze.md`](gaze.md) 12) lands all beams before the solve and serves them inside it.

## 4b. Flight by the same halves

The Flight read (`reader=flight`, [`implementation.md`](implementation.md) 6) asks the world the same questions as Ray
and reads the light differently. `D`, `T` and `C` are what they are there, and so is the calibration. What Ray's text
says of A, of B and of the record holds here too but for what follows.

**A camera line lands the same way** (4a), with the same lines, keys and draws. A landed event keeps two things more,
both the cell's words and neither a light: its own row always, and, on a side of direction squares, the *question* the
cell puts to the reading of `C` (`Receiver::project`): the chart, the point, the direction back along the line, the
weight, and the terms of the wide law.

**Which half does what:**

| share | operation | half | as Ray? |
|---|---|---|---|
| `D` | the lamps, the sky and the narrow sources at the event: closed forms where a lamp is seen whole, maps and connections | A, `serve` | the same call |
| `D` | the emission met without a turn: by the camera's line; the continued lines leave it out | A | the same rule |
| `T` | the light no line finds: the response toward its places, or the event's row on it | A asks, B reads the strengths | the same call |
| `T` | `g x g` continued lines: emission after a turn, sources without extent through a lobe; the end is the next broad event | A, `serve` | the same lines; of a lobe's lattice one line goes on at every event |
| `C` | the event's question, else its row, on the scattered light by `S` | A keeps it, B answers | Ray reads no row there |
| calibration | the rows the first stratum's line meets (media on its way, its broad end), weight `g^2` | A keeps them, B reads them | one line's rows where Ray keeps all |
| calibration | the nodes, their trust, `C'` | B, over all lines of a repetition | Ray has none |
| by the Ray rule | an event that emits, has a medium's row before it, or is in a cell without a record of `C` | as Ray, all of it | the same |

**The calibrating line's row is read on the whole solved light, not on the scattered.** What arrives at its end
straight from a lamp has had one broad event when it reaches `x`: it belongs to `C(x)`. Read on the scattered light
alone, `V` would lack the first bounce, and the calibration would take it out of `C`. The line's own emission and
lamps stay out, for they are `D` and `T`.

**Where the first half would want the solution.** In five places the obvious way to go on looks at the light.
Everything else goes by the world, the weight and the key. What is done instead:

1. *The answer to the cell's question.* The cell asks `project` in the middle of its answer and writes its row only if
   the reply is no. The reply takes the nodes of the cell's charts: the values of `C` and which states are open. The
   receiver keeps the question and says no, so the cell writes the row too, and B replies later. The price is a row
   that the reply would have spared, no line and no connection; the rows written are counted (`rows_written`). A frame
   whose beams ask for the region (4a, `asks`) needs that row in any case.

2. *Flight or the Ray rule at an event.* This hangs on `C`: whether the event names an open state, and whether the
   value is finite and not negative. It decides what the continued lines are for. But a state can be open only if it
   is made of what the region did not ask for, or for the larger part of faces it stopped at, and that is known when
   the region is, before any light. An event whose row names such a state is *in doubt*: its lines keep all their
   rows, and where a broad event writes none they go on as Ray's do, in a run of its own that is marked as beyond. B
   then takes either reading of the same lines: `C` and the light but for the runs beyond, or the light and all rows.
   In six scenes at 480 x 270 the full solve, which has no open states, refused no event; the gaze had 0 to 218 of
   some 120,000 in doubt and refused 0 to 159. If `C` has no answer at an event that was not in doubt, the second
   estimate of it by the calibrating line stands in its place; it is counted (`flight_by_line`) and was 0 in every run
   so far. Behind a turn there is none, and the event's weight goes to `unknown`.

3. *Whether any light turns in the world* (`Complement::nothing_turns`). The full solve says so from its light and
   from the cells, and then no line is sent. It is an input of A (`WorldInputs::nothing_turns`). The gaze never says it, and there the lines are
   sent.

4. *Whether an event is a receiver of the calibration.* It must be the line's first event at weight 1 with nothing
   before it: no term stands before it in its run, whatever light the term will have.

5. *What a repetition need not do again.* Where the first came to its event by one answer and nothing was drawn for
   it, the others meet the same event. A keeps the event, its light by maps where no number decides it, and whether
   its places were drawn (`front::KeptEvent`); a repetition is served from that under its own key and does not land
   (`World::serve_again`). B keeps the value of `C` and of the light by places (`front::KeptLight`).

The control of Ray (3) has no part here: Flight's lines read no entry on their way. `shell` above 1 is refused.

**What the record gets beside Ray's:**

| part | holds | for |
|---|---|---|
| step SCATTERED | the event's question (chart, point, direction, weight, the law's terms) and its row; or that the first repetition has the answer; whether it is in doubt, and whether it is the line's first | `C(x)` |
| marks of a run | that it is a continued line or came of one; that it calibrates, so that its rows are the second estimate and no term of the sum; that it is beyond a broad event | which reading a run belongs to |
| receiver, one a camera line | cell, chart, the point in the cell and in the world, the normal; whether the calibrating line met light that `C` holds and nothing gives it (a cell of bins alone, a medium that draws) | the calibration |

Three of four lines keep no row, so the record is the smaller one: where a row has some 76 weights (`arcade`) a camera
line keeps two, its own and the calibrating line's, where Ray keeps four.

**The light half** goes in three passes over the records of one repetition:

1. by line: `F = C(x)`, the sum of `D`, `T` and `C`, and for a receiver `V`. The charts and the nodes of a cell are
   made at the first question that names it, from the cell's own abilities (`surface_cubature`, `project_directions`):
   geometry applied to solved values, no line is asked. The cells must therefore live until here;

2. over all receivers: the sums of the nodes, and `C'(x)`. A receiver's mass is the area of surface its line stands
   for; it is the instrument's to say (`surface_of_line` for a pinhole) and is handed in by line. A receiver is the
   first event of its line and no other: what a branch comes to is another place;

3. by line again: the answer, `L + C' - C`. Then the back half weighs the answers, and the repetitions are averaged.

So the answer of a Flight line is not its own: it depends on the receivers around it (5 says so of the instrument).
The pixels can still be asked and read in blocks, but none is weighed before the last block of its repetition is read.
What stands for that long is the answers and the receivers, some 200 bytes a line.

**In a frame that asks before it has the light** (`FlightLines`): `land` by blocks of pixels, before any cell has
joined; `serve` by blocks for every repetition, when the region is known, with what it says of the record
(`front::ScatteredBefore`: which cells will have one, which states may be open); the sky's light after the light is
driven, as for Ray (`World::sky`); `take_nodes` for the calibration and `Record::name_cells` for the cells to be made
ready; then `read` by blocks and `finish`, one repetition after the other. A line of a later repetition that has
nothing kept lands anew when it is served. The read after a solve makes the same calls and has the states exactly
(`front::said_of`). No result depends on the order of the blocks.

**The files**, beside Ray's (6):

| file of `backend/read/` | holds |
|---|---|
| `front/walk`, `front/service.hpp` | the walk that landing, Ray's service and Flight's have in common; what both services do at an event |
| `front/flight_lines.cpp` | Flight's service of an event: its lines, the calibrating line's rows, the receiver |
| `front/scattered` | the reading of `C`, by a question and by a row |
| `front/flight_light` | the first pass: the answer of a line, and the two estimates of `C` |
| `spatial/charts`, `spatial/calibration` | the charts of a cell; the second pass |
| `flight_read` | the picture, by repetitions; the third pass |

**How it was held against the read in one piece** that it took the place of: by the gaze and by the full solve in
`blog_spheres`, `arcade`, `reading_room`, `workshop`, `hall` and `glass_ball_in_fog`, with one repetition and with
three. The pictures are equal to rounding but at the events by the Ray rule, 0 to 46 pixels of 129,600, whose lines
take another line of a lobe's lattice. No count of operations is above that read's.
`checks/backend/read/flight_halves` holds the readings of a record apart.

## 4c. A pixel as an area, where light passes a cell in part

A closed group of cells ([`cells.md`](cells.md), "The group") lets a share of every line through and says what the rest is on the mean. A pixel
that holds the edges of several such boxes cannot be answered by one line: which box the line meets is chance. So there the pixel is an
area (`backend/read/pixel_cut`):

1. **What stands before it.** The line through the middle of the pixel is followed past all closed groups to the first thing beside them that
   stops or turns it. Groups behind that are not seen by the pixel.
2. **The cut.** The square of the pixel is cut by the faces of the groups' boxes that look at the eye: convex polygons cut by the planes
   through the eye and an edge, exactly, on the picture. All lines of a region go through the same faces, in one order, for two regions of space
   do not cross. The areas of the regions are together the pixel's. No line is sent for this.
3. **The answers.** Every region asks its groups from the front to the back (`RayPart::area`), each with what the last has left. A group gives
   what goes straight through and one row, both the mean over the area: it divides the polygon by the places of `tau`. The rows stand in the
   record like those of a medium and ask the solve like any.
4. **What is left goes on as one line**, from a place of the pixel drawn in proportion to what is left there, with the whole of it, and passes
   the groups that have answered. It is right in the mean; how much it scatters from one run to the next is that of one line a pixel on whatever
   stands behind.

Within a region the shares of two groups one behind the other are multiplied as means, and a part of the polygon has the direction squares of its
middle line: a pixel is far narrower than a square, so few hold the border of two. A pixel that meets no closed group is as before, bit by bit.

## 5. Other instruments on the same record

After B, each line `(a, w)` (the point where it crosses a reference plane of the lens, its direction) has one
answer `L(a, w)`, in radiance, before any weight of the lens. For Ray this answer depends on the line and
its key and on nothing else: not on the pixel's size, not on a neighbour, not on the lines averaged with it.
(Flight's broad correction is made over a group of samples, so this does not carry over to it by itself.) A
picture is

    I_p = sum over i of W_pi L_i

and an instrument is only `W`. Let the kept lines cover the aperture `A` and, at each point of it, the
directions `D(a)`; a thin lens at distance `s` before the sensor and focused at distance `F` puts the line
`(a, u)`, `u` its slope, on the sensor at `x = s (u + a / F)` (up to the image's sign).

| change | other weights only | new lines where |
|---|---|---|
| a smaller stop, a mask in the aperture | yes: the weight of `a` outside it is zero | so few lines are left that the noise is too large; a pinhole is not the limit of a finite set of lines |
| a wider stop | no | the new ring of the aperture |
| another focus | yes where `u = x / s - a / F` stays in `D(a)`: each line lands elsewhere | the border: `u` moves by `a (1/F - 1/F')`, so a margin of `R \|1/F - 1/F'\|` in slope must have been asked for, `R` the radius |
| a shift or tilt of the sensor | yes, inside the directions covered | the strip that comes into view |
| a squeeze (two magnifications), a distortion | yes: the landing is rescaled | magnified until the lines are farther apart than the new pixels; what was not asked for between two lines cannot be read out of them |
| exposure, filter, vignetting of the lens | yes | never |
| the lens moved or turned about another point | turned about the aperture's centre: as a shift | moved: other lines through other points, so A and B again for them. The one exception is a new line that is an old one continued backwards through empty space: the same answer |

So it holds for every change that keeps the set of lines and only asks where they land; it ends where the
lines run out in extent (a margin decides that beforehand) or in density (their number does).

**Today's read does not have this freedom yet, for one reason only:** its lines are one a pixel from a single
point. With one point there is no aperture to stop and no focus to change; shift, squeeze and exposure already
hold. Nothing in A or B has to be changed for lines through a lens but operations 1 and 2: which lines are
asked, and their first meetings, since the camera's raster serves one origin at a time.

## 6. The files

| file of `backend/read/` | holds |
|---|---|
| `camera_lines` | the lines a camera asks, their first meetings, the sky's proofs there (operations 1 to 3) |
| `front/record` | the record |
| `front/ask` | A: `front::World::land`, one camera line to its events, and `serve`, the whole line appended to a record |
| `front/landing` | what stands at the events between the two (section 4a) |
| `front/lamps` | the lamps' direct light at an event, for A |
| `front/known_lamps`, `front/known_sky`, `front/shaft`, `front/blockers` | what groups of neighbouring events know of the lamps and the sky by proof; the hull of two polygons; what stands in it or covers it |
| `front/light` | B: `front::Light::read`, the answer of one line of a record |
| `front/control` | the control, a part of B that B is given or not; A only notes where it would stand |
| `front/scattered` | what Flight reads of the light with a broad event behind it (`front::Complement`): by a cell's question on a side of squares, by an event's row elsewhere |
| `spatial/charts` | the arriving light of a cell joined over its surface charts, made at the first question; for `front/scattered`, Field and Hybrid |
| `line_answer` | the answer of a line |
| `picture` | BACK: `PixelSum`, `weigh_pixels` |
| `ray_read` | the three for a range of pixels, and `ray_render`, the picture by blocks of them |

A is a walk of its own that holds what the Ray read uses. The numbers a line draws and the raster of a lattice's
directions (`line_keys.hpp`, `direction_view.hpp`) are shared with `Reader::run`, which serves the other readers and
refuses these two.

**What `Reader::run` still holds for others.** Ray and Flight do not go through it. As long as Hybrid
and the split with leaves are kept the control stands twice: in `front/control` and in `Reader::run`. If those two readers
went, these would go with them:

- *Hybrid* (`reader=hybrid`): the probe of one direction, its pilots and the lines asked again where its group is
  refused (`Run::probe`, `SpatialSample::decide` and `retry`), `compose_mixed`, and the hybrid half of `compose_spatial`;
- *the split with projected leaves* (`gather=split` without a reader, `leaves` above 0): `ReadInputs::split`, its branch
  of the lattice, `SplitProjection` and the split half of `projected.cpp`;
- *both together*: the second copy of the control (`shell_stop`, `shell_pending`) and the lattice's order for it.

A cell whose light is not solved (`ReadInputs::known`, `gaze.md` 8) is known to A by the same list, since such a cell may
never have made what it writes a row from: A asks it for its lines alone, takes the lamps' light there, and
notes the weight that was to be read; B adds it to `unknown`. A cell that is solved in part is A's like any other: B reads
its row a second time on what nothing asked for, and that is the weight. For A before the solve the list does not exist
yet; A then has to note at the end of a line both the row and what stands for it if the cell stays out: the lamps' light
there and that weight.

## 7. How the cut is checked

**What today's read is equal to.** On one thread two runs of the program give the same picture bit by bit (four scenes
tried). On twelve they do not: the frame before the read sums in the order the threads arrive, the solution differs
in its last digits, and a control near its threshold then turns the other way (`blog_nextroom`: a
largest difference of a pixel of 0.01 between two runs of the unsplit program). So on several threads the two reads
are compared in one process, on one solution. The same runs show the cut from outside: between one thread and
twelve the parts `value` and `carried` of the picture, which A alone makes, were equal to the bit in all
eighteen scenes, while in sixteen the rest was not.

**The checks and what they gave.** Compared are the picture and the arrays beside it that the program
makes: error, delta, span, value, carried, the rows' weight, path, cell and, in one process, `unknown`. "Equal" is bit
by bit. The rows marked * were run before the read of cells held in part was merged, which changed B alone; the others
after it.

| check | on | result |
|---|---|---|
| the unsplit read and this one, one process, one solution | the eighteen at 480 x 270, twelve threads and one | equal, all |
| the same | `blog_spheres`, `workshop`, `arcade`, `reading_room` at 1920 x 1080, twelve threads, and one thread * | equal, all |
| `read_halves`: B after the cells, the carrier, the maps and the channels are destroyed, BACK after the solution and the record are | the eighteen at 480 x 270 | equal to `read_scene`'s, all |
| the same under the address sanitizer | seven small rooms: rows on in-entries, on products and by direction, a face of a cell with no ray part, a mirror, a medium, a lamp | equal; no use of what is gone |
| the program before the change against the program after it, one thread | the eighteen at 480 x 270 | equal, all |
| the gaze's frame (`render_gaze by=gaze`) read before and after, one thread | `enclosure`, `two_lamps`, `blog_spheres`, `blog_mirror` at 160 x 90 | picture, `unknown` and error equal |
| the same at 480 x 270, `price=10 held=0.03 lineprice=0.1 sourceprice=0.1` | the street scene `hall` (4,064 events not answered) and `workshop` (991) | picture, `unknown` and error equal |
| `unknown_cells`, double precision, `reader=ray shell=1` | `blog_mirror` at 160 x 90 | every cell named known: 0 values changed; no unknown cell asked: 0 of 903 changed; the rows not read over the weight not answered: 1 in every cell that was asked |
| cells not held and cells held in part, set by hand | four scenes and six hand-made rooms | equal |
| * repetitions, more lines a pixel, `g=3`, `shell=1` and `4`, connections for maps, the camera's map by lines, media | twelve runs of six scenes, seventeen hand-made arrangements, two scenes with fog | equal |
| the other readers, whose shared parts moved | Flight on four scenes at 480 x 270; * Hybrid, rank and the split with leaves on two small ones | equal |

**The counts.** The rows read, their weights, the lines tested by the control and those it stopped, the lattice's lines and
the events are the same numbers before and after, in every run made in one process. Only the segments differ, by the rest of the
stopped lines. At 480 x 270:

| scene | segments before | segments after | added | rows read | lattice lines | stopped | bytes a line |
|---|---|---|---|---|---|---|---|
| `blog_mirror` | 1,797,151 | 2,033,933 | 13.2 % | 427,587 | 517,644 | 147,078 (28 %) | 818 |
| `blog_spheres` | 2,732,519 | 2,936,189 | 7.5 % | 728,227 | 607,453 | 135,252 (22 %) | 1176 |
| `blog_bleed` | 1,604,612 | 1,807,425 | 12.6 % | 379,357 | 518,398 | 139,041 (27 %) | 1165 |
| `two_boxes` | 1,456,198 | 1,684,800 | 15.7 % | 377,065 | 518,400 | 141,335 (27 %) | 752 |
| `two_lamps` | 1,480,471 | 1,684,800 | 13.8 % | 396,051 | 518,400 | 122,349 (24 %) | 749 |
| `steps` | 1,342,942 | 1,684,905 | 25.5 % | 336,290 | 518,400 | 182,110 (35 %) | 752 |
| `enclosure` | 1,482,484 | 1,713,060 | 15.6 % | 367,824 | 518,400 | 150,576 (29 %) | 755 |
| `big_lamp` | 1,471,281 | 1,759,336 | 19.6 % | 343,881 | 518,400 | 174,519 (34 %) | 755 |
| `small_lamp` | 1,472,906 | 1,735,196 | 17.8 % | 363,867 | 518,400 | 154,533 (30 %) | 753 |
| `blog_ladder` | 1,902,242 | 2,089,611 | 9.8 % | 451,959 | 517,896 | 129,426 (25 %) | 829 |
| `dining_overview` | 1,050,078 | 1,056,844 | 0.6 % | 85,402 | 224,308 | 4,639 (2 %) | 245 |
| `dining_close` | 1,735,652 | 1,748,847 | 0.8 % | 150,563 | 370,828 | 7,555 (2 %) | 390 |
| `slit` | 1,433,436 | 1,684,800 | 17.5 % | 367,238 | 518,400 | 151,162 (29 %) | 737 |
| `three_rooms` | 1,443,301 | 1,684,800 | 16.7 % | 374,782 | 518,400 | 143,618 (28 %) | 734 |
| `blog_nextroom` | 1,461,332 | 1,738,981 | 19.0 % | 347,365 | 518,398 | 171,033 (33 %) | 931 |
| `workshop` | 2,669,029 | 2,818,651 | 5.6 % | 447,945 | 515,077 | 117,318 (23 %) | 4025 |
| `arcade` | 2,551,537 | 2,763,553 | 8.3 % | 269,102 | 490,151 | 125,300 (26 %) | 5048 |
| `reading_room` | 2,747,221 | 2,912,481 | 6.0 % | 404,317 | 513,419 | 123,525 (24 %) | 3447 |

At 1920 x 1080:

| scene | segments before | segments after | added | rows read | lattice lines | stopped | bytes a line |
|---|---|---|---|---|---|---|---|
| `blog_spheres` | 43,739,952 | 46,996,168 | 7.4 % | 11,661,037 | 9,721,555 | 2,159,802 (22 %) | 1177 |
| `workshop` | 42,733,227 | 45,135,119 | 5.6 % | 7,161,259 | 8,250,572 | 1,882,267 (23 %) | 4032 |
| `arcade` | 40,848,738 | 44,261,114 | 8.3 % | 4,303,871 | 7,850,819 | 2,015,496 (26 %) | 5049 |
| `reading_room` | 43,978,169 | 46,623,568 | 6.0 % | 6,482,393 | 8,215,730 | 1,977,742 (24 %) | 3453 |

**The times of the parts**, 1920 x 1080, seconds summed over twelve threads on a machine that also did other work, so
their proportions are what counts:

| scene | asking the world | reading the light | the instrument |
|---|---|---|---|
| `blog_spheres` | 151 | 3.3 | 0.32 |
| `workshop` | 257 | 6.0 | 0.32 |
| `arcade` | 338 | 5.1 | 0.27 |
| `reading_room` | 230 | 4.2 | 0.27 |

A is 98 % of the read. Another instrument on the same record (section 5) costs the last column.

**What the cut costs where the solution stands already.** The least processor seconds of one thread at 480 x 270, the four
reads by turns in one process (six turns, twelve in `enclosure`):

| scene | before, with the control | before, without | after, with the control | after, without |
|---|---|---|---|---|
| `arcade` | 19.73 | 20.88 | 21.06 | 20.23 |
| `workshop` | 11.95 | 12.53 | 12.17 | 11.53 |
| `enclosure` | 2.01 | 1.99 | 2.02 | 1.80 |

In `arcade` the read is 6.7 % dearer than before: 5.8 % for the rest of the stopped lines, 4.2 % for finding the entries
where a line crosses its first faces, which only the control needs, less 3.3 % that the walk of its own saves. Without
the control the cut read costs 2.5 % more in `arcade` than the uncut one did with it, 3.5 % less in `workshop` and 10 %
less in `enclosure`, and has none of the control's noise.
