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

## 3b. Who brings a lamp's light by turns

A lamp with extent can be met by a line, and it can be asked from the event or from its own side. A path from the lamp to
the first broad surface is told apart by what turns it on the way, never by what a line happens to hit
(`front::Way`, `front/way.hpp`):

| way | turns | who brings it |
|---|---|---|
| `STRAIGHT` | none; a sharp surface or a pane that sends a line on unturned is none | `D`, the event's connection |
| `ONE_FLAT_MIRROR` | one perfect flat mirror that its cell names | the event, from the lamp's image ([`implementation.md`](implementation.md) 7.1), where its group is told of images; else its lines |
| `SHARP` | sharp ones in any other way: a curved mirror, clear glass, two and more | the lamp, where the frame sends its lines (3c); else the event's continued lines |
| `ONE_LOBE` | one through a lobe with a width and nothing else | the lamp, as for `SHARP`; else the event's lines and what they ask of the lamps through the lobe |
| `LOBES` | two such lobes or more, one after another, and nothing else | of a source without extent the lamp, as for `ONE_LOBE`; else the event's continued lines |
| `BROAD` | through a lobe with a width in any other way | the event's continued lines |

A line carries its way from the event it left, and a new broad event begins it anew. What turned it is asked of `carry/sharp_turns`. It leaves out the emission of the lamps
that are asked by their images where its way is `ONE_FLAT_MIRROR`; both sides ask `MirroredLamps` which mirrors and which
lamps those are. The sky, a sun, and a lamp that is no even polygon have no image here. `T` stays the same integral.

The image is a shortcut: a cell offers it by saying which flat mirrors it has (`Ability::FLAT_MIRRORS`), and nothing rests on it. Without it
(`mirrorimages=0`, or no groups) there is no `ONE_FLAT_MIRROR`: such a mirror is told by its answer alone, one line and no width, and is
`SHARP` as any other turn.

## 3c. The light of a lamp by sharp turns, from the lamp

A lamp with an extent can be met by a line, but by way of a ball of chrome or glass it is met rarely: its image there
spans a thousandth of the hemisphere and less, an event sends `g x g` lines, and one that meets it stands for hundreds of
events that did not. The picture shows single white points where the light is even. The integral is the same from its other
end, and from there it is smooth: a line from the lamp always lands. So this part of `T` is brought from the lamps. What
`T` is does not change.

**Who brings what is settled by the path, never by a hit.** A path from a lamp by one turn or more, *all of them sharp* (a
mirror, clear glass, a passage that turns the line), to the first event with a width is the lamp's to bring, but for the way by
*exactly one perfect flat mirror* where the events have the lamp's image in it (3b); and where points
can be taken of all that the lamp's surfaces emit (`Source::gives_points`). An event has a width where its response has a
density: a kernel, or a slot with a `line_kernel`. All else stays with the event: what comes by its images, by a
lobe with a width and any other turn beside it, from the sky, from a lamp that gives no points, and what a medium emits. Both sides say it by the
same words, `front::Way` (`read/front/way.hpp`), and ask one place what turned a line (`carry/sharp_turns`). The lamp's is the way
`SHARP`:

- the walk from the lamp ends at the first event with a width and lays there what has come by the way `SHARP`. A flat mirror it
  goes on from, for what a second turn makes of the light;
- a line of the read that has left an event which is given this light, and whose way since is `SHARP`, leaves out the surface of a
  lamp that gives points (`from_lamp`). The events that are given it are the camera's. One may be left by its field law or by a lobe of its own: the light from the lamp meets its whole response, broad and narrow.
  After a lobe at any later event the line keeps what it meets.

**By one lobe with a width** the light comes from the lamp in the same way, `ONE_LOBE`, unless the frame leaves it out (`turnedlobes=0`). A rough ball shows a wall a small highlight that one
line in thousands meets, and to ask the lamp from there helps only the line that got there. A sheet takes *one line of the lobe*, with the same two
numbers for all its corners, as if it were a sharp turn, and ends at the next event with a width. So its tiles lie beside each other as those of a mirror do,
and no tile draws for itself. The width of the lobe comes from the sheets: each point of the lamp takes another line of it, and their numbers
lie evenly (`take_lobes`). Its weight is what the cell says of that line, so the mean is right. How many points there are goes by how far another line
of the lobe lands, as by how far the lamp's part does (below).

The lines of the events leave this light out twice over: the lamp they hit after the lobe, and what is asked of the lamp at the lobe
(`Lamps::slot_light`). Every event behind the lobe of a camera's event is given the lamps' light itself. Where a line came to it straight from the
first one's lobe, what its own lobe sends there is of the way `ONE_LOBE` to the first, and is left out as well (`Packet::lobe_after_lobe`).

**A source without extent** (a point, a spot, a sun with no width) can be met by no line, so an event connects its lobes to it
(`Lamps::through_slots`). A line of the event before that reaches a narrow lobe by chance finds a glint there: a white point, or, where a place
takes the line for many events, a soft bright patch on a wall. So its light by lobes alone comes from its side as well (`turnedbare=1`), however many
they are. It is one step, repeated: where a line of the source lands on an event with a width, its light is laid there, and from there it goes on by one line
of that event's lobe. The pair is the source and the cell of the first lobe, and stands for every such chain. A line that has left an event which is given
this light, and has come since by lobes alone (`front::by_lobes`) or straight, leaves out at the next lobe what comes there from such a source
(`TurnedPairs::has_bare(source, cell of the lobe)`).

- *Two lobes are not the second half of one.* In `workshop` the spot lights the inside of a copper pot, which lights itself, and it the wall. That light
  is .2 % of the picture. While the lines of the events had it, it was 57 to 85 % of the excess of the pixels that stand out. To give the pot's event
  what one lobe has laid on it did not help (that excess, summed over eight pictures, went from 1,406 to 1,377): the chance is not in the line inside the pot but in the one from the wall
  that meets the small highlight. With the chain from the source it is less than a third (1,393 to 420), and squares of 17 pixels on the wall and the board scatter by .037 of their light in place of .072.
- *What is wide at an event answers to this light, and its own narrow lobe does not* (`TurnedBeam::goes_on`): what the lobe sends on is the chain's next
  step, and what a lobe sends to the camera the camera's own line finds, as before. A single line of the chain laid on the pot, seen in the pot's lobe, was
  a white point.
- A tile is made small for the outline of its first landings. Behind the second lobe there is none left, and of tiles smaller than a sixteenth of their sheet
  so many go on that each stands for that much, as a line alone. With all of them the light of the turns cost up to two and a half times as much; with one for each tile
  undivided it left strokes on the walls, one line each. So it costs next to nothing. A faint one goes on by a draw as in every walk.

- It has one point, so all evenness comes from the lobe: it has `turnedmost` x `turnedmost` sheets (`add_bare_sheets`), which share its light and take a line of the lobe each. Their tiles part the directions of the
  point or the spot, or the plane across a sun; the power of a tile is the law of the source summed over 4 x 4 parts of it.
- How wide a sheet's light is spread is the lobe's width alone. Where the second line that measures it lands on another cell it is the angle between the two times the way.
- The rule of specks needs what a lamp with an extent has of its own, the radiance that a line finds. Here the lobe makes it: the irradiance across the light times the lobe's density, times the
  cosine of the arrival over that of the way on, times what the lobe takes (`TurnedLight::Landing::seen`).
- *Which part of a lobe is a line, the event says*, for this light and for that of a lamp with an extent. A cell holds a lobe as lines or in its row by how wide it is as seen from where one asks, so the same way may be a line
  from the wall and none from the source, as for metal of roughness .25. The sheet's light goes on by all of the response, and from where it lands a line is sent back to the lobe: of the light the part is laid that this line would
  connect (`Walk::connected_part`). The rest is in the row. With the source's own word in its place a quarter of the light was missing by a copper pot in `workshop`, the most of it on a board with holes. With the lamp's word for a lamp with an extent, held against what the lines of a board connect (the check below, metal of roughness .30, lit at 46 and seen at 20 degrees), .58 of the lobe came
  twice: the lamp's side laid it and the row of the cell had it. Of a chain every lobe is asked so, each from the event after it.
- A line alone is laid over four times the width of its tile, also past the edge of its surface, where nothing has it. In `workshop` this light is .07 +- .03 % of the picture less than what the lines of Flight's events
  connect, all of it by the board and the wall round it. The light by two lobes and more is as much less there (.07 +- .01 %, 48 pairs of pictures), by the holes of
  the board and the edges of the wall; two plates and a floor hold the chain to the law (the check of this light). To lay a line alone narrower at an edge brought back .02 % and made the strokes on the board twice as strong; tiles 25 times as small brought back .03 %.
- **The solve gets nothing of it**: the source's own lines bring it there, through lobes too ([`gaze.md`](gaze.md) 7).

*Not brought, and who has it:* its light by a sharp turn first, which is the unfound light (3a); by a lobe and a sharp turn, which the lines of the events connect as before; by a lobe too wide to be a line, which is in the row of its
cell; that of a sun with a width and of a spot wider than a hemisphere (`Source::unmapped`), which lines can meet; and that of a pair whose glints the rule of specks lets pass.

A path that the lamp's side does not follow to its end (the most events, the weight's cut) is missing; both ends have such bounds.

**One point of a lamp is a source without extent**, with the cosine law, for its part of an emitting piece. It has a sheet
of tiles over the rectangle round each cell that may turn light, as the sources of 3a have, and a sheet's light is that whose
first event is in its cell. Neighbouring tiles share their corners, so on one smooth surface the tiles of one point land beside
each other with no gap and no overlap. The points are the middles of `n x n` equal parts of the piece. Not a point of its own
for each tile: neighbours would then land apart, in blotches. Not a drawn point either: with the tiles of all points in
step, eight drawn points missed the light in the middle of the wall below by 8 and 4 % (20 and 60 tiles), eight middles by 3 and
2 %. And the tiles of the points are set off against each other, so that the steps from tile to tile do not fall together:
then the middles miss it by .2 %.

A line leaves the lamp's surface as one of its own emission does, from the event or the face that the cell names for the point
(`EmitterGroup::leaving`). From the bare point it would meet that surface again wherever rounding puts the point behind it: in a scene that
stands askew half of this light was lost so.

**A tile** is sent by its four corners and by a line of its own, drawn in it (`carry/turned_light`). Its corners alone say what is done
with it, its line whether there is light: then a tile's light is right in the mean, whatever is smaller than the tile. (Were its
own line asked whether to divide it, a small mirror that a line in ten meets would lose nine tenths of its light.) At each event:

1. the corners met the same (the same cell, as many sharp slots, a width or none) and where that is on one surface, over
   which the light is spread evenly: the area at one corner is no more than 1.1 times that at another. The light is laid between
   them, and goes on by every sharp slot. A slot that carries little goes on by a draw, one for the whole sheet: a faint branch has
   fewer points of the lamp, and each of them covers all it reaches;
2. else the tile is divided into its quarters, as often as its sheet allows (below) and while it carries more than an undivided
   tile of the last level would. The quarters are followed the way their tile came, and only for what is not laid yet. A tile
   wider than a quarter of the cell none of whose corners meets the cell is divided too, for the cell may stand between them;
3. what is left at the last level is the line's. Four lines are sent round it, as far off as the tile's corners are from its
   middle; one that goes another way there is sent half as far off, and so on to an eighth, and so are all four where the light
   folds over between them. Between them the light is laid. Where that fails nothing says how wide it lands: it is laid over
   four times the width the tile would have after as long a straight way. So wide it is a faint error and no spot, and never a point.

**A tile is spread by what its point stands for.** A point of the lamp stands for a part of it, and a line of a lobe for a part of
the lobe. Where the light gathers, a tile lands narrower than these parts would move it, and each sheet would be seen by itself: streaks and
spots in place of one soft patch. There the light of a tile, even on a parallelogram, is folded with its movement along either side: it is even in
the middle and falls to nothing over the border (`TurnedBeam::fall`). The sum is the tile's own, and tiles that lie beside each other still add up to even
light. Three more lines measure the movement. Two start at the ends of the lamp's part and are aimed at the same place of the first surface; one takes another line of the lobe,
and of what it is moved by, a sheet's part is one over the root of the number of points. A tile gathers where it is narrower, across its way, than it was at
its first event. Elsewhere the tiles beside each other are the better cover and stay as they landed: neighbours that do not land alike are no
parallelograms of one grid, and all of them spread missed 36 % of the light by two flat mirrors in the middle of a floor.

The light of a line alone has no tile beside it that would share its border, so its edge would always show. It is spread too, by its movement and by its own width at the least.

*It is spread no farther than the surface goes on.* A line beside the tile's own, of the same direction, is sent into the cell through each of the four
corners; where one of them does not land there, the spread is halved, down to an eighth, and then the tile stays as it was. Without this the rim of the wall
of `check_turned_light` lost 5 to 15 % of its light to the air beside it. That a third thing stands before a corner is not asked. (Nor may such a line start in the air a little before the surface:
the place can lie in the region of another cell, and a walk begins in none.)

**Whose light, and how many tiles** (`fused/turned_lines`). A lamp and a cell that turns its light first are a **pair**. The lamp's side
brings all the light of some pairs and none of the others', which stays with the events' lines. A line of the read knows the pair of what it
meets: the lamp, and the cell of its last event before it. So nothing comes twice and nothing is left to nobody, whichever pairs
are taken (`carry/turned_pairs`). What a camera's line meets so behind an event's own lobe is met before the pairs are known; the landing
notes it as undecided, and it is left out or not when the record is served.

- *Which pairs are taken* is told by the specks they would leave. One line of an event that finds a lamp of radiance `L` by turns that let `T`
  through brings `L T / N` times the event's albedo, `N` the lines of a pixel's events; the place has `E / pi` times the same albedo, `E` the irradiance of its cell by
  the sources. Is the first over the second no more than `turnedspeck` (a half), it is grain, and the events may keep it. Else it is a speck, and the light
  `F` that a pilot of the pair brings there says how many: a line finds the lamp with the chance `E_p / (pi L T)`, `E_p` what the pair adds to the irradiance,
  so of a cell of the area `A` with `n` pixels it is `N n F / (pi A L T)` lines, each way through glass by itself. A pair that leaves specks in
  more than `turnedfound` (1 in 200,000) of the picture's pixels is taken. By this the hall's mirror and two lamps leave 272 and 161 specks and
  a bottle in `workshop` 6 to 9. Neither what a pair brings to the whole picture nor the demand on its cell says it: what the entries' lines find by way of
  a mirror passes no demand through the mirror's cell, and the hall's mirror, with 1,710 white points, was worth .004 of a line there.
- *What a pair is worth* says how many tiles it has. It is counted in lines of section 7 of [`gaze.md`](gaze.md): the demand on the in-entries of the cell
  over the line price, times the share that this pair's light, come on by turns, has in all lamps' light that reaches the cell. The demand is there before
  any light (`gaze::lines_to_turn`). The share is told by the same pilot, one point a piece and 4 x 4 tiles, whose light is not kept: a lamp behind
  a wall takes no share from one that is seen. The light by sharp turns and that by one lobe are pairs of their own.
- *A pilot has as many tiles as its pair may be worth.* A thin leg turns light that four tiles across a cell miss. The bound that says which pairs have a pilot
  (below) says in how many tiles the light of one of them would be worth taking. So a pair that is not found worth it, and whose bound asks for more tiles than were sent, has another round with twice as many a side, 32
  at the most. In `workshop` a table's leg is taken in all of eight pictures, before in six. A source without extent has no such bound and one round.
  A tile that is not divided lands by its own line alone, so where that line meets nothing that turns it, or nothing by which the pair has light, its
  corners are not sent; the hall's mirror, whose light by one flat mirror the events have by themselves, has all its rounds so.
- *Which pairs have a pilot* is asked of the lamps' index: for each cell from the brightest branch on, by the bound of what
  it can send there, until all that is left could not be worth a millionth of a line. And a pair whose light, all of it laid where the picture has the
  most pixels for the surface and by four ways, would leave too few specks has none.
- *Points* a side of a piece: so many that the part of each moves the light by no more than `turnedmoves` (a half) of the
  width that a quarter of the cell lands with, as the pilot saw it (in tiles of its first round, whichever took the pair); at least `turnedpoints` for a lamp of two pieces, fewer for one of many,
  whose pieces are points enough; at most `turnedmost`. A pair worth little has no fewer: with one point a piece the light by the hall's mirror
  had hard outlines on the pavement and the counters, in the mean of many pictures too.
- *Tiles*: the lines the pair is worth, shared by its pieces and their points, one a sheet at the least. Where the light is not even they are
  divided until the smallest stands for `turnedsmallest` (a half) of a line, and in any case until the cell has one for each nine of the specks. The tiles of a
  lobe stand for four times as much. With a fifth in the place of the half `blog_spheres` sends twice the lines, and the line of light under its glass ball
  is .061 off its mean in place of .074. A line alone that carries less than .07 of its tile's light where it lands is laid by the way it came, with no lines round it:
  in the bottles of `workshop` that was half of all answers, and the picture stays as it was.

All of these are ratios; no length is asked.

**What an event is given** (`carry/turned_beams`). The beams are kept as they landed, in an index of space, and not by patch: a
patch of the floor below is wider than the bright line under the glass ball. An event asks for those over its place. Each gives its flux over its area
across the light, from the direction there between its corners', and the event answers with its whole response; a matt
one, which answers by the cosine alone, is asked once for their sum. That needs no solution, so it is done when the record is served. The solve takes the same light where the tiles' own lines landed ([`gaze.md`](gaze.md) 7).
Neighbours ask for the same beams, so a group of events on one plane ([`implementation.md`](implementation.md) 7.1) fetches those over its rectangle once
and its events try them alone (`front/group_beams`). Where the rectangle reaches into as many leaves of the index as it has events, or would
name as many beams as a leaf does, each event asks for itself: the light under a glass ball is thousands of beams on a few pixels.

**A source without extent held against the law** (the same check): the plate of rough metal under a point, a spot and a sun, a board beside them. With 512 sheets the board's mean is within 1 % of the
law, and for roughness .2 to .27 of that part of it which lines from the board connect; with 128 sheets one draw of the lobe's lines is 1 to 3 % off, with 32 up to 14 %.

**Held against a quadrature** (`checks/backend/lamp/turned_light`): a mirroring ball of radius 1 at the origin, a lamp and a wall of side 1
that face down at (-1, 0, 3) and (1, 0, 3), radiance 1. In the wall's middle the irradiance is .003744279, in its mean .003678878.

| points a triangle, tiles along the ball | lines | middle | light on the wall |
|---|---|---|---|
| 2 x 2, 20 | 55,665 | -.2 % | -.1 % |
| 2 x 2, 60 | 265,981 | -.2 % | +.4 % |
| 4 x 4, 60 | 1,061,921 | +.1 % | +.0 % |

By two flat mirrors over a floor the light in its middle is that of the lamp unfolded in both, to .05 %; by one under a matt board to
.01 %, and to .4 % at the worst where that scene is turned and moved in 24 ways. Where the events have the lamp's image nothing is laid.

By a ball and by a plate of rough metal (roughness .1 and .2) in the place of the mirrors, against the metal's law summed over the ball or the plate and
the lamp, with 192 and 128 sheets: the mean over the wall's middle is .5 and .3 % off, the board's .5 and .9 %, and a place of them 3 % and 1 %. With 12 sheets by
the ball it was 8 and 12 %.

*Why 1.1.* The edges of a tile are straight, so of light with a bent outline a coarse tile leaves out the rim and lays that light within. By a
ball of clear glass on a floor, with 2 in the place of 1.1, all the light of the spot was there (1.0002 of a quadrature from the floor), but its
outermost band had .935 of what is due, and beside the ball that band is all one sees. With 1.1 it has .990, and .999 with three times as many
tiles along the ball. To spread the light within a tile by its corners' areas, and not evenly, changed the band by .002 alone.

**In the scenes** (960 x 540, `normal`), 8 streams, against the same frame with this light left to the lines of the events
(`turnedpoints=0`). A white point is a pixel over one and a half times the median of the 7 x 7 round it; the gold ball is left out.

| `blog_spheres` | by the events' lines | from the lamp |
|---|---|---|
| white points in a frame, all | 2399 | 1068 |
| on the red wall, the back wall, the green wall, the floor in front | 141, 360, 147, 379 | 11, 136, 115, 69 |
| the picture's mean over the path tracer's | -.59 % +- .36 | -.63 % +- .35 |
| the same frame's mean, one against the other | | -.04 % +- .02 |
| the patch of light on the floor at the right, its mean against the other's | | -2.8 % +- .8 |
| the bright line under the glass ball, the same | | -3.3 % +- 2.0 |

Every white point that is left on the walls and on the floor comes by the lobe of the gold ball: with that light taken out as well there
is none. The bright line under the glass ball and the small image of the lamp that the chrome ball throws onto the gold one stand
whole in every frame, where a frame had single points before.

In `workshop` ten pairs, the lamps with the bottles, are taken of 42 tried. This light made 39 white points in a frame and makes none now;
it is .016 % of the picture. The events' lines bring .011 % of it, for they end after 8 events (`me`) and a bottle takes four each way
through; with 32 events they agree. `arcade`, `reading_room`, `hall` and `district` have no such pair, and their pictures are the same
to the bit: the first two have a sun, a sky and a lamp that gives no points, the last two nothing that turns light sharply before what is seen.

| | lines | their seconds | the second frame |
|---|---|---|---|
| `blog_spheres` | 279,000 | .5 | 3.6 to 5.8, by the machine's load |
| `workshop` | 88,000 | .5 | 6.9 to 7.3 |
| `hall` | 0 | .003 | |

Beside the lines the events ask for the beams over them, 35 each in `blog_spheres`: .5 s on 20 threads.

The Ray read and the Quill read take this light by the same call, with the same effect on the points. Of Quill's 2.4 million lines for `T` in
`blog_spheres` 662 then still meet a lamp, all by a lobe; of 2.1 million in `workshop` 104, and 4,311 bring the light of a point through a
lobe; in `hall` none of 2 million brings anything. In `arcade` 118,000 of 2 million do, nearly all of the sky or the sun by a lobe.

**What is not there.**

- *A lobe with a width.* What of a lamp comes to a wall by the gold ball stays with the events' lines, and their white points with it.
- *The place where the light folds over* has streaks: the patch at the right of the floor is there in its place, but stands out by
  1.14 of the floor round it, where the path tracer has 1.20 and 8 x 8 points with 6 levels 1.20.
- *The full solve* and the gaze followed by a read do not use it: there the lines of the events find this light as before.
- *Lamps that send their light by lines of their own* (`Asset::emits_by_lines`: the shaded lamp of `reading_room`) give no points, and the
  sky gives none.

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
| the sky through a narrow lobe | by the line that goes on, or, where it would outweigh the event's straight light, along the lines of the lobe's lattice, and the line leaves it out | A, `serve` and `sky` | the same call |
| `D` | the emission met without a turn: by the camera's line; the continued lines leave it out | A | the same rule |
| `T` | the light no line finds: the response toward its places, or the event's row on it | A asks, B reads the strengths | the same call |
| `T` | the images of lamps in one flat mirror (3b), drawn among the event's lamps in part | A, `serve` | the same call |
| `T` | the lamps' light by the way `SHARP`, where it comes from their side (3c): the response toward the beams over the event | A, `serve` | the same call |
| `T` | `g x g` continued lines: emission after a turn but for those images and that light, sources without extent through a lobe; the end is the next broad event | A, `serve` | the same lines; of a lobe's lattice one line goes on at every event, picked by its weight |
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
| `spatial/charts`, `spatial/calibration` | the charts of a cell; the second pass: the nodes are filled, then applied to the receivers |
| `flight_read` | the picture, by repetitions; the third pass |

**How it was held against the read in one piece** that it took the place of: by the gaze and by the full solve in
`blog_spheres`, `arcade`, `reading_room`, `workshop`, `hall` and `glass_ball_in_fog`, with one repetition and with
three. The pictures are equal to rounding but at the events by the Ray rule, 0 to 46 pixels of 129,600, whose lines
take another line of a lobe's lattice. No count of operations is above that read's.
`checks/backend/read/flight_halves` holds the readings of a record apart.

## 4c. A pixel as a bundle of lines, where light passes a cell in part

A closed group of cells ([`cells.md`](cells.md), "The group") lets a share of every line through and says what the rest is on the mean. A pixel
that holds the edges of several such boxes cannot be answered by one line: which box the line meets is chance. So there the pixel is a
bundle of 8 x 8 lines (`backend/read/pixel_cut`), as many as a group has places on a side, a lattice with a shift of the pixel's own:

1. **Each line goes by itself** from the eye through the closed groups it meets, and through what takes nothing of it, until anything stops, turns or
   weakens it. A group behind that is no matter of this line.
2. **The answers.** Along a line every group gives its share `tau` for the place and the direction the line enters by, and the shares are multiplied
   along the line, not as means over the pixel: gaps that stand behind each other stay behind each other. What a group sends by itself is
   added, and the row of what is scattered. The rows of all lines on one group are one row of the pixel, which stands in the record like that of a
   medium.
3. **What is left goes on as one line**, one of the 64, drawn in proportion to what each has left, with the whole of it, and passes the groups that have
   answered. It is right in the mean; how much it scatters from one run to the next is that of one line a pixel on whatever stands behind.

What this leaves out: `tau` is a mean over a direction square, and the eye looks along one direction. A lamp behind a swarm of bodies in rows
came out at .92 +- .03 of its light with 8 x 8 squares (32 streams) and at .96 +- .03 with 32 x 32 (21 streams): a little too dark, and
whether by the squares is not settled. A pixel that meets no closed group is as before, bit by bit.

## 4d. Quill: places on the surfaces look out

The Quill read (`reader=quill`, in the fused frame alone) is `L(x) = D(x) + T(x) + unfound(x) + Q(x)`. `D`, `T` and the light no line
finds are Flight's (4b), by the same calls. `Q` is all light with a broad event behind it. No pixel sends a line for it: some of the events where
the beams landed are *places*, each looks out once along many directions on the solved light, and every event reads the places near it.

**A place looks out** by `M = quillside^2` lines: half go to patches with light (below), half along `M_0 = M / 2` even directions, a rank-1 lattice of the square with one shift for the whole picture, whose stride is the one that keeps the nearest two points farthest apart in the whole and in its parts, taken to the
hemisphere by the density `q = (cos + 1/2) / (2 pi)` (`place_direction`) in a frame that is a function of the normal alone: the least turn that takes one fixed axis to it. All places
of a plane so look the same way with the same numbers, and what error the directions make is a tint and not grain. **No reader's answer over a line's chance may be without bound**: an event has a normal of its own, by a normal map some tens of degrees off the place's, so its answer does not fall to 0 at the place's horizon, and a density by the cosine alone does; the spread of what one line brings then has no bound, and one line at the horizon was three quarters of a place's light to an event. In even light and with a reader turned by 41 degrees one line's spread is .74 of the mean, and that of a lattice of 128 .007 (by the cosine .16). A line goes by the walk of a
continued line, through passes and sharp turns, to its first broad event, and brings `L_j`, the solved light of that event's row. Emission and sources it
meets before are `D` or `T` and are left out. Of a lobe's lattice one line goes on, and of the branches of an event, what a clear surface reflects and what it lets through, one as well, but at the first event that parts the line: drawn by its weight, it stands for all of them, with the same number for the same direction of all places. (Were one drawn at the first surface too, a weak reflection would stand for the whole direction now and then, and print a pale spot beside a glass.) (Behind a row of bottles a direction that parts at every surface became a hundred lines.) A direction stands for `c = cos / (pi q)` in a mean over the hemisphere by the cosine, 1 in the mean and 4/3 at the most; every share of a place's directions that is said below is taken by `c`.

**How near things are, every event says itself.** An event in a corner may be hidden from what a place in the open sees, and that place cannot know it: a place that covered such an event printed a spot of twice the light there, in some frames and not in others. So every event `x`, place or not, sends **one line** by the density `q` for its way alone (`World::nearness`): it writes no row and asks no light, follows what goes straight on (clear glass) and ends where it is turned or stopped, at `l`; `c / l` is its word, 0 if it leaves the scene. (At a mirror it ends too: the mirror's edge hides and shows as any other does.) Then

    1 / h(x) = sum_y v_y c_y / l_y / sum_y v_y        over the 16 events y nearest to x that lie on its surface, itself among them        v_y = 1 - d_y^2 / d_16^2

or over those there are within 16 pixels. The lines of pixels beside each other are drawn by the numbers of one even sequence in the order of the quarters of quarters, so those of near ones are spread evenly. `v` goes to 0 at the farthest, or the mean would jump where two lie equally far. An event that touches another surface has `l = 0` and all near it a mean distance of 0, but where it is the farthest, without weight, it has no say. One line alone says little (10 to 90 % of what it says of a corner lie a hundred times apart), 4 leave a tail of 20 times too far, 16 are within a factor of two.
A line could stop at `m h`, which changes `1 / h` by less than `1 / m`: at `m = 4` that saves an eighth of the way, and `h` is not known when it goes. It is not done.

**On one surface.** `h` cannot say whether two points share one: a wall seen through a hole of a board looks far into the room, and the board a finger before it looks the same way. The way between the two says it with their normals: `off = max(0, |n . d| - |n' - n|) / sqrt(1 - facing^2)`, `d` the way's direction. A surface that bends from `n` to `n'` leaves the plane by no more than that turn; the rest counts against the most that two normals which look the same way are turned. It is 0 on one plane or one bend, and from 1 on the two do not know each other. Among the 16 a way counts `1 / (1 - off)` times its length.

An open sky says nothing of what stands beside, and 16 lines may miss it, so where a place is made its distance is bounded by what others see: `H_i = min(h_i, h_j + |x_i - x_j|)` over the events `j` of the coarse levels (32 to 4 pixels, below) whose normal is within `facing` of its own. (Over all events the least of so many uncertain numbers lies too low: a quarter more places for the same picture. Without the bound the error of what lies between places grows: a floor before a mirror is off by 1 %.)

**Read at an event** `x` with the normal `n`, from the places `i`:

    w_i(x) = max(0, 1 - sqrt(|x - x_i|^2 / R_i(x)^2 + off^2)) max(0, (n . n_i - facing) / (1 - facing))       R_i(x) = max(reach min(H_i, h(x)), 4 a s_i)
    Q(x) = sum_i w_i Q_i(x) / sum_i w_i

`a` is the angle of a pixel and `s_i` the length of the camera's way to the place, so that `w >= 1/2` within two pixels of it. For a diffuse event `Q_i = rho(x) (1/M_0) sum_j c_j L_ij`,
the albedo of `x` itself. For one with a broad lobe the event's own response `k` is summed over the directions, `sum_j k(x, w_ij) L_ij / (M_0 q_ij)`. The lines to patches add to both sums, with the weights given below.
Where the cell says that the response is a sum of few functions of the cosine against the place's normal (`RayPart::by_cosine`, a shortcut: `lobeless`), the place keeps its light summed over each of them, `S_k = sum L f_k(w . n)`, and the event adds their factors: the same sum in another order. An event with another normal `n'` reads `S_k + V_k . (n' - n)`, `V_k = sum L f_k'(w . n) w`: the first order in the turn, taken where `1 - n . n'`, the size of the second order, is at most `place_turn` (1e-3), and by all directions beyond. A place makes the sums that events near it ask for, and none where fewer events would read them than there are sums to make.
The even directions belong to a place's normal and are made once for each; the light of the places of one normal is joined by weight first, and then multiplied once by the event's answers. The lines to patches are directions of their own at every place: the event is asked for all of those of its places at once.
The weights are positive and sum to one, so a value stays among those of the places. `reach`, `facing` and the angle are ratios: no length decides anything. A place is read by the **lesser** of the two distances, for what is near one of the two points may hide from it what the other sees; and `leastreach` pixels far at the least, along its surface alone, by `off`.

**Which events are places.** An event is *covered* where `sum_i w_i >= 1/2`. The pixels are taken from the coarse to the fine: every 32nd of a row and a column, then those of
16, 8, 4, 2 and 1 that are new, a level in twelve parts, by which of the two numbers is odd and by every other one along both. The events of a part are asked whether the places that stand cover them; those left open become places in the order of the pixels, but for those that one before them now covers. As `h` is known before, nobody looks out for it and no radius changes afterwards: once through the levels every event is covered, and a thing that nothing else covers is a place itself. Then all places look out together.

**Whom a line serves.** A place of the levels 32, 16, 8 and 4 looks along all `M_0` directions (level 4 too, or the parts show as streaks and mottle in the corner of a ceiling, for some 5 % of a frame). One of a finer level serves few pixels and takes one of `quillparts` (4) parts of the lattice, every fourth direction, another than the places beside it in its level; an event there reads several, so the parts come together again. But where a quarter or more of the weight of its lines goes on from an event within twice its mean distance, that is, where glass or a mirror stands close by, a fine place looks along all of them too: what comes by such a thing differs much from one part to the next, and the parts would print beside the foot of a glass ball.

**An event behind a turn**, seen in a mirror, glass or a lobe, is made no place. Where places stand for it all the same it reads them. Else its `Q` is Flight's `C` (4b): the scattered light by patch, asked for by the same question or read by the event's row. As in Flight nothing calibrates it there, for a receiver of the calibration is the first event of a line. It takes no line and brings no grain.
An event in doubt, whose record may not know all it names, sends its lines for the turned light with their rows, and by the Ray rule they stand for its `Q` if the record has no answer (`leave_out_rows` takes the rows out where it has one); so does an event in a cell without a record. The record is made for the cells of such events alone.

**Where Quill's own counts end.** With more lines, a smaller `reach` and a smaller `leastreach` (the pixels a place is read far at the least, 4) `Q` goes to what Ray reads of the same solve. At 480 x 270, with no ability used and one solve, the shift of the places' lattice alone moves a picture by 1.09, .48, .22 % (`blog_spheres`) and 12.3, 4.5, 1.6 % (`reading_room`) of the mean light (root mean square of the pixels, about the mean of six shifts at the finest)
for 256, 1024, 4096 lines and `reach` .4, .2, .1. The mean of many shifts keeps what `reach` and `leastreach` smooth: in blocks of 6 pixels that of the first is .6 and 3.0 % off that of the finest, that of the second .2 and 1.2 %, and with `leastreach` at 1 the finest itself moves by .1 and .9 %. What none of them changes stands on the glass and the chrome ball: an event behind a turn reads by patch, and its error is the solve's.

**The turned light by the places** (`turnedplaces=1`). Then no event sends lines for `T`. A lamp by one flat mirror is one more lamp of the event (3b), and by any other sharp way it comes from the lamp's side; what is left is the sky, a sun and the lamps behind lobes, and the light behind those: wide and smooth. The directions of a place walk through turns as an event's lines do. They keep what turned light they
meet, by the same rule of who brings which lamp, and `L_ij` is all light but the direct: the event reads it as it reads `Q`. No line goes to a patch for the light that a turn brings. Only an event behind a turn sends lines, for it may have no place; where a place covers it they are left out again, light and rows. The event's own narrow lobe keeps its line: that is what the pixel sees in the polish.

**The sky by the places** (`skyplaces=1`, the default). A direction of a place that leaves the scene with nothing in its way brings the sky's radiance there, but for a sun. Not every place does: where few directions meet the sky, through a window across a room, one more or less of them prints a stain, and there an event's own connections leave a fine grain. What counts is what the *others* near the place met, never its own directions,
or the lucky ones would be kept and light be gained: one in 16 of its even directions in the mean or more, and the place brings the sky (with one in 64 the floor of a gallery that sees it through a slot was clouded: blocks of 20 pixels off by .12 in the median, .05 with one in 16); else the sky's part, which it keeps apart, is taken out of its light. An event asks for the sky itself by the share of the weight of its places that do not bring it, so there is no step between the two. An event whose response has a lobe too narrow for the directions
(one of the even ones would stand for more than `directionshare` percent of it, told by the answers alone) takes the places' light without the sky and asks for all of it. The places go before the connections to the sky. Where the sky holds something small and bright (so that one direction would stand for more than that share of a place's light) all of it stays with the events. No line of a place goes to the sky on purpose. Nothing of this asks an ability. Known: under the hem of a curtain that hangs just above a floor the thin shadow of the sky is weaker than by the events' connections.

**Lines to patches.** One even direction stands for `1/M_0` of the hemisphere, so a thing smaller than that and much brighter than the rest makes a step where a direction finds it and none beside it. Half of a place's lines therefore go where the light is. When the light stands, every patch of a broad surface in the solve with a shape and
with light is an item (`gaze::lit_patches`): its middle, its normal, its area `A_s` (that of its triangles) and its radiance `L_s`, the mean over the directions out of it of what the solve found and of what its surfaces scatter of the cell's own lamps. A place at `x` with the normal `n` weighs **every** item by

    g_s = L_s A_s [n . d + 1/2]+ [-n_s . d]+ / (r^2 + A_s / pi)       p(s) = g_s / sum g        `r d` the way from x to the middle of s

where `[.]+` is no cosine at the middle but a mean over the patch, for of every patch of which any point can be seen `p(s) > 0` must hold, or its light has the even directions alone (2.9 % of the light of a vault, at one place a third of it). A corner of `s` lies off the place's plane by `r n . d` and at most `e = a sqrt(1 - (n . n_s)^2) + b |n . n_s|` more or less, `a` the farthest that a corner lies from the middle and `b` off the patch's plane; and it looks back at the place by `-r n_s . d` and at most `b + t r`, `t` the farthest that a triangle's normal lies from `n_s`.
Each is taken as spread evenly over that interval, and the mean is taken of what is above 0: of a number about `X` within `E` the share `S = (min(max(X, -E), E) + E) / (2 E)` is above 0, with the mean `E S^2 + max(0, X - E)`. For a small flat patch these are the cosines at its middle. `r^2 + A_s / pi` is the form of a disc seen from its axis and has a bound close to it. The place weighs without asking what hides a patch, and draws `k` items by `p`, as many as it has even directions `n_0` (`M_0`, or a part of it at a fine place); a line goes to an even point of each. Both kinds of line find the light of `s`, so each is divided by how often lines of both kinds come that way **in the mean**, `N = n_0 q + k p(s) r^2 / (A_s cos')` to a steradian, `r` and `cos'` at the line's own end:

- an even direction that ends on `s` with nothing on its way that turned it brings `L n_0 q / N` in place of `L`;
- a line to `s` brings `L / N` over the solid angle, with no cosine at the place in it;
- an even direction that ends elsewhere (behind a turn, in a medium, on the sky, on what is no item or has `p = 0`) brings `L` whole, for no other line comes that way.

A line that does not come to the very point it was sent to (`place_reached`) brings nothing: something stands before it. The value is always what the line itself found, so `p` decides the spread and never the mean: only a patch of which no point can be seen has none. Dividing by the number of lines that *happened* to come, in place of the mean number, is worth nothing: it takes the chance out of neither.
The k-th draw takes the same number for the choice, the triangle and the point at every place, one pattern for the whole picture that has nothing to do with the lattice; a fine place takes every fourth of them, the same at all. So places beside each other, and the frames of a slow walk, go to mostly the same patches.
There is no tree over the items and no estimate: one loop over flat arrays (`PatchWeights`), of some places times patches. A tree by bounds of the boxes was tried on paper and in numbers and keeps too little of the gain.

`checks/backend/read/places` holds this on light that is given: in a closed room where all shines alike `Q` is the albedo to the lattice's error by the even directions alone, and with the lines to patches the mean over 16 shifts is that without within its error; the directions lie by their density, a turned reader's answer over it stays under 4, the weights of patches are the means they stand for, and each of which a corner is seen has one; under a panel with a board before it, where every event is its own place, the root mean square off the closed form is under that of an edge under `M` points, `M^(-3/4)`, and a read lies outside the closed form's values at the places it reads by no more than the largest error of one of these; under a panel so wide that all points are equally far from it, no place is read farther than `reach` times the closed form of `h`; a scene a thousand times larger or smaller has the same places and the same values.

**When.** After the light is driven (`gaze.md` 12, step 6). Serving leaves an event's `Q` out and keeps the event and a place for its light in the record, as it does
for the sky (`front::OpenPlaces`). A look is walked and read at once; what stands is a place's `M` values. The light is made ready of all cells in the solve, for a place may see any.

**By the Ray rule** stay the events that a place cannot stand for: a collision in a medium, an event without a kernel, and one that takes broad light from both sides.

**What it does not hold.** The light at a line's end is the mean of a patch. A spot of the sun that is small beside its patch has the patch's mean. What is small and bright and comes by a turn, through glass or off a mirror, is found by the even directions alone
and printed on the surfaces once for each; so is what is hidden from most places and small. A place on one of two parallel planes near each other counts for the other.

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
| `front/lamps/lamps` | the lamps' direct light at an event, for A |
| `front/way` | which way a line has come since the event it left, and so who brings a lamp's light (3b) |
| `front/lamps/mirrored_lamps` | the images of lamps in flat mirrors: which a group of events may see, what is seen of one, a point of it |
| `front/lamps/known_lamps`, `front/lamps/known_sky`, `front/lamps/shaft`, `front/lamps/blockers` | what groups of neighbouring events know of the lamps and the sky by proof; the hull of two polygons; what stands in it or covers it |
| `front/places/` | Quill (section 4d): the places and how they are laid (`places`), their light summed by the cosine (`place_sums`), what bounds and finds them (`place_index`), the events' lines beside them (`quill_lines`), who brings the sky (`sky_by_places`) |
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
