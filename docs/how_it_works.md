# How it works

The ideas of Pluma in one page, with figures: what a cell is, how light is split in two, the stages of a frame, how a
picture is read, and the solve that starts from the camera. The mathematics is in [`formulation.md`](formulation.md).

## An object is an operator

Put a box around an object and divide its faces into **bins**, each a small patch of the face and a small range of
directions. Light enters through some bins and leaves through others. However many times it bounces inside, the output
is linear in the input, so the object is a matrix `M`. If it shines by itself, it also has a source `s`:

```text
light out = M × light in + s
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/operator-dark.svg">
  <img src="images/operator-light.svg" width="960" alt="Top, a diffuse block, rough metal and a mirror receive the same light, each with its computed matrix: broad smooth blocks, small blurred spots, a few sharp entries. Bottom, two objects that share a face: A sends 1.25 and B sends 0.50, and the same 1.25 as a sum of bounces.">
</picture>

The box with its object is a **cell**. What leaves one cell enters the next, and empty space is a cell too. Joining them
all gives one linear system for the whole scene, and its solution already contains every bounce.

## Light is rays plus a field

A diffuse wall blurs whatever reaches it, so a few bins describe its light well. A mirror keeps every direction apart,
and no reasonable number of bins can hold that. Pluma therefore splits light in two. The **field** is the part stored in
the bins and goes through matrices. The **rays** are the part that stays sharp and go from cell to cell as lines.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/light-dark.svg">
  <img src="images/light-light.svg" width="960" alt="Top, a picture of four spheres as the sum of the light its lines bring and the light the field holds. Bottom, the same light on one face with no bins, coarse bins, finer bins and infinitely fine bins: the share of the field grows and fewer rays are left.">
</picture>

The bins set where the split falls. With none, all light is rays and Pluma is path tracing. With infinitely fine bins,
all light is field and the scene is one large matrix. Useful settings lie in between.

## A cell answers one question

The rest of the program knows an object only by its answer to a line that arrives. The answer is an **event**: a row of
weights on the cell's own bins (its field part), lines that go on (its ray part), and any light of its own.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/cell-dark.svg">
  <img src="images/cell-light.svg" width="960" alt="Top, what a mirror, a diffuse block and rough metal do with a line: one line goes on, weights on bins, or both. Bottom left, the lines of C++ at the heart of the mirror cell. Bottom right, seven kinds of cell all end as the type UnifiedCell, the only type the solve and the read see.">
</picture>

Eight kinds come with the repository:

| Kind of cell | How it gets its operator |
| --- | --- |
| `triangles` | traces lines inside the cell |
| `formula` | evaluates the material's law on each surface; the default of `read_scene` |
| `analytic` | traces lines against exact planes and spheres, with no triangles |
| `emitter` | gives light and has no matrix |
| `medium` | follows lines as they scatter in homogeneous fog |
| `table` | a matrix you supply, measured or computed elsewhere |
| `empty` | carries light from face to face |
| `group` | traces lines through many cells that lie in one box, which then answer as one |

Writing your own is a new folder in the front end: [`cells.md`](cells.md).

## A frame: build, solve, read

A frame has three stages, and each is needed less often than the next:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/frame-dark.svg">
  <img src="images/frame-light.svg" width="960" alt="The three stages of a frame with their measured seconds: build 2.5, solve 0.6, read 0.7. Below, the matrix of the loop with each cell's own operator on the diagonal and the links between cells off it, and a table of which stages a moving camera, a changed lamp, a moved object and a changed object need again.">
</picture>

- **Build** finds which faces touch and makes each cell's matrix.
- **Solve** repeats `u = A u + b` until the field stands still. Every round runs the same matrix products, so
  the work of a round is regular and known in advance.
- **Read** answers the camera. The solved field stays valid when the camera moves.

## Reading the field at a point

The solved field is an average over each bin, and a pixel needs the light at one point. The default reader, **Flight**,
sorts the light at that point by what happened to it since it left the lamp, and adds three shares:

| Share | What it is | How it is read |
| --- | --- | --- |
| first flight | light straight from a lamp or the sky | a ray to the lamp, so shadows keep their edge |
| turned light | light that only met mirrors and glass, such as the bright spot under a glass ball | a few rays through them |
| the rest | everything that has bounced off a surface | the stored field, with the other two shares taken out |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/shares-dark.svg">
  <img src="images/shares-light.svg" width="960" alt="Top, one point on the floor: a ray to the lamp for first flight, stored light arriving from the wall for the rest, and a ray through a glass ball to the lamp for turned light. Below, the three shares and their sum as pictures, for four spheres and for an arcade.">
</picture>

The rays also check the field. Where many of them agree that a wall is brighter or darker than the field says, the field
is corrected there; where they only scatter around it, it stays. The rays give the level and the field gives the smooth
shape.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/check-dark.svg">
  <img src="images/check-light.svg" width="960" alt="Top, two plots of a wall. Where single rays scatter evenly around the field, the corrected curve stays on it. Where they agree that the field is too dark, the corrected curve rises to the true light. Bottom, the arcade with the field alone, after the check, and as the reference: the ceiling gains the brightness it lacked.">
</picture>

Flight is the last of a row of ways to read the same solution, each of which does with the light what the one before does not.
**Rank** sends lines over the whole hemisphere of the point and reads the stored light where they end. **Finite angular
domains** take what the point sees by its solid angle, not by the lines that happen to meet it. **Field** sends no line and
smooths the stored light at the point. **Ray** sends a few lines on and connects to the lamps, so the shadows are right.
**Hybrid** weighs Field against Ray. **Flight** weighs nothing and parts the light instead. **Quill**, below, takes the rest
from places on the surfaces that look out once for all pixels near them.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/read-dark.svg">
  <img src="images/read-light.svg" width="960" alt="Three readers on two scenes. Ray sends lines on and reads the field where they land: correct shadows, grain on every wall. Field reads the field at the point and smooths it over the surface: no grain, spread shadows. Flight adds direct light, the field and the light turned by mirrors and glass: sharp shadows and clean walls.">
</picture>

## Gaze: start from the camera

The full solve answers for every place in the world, before anyone looks. Often one camera looks, and most of the world
does not matter to it. **Pluma-Gaze** uses the same cells and the same equation, and lets the camera decide which part of
it is ever written down:

1. **The measurement chooses the cells.** The camera's lines land on a few surfaces. Each of those surfaces looks out and
   asks the ones it sees, and they ask on, as long as an answer still changes the picture.
2. **The cells choose the sources.** Only the lamps that the chosen cells see give light.
3. **The sources drive the solve.** Their light goes round between the chosen cells until it stands still.

It keeps no light and no relation between two objects from one frame to the next, so anything may move. The matrices of
the objects are kept, for they move with them.

The read is part of it. Where a line of the camera lands, a record stands that receives light while the solve runs, and
the picture is made from the records. The camera's walk through the scene is made once.

Little is asked in vain. Neighbouring pixels on one surface settle together which lamps and which parts of the sky they
see whole, which are hidden from them, and which stand behind an edge. What is seen whole is computed by a formula and has
no noise, what is hidden is not asked, and only the rest is sampled.

**Quill** (`reader=quill`) is a reader that only the gaze has. Shadows and the light turned by mirrors and glass come as in
Flight. For everything else no pixel sends a line of its own to the light: places on the visible surfaces look out once on
the solved light, along 128 even directions and by 128 lines to where that light is strong, and each pixel takes the smooth
mean of the places near it. One line from every pixel says beforehand how
near things are there, so that a corner never takes the light of the open floor beside it. Walls come out without grain, the
light in corners is finer than the bins, and when the camera moves Quill is the steadier of the two. A frame takes some 10 to 35 % longer than with Flight.

Of many small things the gaze starts from the coarse (`apart=rule`): a group of cells, or of squares of a face, answers as
one until a pixel can tell its inside apart or its light weighs on the picture. An open square with 4,096 small things
takes 21 s instead of 60 from near and 0.5 s instead of 1.7 from far (measured before the last speed-ups, published with
version `7cca6297`), a street of 19,263 cells 8.5 s instead of 10.7. In rooms
it wins nothing and costs up to 5 %. `quality=normal` works so; `apart=all` tells everything apart.
[`limits.md`](limits.md) says what is still wrong with it.

| | | |
| --- | --- | --- |
| ![Four spheres](pictures/gaze/blog_spheres.jpg)<br>four spheres: 11 of 12 cells, 2.6 s | ![An arcade in the sun](pictures/gaze/arcade.jpg)<br>arcade: 38 of 39 cells, 6.5 s | ![A reading room](pictures/gaze/reading_room.jpg)<br>reading room: 143 of 178 cells, 5.6 s |
| ![A workshop with tiled walls](pictures/gaze/workshop.jpg)<br>workshop: 36 of 37 cells, 7.6 s | ![A hall with galleries](pictures/gaze/hall.jpg)<br>hall: 321 of 343 cells, 3.3 s | ![The hall in its street](pictures/gaze/district.jpg)<br>the hall in its street: 1150 of 2400 cells, 6.2 s |

One frame each at 960 × 540 with one repetition, Flight, no denoiser. The times are those of version `7a25149f` with 48
threads; the matrices of the objects are made before and are not in them. The same scenes
stand beside the full solve in [`results.md`](results.md#the-gaze-beside-the-full-solve).

```bash
cmake --build cpp/out/build --target render_gaze -j 8
cpp/out/build/render_gaze workshop 960 540 by=fused reader=flight quality=normal
```

`reader=flight|ray|quill` picks the reader, `quality=fast|normal|fine` says how much of the light is solved, `preset=P1` to
`P9` (Flight) and `R1` to `R8` (Ray) how finely it is read ([`read_presets.md`](read_presets.md)). The idea from the beginning, with figures to play with, is on
[its own page](https://kblueleaf-pluma-gaze.htmlshare.site/) (Traditional Chinese); the specification is
[`gaze.md`](gaze.md).
