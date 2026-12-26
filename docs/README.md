# docs

The formulation of Pluma as reference text, the specification of its C++ implementation, and the
guides to the code. The ideas in one page, with figures, are in [`how_it_works.md`](how_it_works.md).

## Reading order

**You want a picture.** [`getting_started.md`](getting_started.md) (build, render one scene, look at
the files), then [`scenes.md`](scenes.md) for what you can render, and [`results.md`](results.md) for
the pictures of the first version against their reference.

**You want the algorithm.** [`how_it_works.md`](how_it_works.md) (the ideas, with figures), then [`formulation.md`](formulation.md) (the mathematics: sections 1 to 4 for
the operator of a cell and the contract, 5 and 6 for the read-out and the finite representation, 7 for
path tracing as a special case), then [`contract.md`](contract.md) (what a cell must answer, with the
candidates compared), then [`architecture.md`](architecture.md) (where each part is in the code) and
[`implementation.md`](implementation.md) (what each stage computes and by which identity it is checked).

**You want figures to play with.** The [tutorial](https://kblueleaf-pluma-tutorial.htmlshare.site/?lang=en) (English and
Traditional Chinese) goes from the first lamp and wall to the whole of Pluma, and the page on
[Gaze](https://kblueleaf-pluma-gaze.htmlshare.site/) (Traditional Chinese) tells why and how the solve starts from the camera.

**You want the solve that starts from the camera.** [`gaze.md`](gaze.md), and [`read_halves.md`](read_halves.md) for how the
read joins it.

**You want to choose a solver.** [`backend_choices.md`](backend_choices.md): `solve=standard|compressed`, what each is.
The readers, in their order, are in [`readers.md`](implementation/readers.md).

**You want to write a kind of cell.** [`architecture.md`](architecture.md), then [`cells.md`](cells.md)
(what a kind must hand over, the shortest existing kind as an example), then section 5 of the
implementation, [`unified_cell.md`](implementation/unified_cell.md), and the rules in `../CLAUDE.md`.

**You want to check a claim.** [`results.md`](results.md) says how each number is made and by which
tool; [`checks.md`](implementation/checks.md) lists the checks in the order the stages are
built and [`truth.md`](implementation/truth.md) the truth each stage is held against; [`limits.md`](limits.md) says what is not
claimed. The programs and their arguments are in [`../cpp/README.md`](../cpp/README.md).

## Files

| file | what it holds |
| --- | --- |
| [`how_it_works.md`](how_it_works.md) | the ideas in one page, with figures: a cell as an operator, light as rays and a field, the three stages of a frame, the readers, the gaze. |
| [`formulation.md`](formulation.md) | the mathematics the articles rest on: the interface light field, the exact reformulation \(y=MHy+s\) and its regrouping of the Neumann series, the contract (C1)-(C4) and what a cell answers, the read-out, finite representation and the cut by the first smoothing event, path tracing as a specialization, numerical consistency, and (section 9) "Two carriers in general, the one error of the field, the read by carriers". Every equation has a bold name; the articles refer to equations by these names. |
| [`contract.md`](contract.md) | the cell contract in full: the candidate definitions K0 to K5 of what a cell must answer, the three facts each is judged by, their comparison and counts, and the checks of the cell-contract study (`../reference/cell_contract/`) with their numbers. |
| [`implementation.md`](implementation.md), `implementation/` | the index and one file a section: the specification of `../cpp/`, the implementation on the CPU: what each stage computes and by which identity it is checked, from the rules that hold everywhere through the scene, ownership, the interface, the empty space, the unified cell, the solve and the read, the truth for the stages, the checks, the scenes, sharp events and the ray end's materials; three more pages there work out one place of a section each. It is written from the formulation; where the two disagree the formulation is right. |
| [`backend_choices.md`](backend_choices.md) | the two solves (`standard`, `compressed`), with the compressed solve's mathematics, framework, concept, logic and intuition. |
| [`getting_started.md`](getting_started.md) | prerequisites, build (with its time), the two real types and the numerics file, the order of a command line and the exit codes, the first picture and the programs one runs after it, what a run writes and how to look at it, pictures of a few scenes in under a minute, the cost table's columns. |
| [`architecture.md`](architecture.md) | the chain as data flow, the answer of each kind of cell to each question of the cell contract, the folder rules. |
| [`cells.md`](cells.md) | how a kind of cell is written. |
| [`gaze.md`](gaze.md) | the solve that starts from the camera: which cells join, which sources give light, the waves of demand and of light, what the read is given, the gaze and the read in one frame. |
| [`read_halves.md`](read_halves.md) | the Ray and the Flight read in two halves, the Quill read, what asks the world and what reads the light, the record between them, the instrument. |
| [`read_presets.md`](read_presets.md) | the presets of the two reads, and how they were found. |
| [`scenes.md`](scenes.md) | the eighteen scenes of the gallery, the other named scenes, the toy scenes with their closed forms, how two regions share a face, what of glTF is read and what is not. |
| [`results.md`](results.md) | the pictures, the eighteen against their reference, the error against the work of path tracing, the gaze beside the full solve, and the toy scenes against their closed forms, with the method and the tools that make the tables. |
| [`rasterization.zh-TW.md`](rasterization.zh-TW.md) | (Traditional Chinese) a report on an older version: which look-ups by line a raster can answer instead, with the counts and how to run them again. The gather by raster and the direct reader it speaks of are no longer in the code. |
| [`limits.md`](limits.md) | what is not built, what is refused, what is known not to work as it should (with the numbers and the runs they are from), what was tried and taken out, the read-out's place, the implementation's departures from its own rules, and the directions that follow. |
| [`images/`](images/), [`pictures/`](pictures/) | the figures of the readme and of `how_it_works.md` (light and dark SVG, drawn by `../tools/readme_figures.py`) and the gallery's eighteen pictures (JPEG, made by `../tools/gallery.py`). |
