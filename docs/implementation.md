# The C++ implementation: what each stage computes

This is the specification of `cpp/`: the implementation of Pluma on the CPU, written from the
mathematics. Equation names in parentheses are those of [`formulation.md`](formulation.md).
Where this file and the formulation disagree, the formulation is right and this file is
corrected.

The implementation exists to be right and to be read. Every stage has ONE realisation, the
plainest one that is exact or converges to the exact value, and every stage has an identity
that is checked without looking at a picture. Speed is whatever that costs.

One file a stage, in the folder `implementation/`. The section numbers run through all the files
("6.5" is in `solve.md`), and the code cites them by file and number.

| Section | File | What it is |
| --- | --- | --- |
| 0 | [`rules.md`](implementation/rules.md) | Rules that hold everywhere |
| 1 | [`scene.md`](implementation/scene.md) | Scene |
| 2 | [`ownership.md`](implementation/ownership.md) | Ownership (A4) |
| 3 | [`interface.md`](implementation/interface.md) | The interface: faces, parts, bins, entries |
| 4 | [`empty_space.md`](implementation/empty_space.md) | The empty space: its table by geometry |
| 5 | [`unified_cell.md`](implementation/unified_cell.md) | The unified cell: the boundary between the front end and the back end |
| 6 | [`solve.md`](implementation/solve.md) | The solve (CARRY) |
| 7 | [`read.md`](implementation/read.md) | The read |
| 7.1 | [`readers.md`](implementation/readers.md) | The readers: what each takes by lines and what from the solved field, the lamps and the sky |
| 8 | [`truth.md`](implementation/truth.md) | The truth for the stages |
| 9 | [`checks.md`](implementation/checks.md) | Checks, in the order the stages are built |
| 10 | [`scenes.md`](implementation/scenes.md) | Scenes, from plain to hard |
| 11 | [`sharp_events.md`](implementation/sharp_events.md) | Sharp events (the stage after the diffuse chain) |
| 12 | [`not_here_yet.md`](implementation/not_here_yet.md) | What is not here yet |
| 13 | [`materials.md`](implementation/materials.md) | The ray end's materials |

Three pages work out one place of a section each:

| Refines | File | What it is |
| --- | --- | --- |
| 6 | [`transport_binding.md`](implementation/transport_binding.md) | Binding and transporting fields: which coefficients are accepted, how a column is split between the field and the lines, the correction, the launch ledger |
| 6.4, 6.6, 6.7 | [`field_in.md`](implementation/field_in.md) | A relation line that lands on an in-entry |
| 7.1 | [`finite_bins.md`](implementation/finite_bins.md) | The direct term of a finite bin of a lamp, and its penumbra |

[`cell_files.md`](implementation/cell_files.md) lists the arrays in which `render_gaze` writes the cells of a scene and what a
frame asked them, for another program that answers the same questions.
