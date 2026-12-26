# The presets of the reads

A read has six counts of lines and draws ([`readers.md`](implementation/readers.md) 7.1): `g` continued lines a side of an
event's lattice, `gd` points a side of a light source at the camera's event, `gs` the same at the events of a line that
goes on, `dq` draws of a piece of a lamp that is half covered, `lobes` layers of the directions of a rough reflection,
`skyn` draws of the sky. `preset=NAME` sets all six; one that is given by hand wins. `reps` repeats the whole read and
belongs to no preset.

    render_gaze SCENE 1920 1080 by=fused reader=flight preset=P5
    read_scene  SCENE 1920 1080 reader=ray preset=R3 skyn=64

| Flight | `g` | `gd` | `gs` | `dq` | `lobes` | `skyn` | | Ray | `g` | `gd` | `gs` | `dq` | `lobes` | `skyn` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | 1 | 1 | 1 | 1 | 1 | 4 | | R1 | 1 | 1 | 1 | 1 | 1 | 4 |
| P2 | 1 | 2 | 1 | 2 | 1 | 16 | | R2 | 2 | 1 | 1 | 1 | 1 | 8 |
| P3 | 1 | 2 | 1 | 2 | 2 | 32 | | R3 | 2 | 2 | 1 | 2 | 1 | 32 |
| P4 | 1 | 4 | 1 | 2 | 2 | 64 | | R4 | 4 | 2 | 1 | 2 | 1 | 32 |
| P5 | 1 | 4 | 1 | 4 | 4 | 64 | | R5 | 4 | 4 | 1 | 4 | 2 | 128 |
| P6 | 1 | 4 | 1 | 4 | 8 | 128 | | R6 | 4 | 4 | 1 | 16 | 8 | 128 |
| P7 | 2 | 4 | 1 | 4 | 8 | 128 | | R7 | 8 | 2 | 1 | 2 | 1 | 32 |
| P8 | 2 | 4 | 1 | 8 | 16 | 128 | | R8 | 8 | 4 | 1 | 4 | 2 | 128 |
| P9 | 4 | 4 | 1 | 16 | 16 | 256 | | | | | | | | |

**How they were found.** From the cheapest setting, each step raised the one count that gained the most for the time it
took, over six scenes, until the read took eight times as long; once for each read, in the renderer on the GPU, which
computes the same reads. Up to P6 a step costs little: together twice the time of P1. `gs` was never worth its time. For
Flight more draws at the event come first and more continued lines last; for Ray `g` comes first. At the same time spent,
a higher preset is better than more repetitions of a lower one, until P8 and R6.

Without a preset the counts are those of the program (`g=2`, `gd=1`, `gs=1`, `dq=1`, `lobes=1`, `skyn=16`).

The gaze has settings of its own (`quality=fast|normal|fine`, [`gaze.md`](gaze.md) 9): they say how much of the light is
solved, a preset says how it is read, and one does not change the other.
