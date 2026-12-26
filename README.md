# Pluma: Composable Blockwise Optical Operators for Unified Ray–Field Light Transport and Measurement

[![Article](https://img.shields.io/badge/article-English%20%7C%20%E7%B9%81%E9%AB%94%E4%B8%AD%E6%96%87-0969DA)](https://kohakublueleaf.github.io/Pluma/)
[![Tutorial](https://img.shields.io/badge/tutorial-English%20%7C%20%E7%B9%81%E9%AB%94%E4%B8%AD%E6%96%87-BF8700)](https://kblueleaf-pluma-tutorial.htmlshare.site/?lang=en)
[![Gaze](https://img.shields.io/badge/Gaze-%E7%B9%81%E9%AB%94%E4%B8%AD%E6%96%87-BF3989)](https://kblueleaf-pluma-gaze.htmlshare.site/)
[![Docs](https://img.shields.io/badge/docs-index-1A7F37)](docs/README.md)
[![License: CC BY-NC 4.0](https://img.shields.io/badge/license-CC%20BY--NC%204.0-8250DF)](LICENSE)

**Light is rays plus a field. An object is an operator on light. A picture is what those operators do together.**

Path tracing finds the light in a room by following random paths, one at a time, and every pixel starts over. Pluma
cuts the room into blocks, one for each object, and asks each block a single question: light comes in, what goes out?
The answers are joined into one linear system that is solved once. Every pixel then reads the bounced light from that
solution, and sends rays only for what has to be sharp.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/teaser-dark.svg">
  <img src="docs/images/teaser-light.svg" width="1280" alt="Pluma in four steps on one scene. 1, the scene is cut into cells, a box around every object. 2, a cell is an operator: field and rays go in, the matrix M acts, field and rays come out. 3, the solve repeats u = A u + b, from the light of the lamp in round 1 to every bounce. 4, the read adds the light that rays bring and the light the field holds, and their sum is the picture.">
</picture>

## Highlights

- **Every bounce at once.** The solve goes to the sum of all bounces with matrix products. It has no random numbers,
  and the result serves every pixel.
- **Smooth light as a field, sharp light as rays.** Both halves come from one equation, so the picture is their plain
  sum. With no field at all, Pluma is path tracing.
- **An object is a black box.** Triangles, a formula, fog, a lamp or a measured table all give the same kind of answer.
  The solver never sees a triangle, a normal or a material.
- **Objects are independent.** Each has its own matrix. Change one object and only its matrix is rebuilt
  before the next solve.
- **Only what the camera asks for.** [Pluma-Gaze](docs/how_it_works.md#gaze-start-from-the-camera) starts from the camera and solves the
  part of the world that this picture needs, from nothing in every frame. The larger the world, the more it leaves out.
- **Small to build.** C++20, the standard library and OpenMP. The repository includes the path tracer that makes the
  references.

## Quick start

You need Linux, a C++20 compiler with OpenMP, and CMake 3.22 or newer.

```bash
git clone https://github.com/KohakuBlueleaf/Pluma.git && cd Pluma
cmake -S cpp -B cpp/out/build -DCMAKE_BUILD_TYPE=Release
cmake --build cpp/out/build --target read_scene -j 8
cpp/out/build/read_scene enclosure 640 360
```

The last line renders the ball in a box, in about 7 seconds on 9 threads of a machine with other work. From its output:

```text
scene enclosure: 12 regions, 36550 triangles, 13 materials, loaded 0.3 s
frame: 13 cells, 75968 entries, 5.4 s; solve 1 rounds, last change 1.2e-04
read lookup 640x360: 1.0 s (frame 5.4 s); camera lines 230400 (1.00 a pixel), ...
parts of the picture (means): ... line-carried arrival 0.103321, field-carried (the rest) 0.084180, ...
```

| File in `cpp/out/` | What it is |
| --- | --- |
| `enclosure_lookup_map.ppm` | the picture, ready to look at |
| `enclosure_lookup_map.npy` | the same picture in linear radiance |
| `enclosure_lookup_map_carried.npy` | the part of the light that lines brought |
| `enclosure_lookup_map_cell.npy` | the cell each pixel sees |
| `enclosure_lookup_map_cost.txt` | the work, counted by kind |

Try `blog_spheres`, `two_lamps` or `workshop` next. [`docs/scenes.md`](docs/scenes.md) lists every scene and says how to
bring your own in glTF.

The frame that starts from the camera, and for that solves only what the picture needs, is a program of its own:

```bash
cmake --build cpp/out/build --target render_gaze -j 8
cpp/out/build/render_gaze workshop 960 540 by=fused reader=flight quality=normal
```

## The parts

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/pipeline-dark.svg">
  <img src="docs/images/pipeline-light.svg" width="960" alt="The program from left to right: the scene, a front end with a folder for each kind of cell, the unified cell that both sides know, and a back end with a folder for each stage, ending in the picture. The path tracer reads the same scene and makes the references.">
</picture>

| Folder | What is in it |
| --- | --- |
| [`cpp/`](cpp/README.md) | the renderer: a front end with a folder for each kind of cell, a back end with a folder for each stage, and the reference path tracer |
| [`docs/`](docs/README.md) | the mathematics, the cell contract, the specification and the guides |
| [`reference/`](reference/) | a small Python implementation on toy scenes |
| [`blog/`](blog/README.md) | the article in English and Traditional Chinese, with its figures and the tools that build it |
| `tools/` | scripts that make the pictures, tables and figures |

## Limits

It runs on the CPU and is not real-time. The bins have a size, so light that changes within one is averaged. Light that glass
and mirrors focus starts as bright dots at the lowest cost. A scene comes with its regions: Pluma does not cut up a found scene
by itself. [`docs/limits.md`](docs/limits.md) has the full list, with the numbers.

## Where to read on

| Document | Read it for |
| --- | --- |
| [The article](https://kohakublueleaf.github.io/Pluma/) | the whole idea from the beginning, with figures |
| [The tutorial](https://kblueleaf-pluma-tutorial.htmlshare.site/?lang=en) | the same from the first lamp and wall, step by step, with figures to play with (English and Traditional Chinese) |
| [The page on Gaze](https://kblueleaf-pluma-gaze.htmlshare.site/) | why and how the solve starts from the camera, with figures to play with (Traditional Chinese) |
| [`how_it_works.md`](docs/how_it_works.md) | the ideas in one page: cells, rays and field, the three stages, the readers, the gaze |
| [`getting_started.md`](docs/getting_started.md) | building, running, the settings and the files a run writes |
| [`results.md`](docs/results.md) | the pictures, the error against path tracing, the times of the gaze |
| [`scenes.md`](docs/scenes.md) | what you can render, and your own glTF |
| [`architecture.md`](docs/architecture.md) | where each part is in the code |
| [`implementation.md`](docs/implementation.md) | what each stage computes and how it is checked |

[`docs/README.md`](docs/README.md) lists every document and says in which order to read them.

## Licence and citation

[CC BY-NC 4.0](LICENSE): share and adapt with attribution, for non-commercial purposes.

```bibtex
@misc{pluma,
  title  = {{Pluma}: Composable Blockwise Optical Operators for Unified Ray--Field Light Transport and Measurement},
  author = {Kohaku-Blueleaf},
  year   = {2026},
  url    = {https://github.com/KohakuBlueleaf/Pluma}
}
```
