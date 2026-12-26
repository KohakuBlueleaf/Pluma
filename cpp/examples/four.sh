#!/bin/sh
# Usage: sh cpp/examples/four.sh PATH/TO/read_scene NEW_OUTPUT_DIRECTORY
# Default precision: fp32. These small images illustrate the CLI, not a quality benchmark.
set -eu
renderer=${1:?provide the path to the read_scene launcher}
out=${2:?provide a new output directory}
mkdir "$out"

# Two solvers by two readers, on the defaults of each. Tags prevent the four runs from overwriting one another.
for solver in standard compressed; do
    for reader in rank flight; do
        "$renderer" two_lamps 480 270 out="$out" tag="${solver}_${reader}" solve="$solver" reader="$reader"
    done
done
