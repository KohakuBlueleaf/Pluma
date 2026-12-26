#!/usr/bin/env python3
"""What lasts of the difference between two ways to make one picture (docs/gaze.md 9).

    python3 tools/lasting.py A1.npy A2.npy ... --against B1.npy B2.npy ... [--reference REF.npy] [--most 6]

Each way is given by several pictures of one view: one a stream, or the frames of a film that hardly moves. All are linear, height x
width x 3. Every picture is averaged over blocks of 10 x 10 pixels and taken to levels of 255 (white is the 99th percentile
of the first way's mean, gamma 2.2); the two ways' means over their pictures are then held against each other.

THE NUMBERS
    rms       of the difference, all blocks; beside it what the scatter of the pictures alone would leave
    over 2, 5 the blocks that differ by more levels than that and by more than four standard errors
    most      the largest of the sure ones: the place in pixels, the levels, the second way's light over the first's, and of both
              over the reference's where one is given
One picture a way tells a fault from a draw badly, and the mean of a whole picture does not show a dark patch at all.
"""
import argparse

import numpy as np

SIDE, SURE = 10, 4


def blocks(path):
    x = np.nan_to_num(np.load(path).astype(np.float64))
    h, w = x.shape[0] // SIDE, x.shape[1] // SIDE
    return x[:h * SIDE, :w * SIDE].reshape(h, SIDE, w, SIDE, 3).mean((1, 3))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('first', nargs='+')
    ap.add_argument('--against', nargs='+', required=True)
    ap.add_argument('--reference')
    ap.add_argument('--most', type=int, default=6)
    a = ap.parse_args()
    if min(len(a.first), len(a.against)) < 2:
        ap.error('two pictures a way at the least: their scatter is the measure')
    one, two = (np.stack([blocks(p) for p in paths]) for paths in (a.first, a.against))
    white = np.percentile(one.mean(0), 99)
    level_one, level_two = (255 * np.clip(x / white, 0, 1) ** (1 / 2.2) for x in (one, two))
    level_one, level_two = level_one.mean(-1), level_two.mean(-1)
    apart = level_two.mean(0) - level_one.mean(0)
    error = np.sqrt(level_one.var(0, ddof=1) / len(one) + level_two.var(0, ddof=1) / len(two))
    sure = np.abs(apart) > SURE * error
    over = [int((sure & (np.abs(apart) > n)).sum()) for n in (2, 5)]
    print('rms %.2f levels, the scatter alone %.2f; of %d blocks %d surely over 2 levels, %d over 5' %
          (np.sqrt((apart ** 2).mean()), np.sqrt((error ** 2).mean()), apart.size, *over))
    truth = blocks(a.reference).mean(-1) if a.reference else None
    light = [x.mean(0).mean(-1) for x in (one, two)]
    for i in np.argsort(-(np.abs(apart) * sure).ravel())[:min(a.most, int(sure.sum()))]:
        y, x = np.unravel_index(i, apart.shape)
        said = '  (%d, %d): %+.1f +- %.1f levels, light x %.2f' % (x * SIDE, y * SIDE, apart[y, x], error[y, x],
                                                                  light[1][y, x] / max(light[0][y, x], 1e-30))
        if truth is not None:
            said += '; over the reference %.2f and %.2f' % tuple(p[y, x] / max(truth[y, x], 1e-30) for p in light)
        print(said)


if __name__ == '__main__':
    main()
