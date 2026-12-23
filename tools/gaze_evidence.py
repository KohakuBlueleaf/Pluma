#!/usr/bin/env python3
"""The evidence of the gaze that is looked at (docs/gaze.md 9, items 3 to 6): one command a piece, each writes one sheet
of pictures and one table.

    python3 tools/gaze_evidence.py pictures   the gaze, the full solve and the path tracer side by side
    python3 tools/gaze_evidence.py moved      an object, a lamp, the camera moved: each frame from the assets alone,
                                              beside the moved scene's own reference and a fresh process
    python3 tools/gaze_evidence.py worlds     one camera, the world 1, 2, 4, 8 times larger behind it
    python3 tools/gaze_evidence.py held       one scene, several shares of the demand held

    [--build cpp/out/build] [--out cpp/out/evidence] [--scenes cpp/out/scenes] [--size WxH] [--threads 12]
    [--set key=value ...] [--scene NAME ...] [--full NAME ...] [--reference NAME=FILE.npy ...] [--held H ...] [--again]

The program is built first: cmake --build cpp/out/build --target render_gaze. The scenes are those of
cpp/scenes/street.py (made first where a file is missing) or any name load_scene knows. A run whose log is complete is
not made again unless --again is given. The table is printed and written beside the sheet; in it the seconds of the gaze
stand apart from the read's, which are not the gaze's (docs/gaze.md 8), and both are of a machine that may have been
busy: the counts are what is compared. A run that failed is said to have failed, with its words.

Every run takes the counts of render_gaze's quality=normal; --set quality=fast or quality=fine takes another, and
--set held=... one count by hand. `held` gives that count itself, and the preset the other two.

A reference is a picture of the path tracer, brought to the size by a box filter. None is made here: without --reference
its place on the sheet says so and nothing is held against it (`held` is then compared with its last share).
`render_control SCENE 960 540 SAMPLES` makes one, cpp/out/NAME_control.npy. A block is 8 x 8 pixels, and the blocks that
hold a lamp are left out (--lamp, the light above which a pixel is one).

WHAT IT TAKES with --threads 40 on a machine shared with other work: the wall time and the memory of the
largest process (the default is 12 threads), measured with held=0.02 and lineprice=1e-3.
    moved      480x270   1.6 minutes, 2.1 GB
    held       480x270   45 seconds, 1.7 GB
    pictures   480x270   4.5 minutes, 5.5 GB
    worlds     96x54     1 minute, 7.2 GB
`worlds` shows the solve, which the pixels do not decide, so it is small and its read is made once. At 480x270 with the 16
repetitions of the others it takes 47 minutes, nearly all of them the read's, which visits every lamp of the world.
"""
import argparse
import os
import re
import subprocess
import sys

import numpy as np
from PIL import Image, ImageDraw

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STREET = ['hall', 'hall_object', 'hall_lamp', 'hall_camera', 'district', 'district_object', 'district_lamp',
          'district_camera', 'district_x2', 'district_x4', 'district_x8']
REPS = 'reps=16'   # repetitions of the read: with one, its own noise hides what a solve does
SIZE, WORLDS_SIZE = (480, 270), (96, 54)   # the worlds are compared by their solve, which the pixels do not decide
BLOCK = 8

# What is taken from a log: the name in the table and the words before and after the number.
COUNTS = [('cells in the solve', r'^cells: (\d+) in the solve'), ('of', r'^cells: \d+ in the solve of (\d+)'),
          ('cells met', r'^world: (\d+) cells met'), ('faces asked', r'^faces: (\d+) asked'),
          ('entries asked', r'^faces: .*?; (\d+) entries asked'),
          ('multiply-adds, demand', r'^demand: .*? (\d+) multiply-adds'),
          ('multiply-adds, light', r'^light: .*? (\d+) multiply-adds'),
          ('connections', r'^sources: .*? (\d+) connections'), ('assets made', r'; (\d+) assets made'),
          ('price in the end', r'^demand: .*?at the price (\S+) in the end'),
          ('held, of the demand', None), ('gaze, s', r'^seconds: .*?frame ([\d.]+)'),
          ('full, s', r'^seconds: frame ([\d.]+)$'),
          ('read, s', r'the picture read ([\d.]+)'), ('read: connections', r'^read: .*? (\d+) connections')]


class Run:
    """One view of a finished run: its counts and its pictures."""

    def __init__(self, log, base, failed=''):
        self.base, self.failed, self.counts = base, failed, {}
        for name, pattern in COUNTS:
            found = re.search(pattern, log, re.M) if pattern else None
            if found:
                self.counts[name] = found.group(1)
        held = re.search(r'held:? (\S+) of (\S+) beams', log)
        if held and float(held.group(2)) > 0:
            self.counts['held, of the demand'] = '%.2g' % (float(held.group(1)) / float(held.group(2)))

    def picture(self, what=''):
        path = self.base + what + '.npy'
        return np.load(path).astype(np.float64) if not self.failed and os.path.exists(path) else None


def scene_path(a, name):
    if name not in STREET:
        return name
    path = os.path.join(a.scenes, name + '.gltf')
    if not os.path.exists(path):
        subprocess.run([sys.executable, os.path.join(ROOT, 'cpp', 'scenes', 'street.py'), '--out', a.scenes, name],
                       check=True)
    return path


def render(a, tag, scene, *keys, then=()):
    """The views of one process: the scene, then each of `then`."""
    w, h = a.size
    log_path = os.path.join(a.out, '%s_%s.log' % (scene, tag))
    command = [os.path.join(a.build, 'render_gaze.fp32'), scene_path(a, scene), str(w), str(h), 'frames=1',
               'out=' + a.out, 'tag=' + tag, REPS, *keys, *a.set]
    command += ['then=' + scene_path(a, t) for t in then]
    line = '# ' + ' '.join(command[1:])
    log = open(log_path).read() if os.path.exists(log_path) and not a.again else ''
    if not (log.startswith(line + '\n') and log.count('\nwritten: ') == 1 + len(then)):
        print('run:', scene, tag, *then, flush=True)
        done = subprocess.run(command, capture_output=True, text=True, errors='replace',
                              env=dict(os.environ, OMP_NUM_THREADS=str(a.threads)))
        log = line + '\n' + done.stdout + done.stderr
        if done.returncode:
            log += '\nfailed with status %d: %s\n' % (done.returncode, (done.stderr.strip().splitlines() or [''])[-1])
        open(log_path, 'w').write(log)
    views = re.split(r'^view \d+: .*$', log, flags=re.M)
    runs = []
    for k in range(1 + len(then)):
        text = views[k] if k < len(views) else ''
        base = re.search(r'^written: (.*)\.npy$', text, re.M)
        failed = '' if base else (re.findall(r'^failed with status.*$', log, re.M) or ['not run'])[-1]
        runs.append(Run(text, base.group(1) if base else '', failed))
    return runs


def to_size(picture, size):
    w, h = size
    if picture.shape[:2] == (h, w):
        return picture
    k = picture.shape[1] // w
    if picture.shape[:2] != (h * k, w * k):
        sys.exit('gaze_evidence: a reference of %d x %d is no whole multiple of %d x %d' %
                 (picture.shape[1], picture.shape[0], w, h))
    return picture.reshape(h, k, w, k, 3).mean((1, 3))


def reference_of(a, name):
    return to_size(np.load(a.reference[name]).astype(np.float64), a.size) if name in a.reference else None


def blocks(picture):
    h, w = (n // BLOCK * BLOCK for n in picture.shape[:2])
    return picture[:h, :w].reshape(h // BLOCK, BLOCK, w // BLOCK, BLOCK, 3).mean((1, 3))


def against(picture, truth, lamp):
    """The mean over the truth's, and the root mean square of the blocks' differences over its mean, lamps left out."""
    if picture is None or truth is None:
        return None
    h, w = (n // BLOCK * BLOCK for n in truth.shape[:2])
    lit = (truth[:h, :w].max(2) > lamp).reshape(h // BLOCK, BLOCK, w // BLOCK, BLOCK).any((1, 3))
    a, b = blocks(picture)[~lit], blocks(truth)[~lit]
    if not len(b) or not b.mean() > 0:
        return None
    return a.mean() / b.mean(), np.sqrt(((a - b) ** 2).mean()) / b.mean()


def shown(picture, exposure):
    return Image.fromarray((255 * np.clip(picture * exposure, 0, 1) ** (1 / 2.2)).astype(np.uint8))


def difference(picture, truth, span=.3):
    """By blocks, over the truth's mean: blue darker, red brighter, white equal, full colour at `span`."""
    d = np.clip((blocks(picture) - blocks(truth)).mean(2) / truth.mean() / span, -1, 1)
    rgb = np.stack([1 + np.minimum(d, 0), 1 - np.abs(d), 1 - np.maximum(d, 0)], 2)
    return Image.fromarray((255 * rgb).astype(np.uint8)).resize((d.shape[1] * BLOCK, d.shape[0] * BLOCK), 0)


def write_sheet(path, rows, size, times=1):
    """`rows` of (label, image or None or the words that stand in its place); each pixel `times` as wide and high."""
    w, h = (n * times for n in size)
    bar = 16
    sheet = Image.new('RGB', (w * max(map(len, rows)), (h + bar) * len(rows)), 'white')
    draw = ImageDraw.Draw(sheet)
    for j, row in enumerate(rows):
        for i, (label, image) in enumerate(row):
            draw.text((i * w + 4, j * (h + bar) + 2), label, fill='black')
            if isinstance(image, Image.Image):
                image = image.resize((image.width * times, image.height * times), 0)
                sheet.paste(image, (i * w, j * (h + bar) + bar))
            else:
                draw.text((i * w + 8, j * (h + bar) + bar + 8), str(image or 'none'), fill='grey')
    sheet.save(path)
    print('sheet:', path)


def write_table(path, head, rows, note=''):
    text = '| ' + ' | '.join(head) + ' |\n|' + '---|' * len(head) + '\n'
    text += ''.join('| ' + ' | '.join(str(c) for c in row) + ' |\n' for row in rows)
    text += '\n' + note + '\n' if note else ''
    open(path, 'w').write(text)
    print(text + 'table: ' + path)


def number(pair, digits='%.4f'):
    return tuple(digits % v for v in pair) if pair else ('-', '-')


def exposure_of(picture):
    return .5 / max(float(np.median(picture.mean(2))) * 3, 1e-9)


def counts_table(path, columns):
    """A row a count, a column a run."""
    names = [n for n in (*(n for n, _ in COUNTS), 'mean / path tracer', 'rms of the blocks')
             if any(n in run.counts for _, run in columns)]
    rows = [[n] + [run.counts.get(n, run.failed or '-') for _, run in columns] for n in names]
    write_table(path, [''] + [label for label, _ in columns], rows)


def pictures(a):
    rows, table = [], []
    for scene in a.scene or ['hall', 'district', 'workshop']:
        truth = reference_of(a, scene)
        solves = [('gaze', render(a, 'gaze', scene, 'by=gaze')[0])]
        if scene in (a.full or ['hall', 'workshop']):
            solves.append(('full solve', render(a, 'full', scene, 'by=full')[0]))
        first = truth if truth is not None else solves[0][1].picture()
        exposure = exposure_of(first) if first is not None else 1
        row, below = [], []
        for label, run in solves:
            p = run.picture()
            row.append((scene + ': ' + label, shown(p, exposure) if p is not None else run.failed))
            below.append(('difference by blocks', difference(p, truth) if p is not None and truth is not None else None))
            ratio, error = number(against(p, truth, a.lamp))
            c = run.counts
            table.append([scene, label, ratio, error, c.get('cells in the solve', 'all'), c.get('entries asked', 'all'),
                          c.get('gaze, s') or c.get('full, s') or run.failed, c.get('read, s', '-')])
        unknown = solves[0][1].picture('_unknown')
        row.append((scene + ': path tracer', shown(truth, exposure) if truth is not None else 'no reference given'))
        below.append(('the gaze: weight unknown', shown(unknown, 1) if unknown is not None else None))
        rows += [row, below]
    write_sheet(os.path.join(a.out, 'pictures.png'), rows, a.size)
    write_table(os.path.join(a.out, 'pictures.md'),
                ['scene', 'solve', 'mean / path tracer', 'rms of the blocks', 'cells', 'entries asked', 'solve, s',
                 'read, s'], table)


def moved(a):
    scene = (a.scene or ['hall'])[0]
    names = [scene, scene + '_object', scene + '_lamp', scene + '_camera']
    labels = ['as it is', 'an object moved', 'a lamp moved', 'the camera moved']
    chain = render(a, 'moved', scene, then=names[1:])
    alone = [render(a, 'fresh', n)[0] for n in names]
    again = render(a, 'again', names[1])[0]
    truths = [reference_of(a, n) for n in names]
    known = next((t for t in truths if t is not None), chain[0].picture())
    exposure = exposure_of(known) if known is not None else 1
    top, middle, below, said = [], [], [], []

    def apart(label, p, q):
        if p is None or q is None:
            return label + ': not compared'
        d = np.abs(p - q) / q.mean()
        return '%s: %d of %d values; of the mean, half of them by less than %.0e, the largest %.0e, blocks by %.0e' % (
            label, (d > 0).sum(), d.size, np.median(d), d.max(),
            np.sqrt(((blocks(p) - blocks(q)) ** 2).mean()) / q.mean())
    for label, run, fresh, truth in zip(labels, chain, alone, truths):
        p = run.picture()
        top.append((label + ': the gaze from nothing', shown(p, exposure) if p is not None else run.failed))
        middle.append(('path tracer', shown(truth, exposure) if truth is not None else 'no reference given'))
        both = p is not None and truth is not None
        below.append(('difference by blocks', difference(p, truth) if both else None))
        run.counts['mean / path tracer'], run.counts['rms of the blocks'] = number(against(p, truth, a.lamp))
        said.append(apart(label, p, fresh.picture()))
    write_sheet(os.path.join(a.out, 'moved.png'), [top, middle, below], a.size)
    counts_table(os.path.join(a.out, 'moved.md'), list(zip(labels, chain)))
    print('what differs from a fresh process:\n  ' + '\n  '.join(said))
    print('and between two fresh processes (threads decide the order of sums and which of equal cells makes the '
          'asset, docs/gaze.md 1):\n  ' +
          apart(labels[1], again.picture(), alone[1].picture()))


def worlds(a):
    names = a.scene or ['district', 'district_x2', 'district_x4', 'district_x8']
    runs = [(n, render(a, 'world', n, 'reps=1', 'frames=2')[0]) for n in names]
    first = runs[0][1].picture()
    exposure = exposure_of(first) if first is not None else 1
    row, below = [], []
    for name, run in runs:
        p = run.picture()
        row.append((name, shown(p, exposure) if p is not None else run.failed))
        below.append(('difference from ' + names[0],
                      difference(p, first) if p is not None and first is not None else None))
    write_sheet(os.path.join(a.out, 'worlds.png'), [row, below], a.size, 3)
    columns = ['of', 'cells in the solve', 'entries asked', 'price in the end', 'cells met', 'gaze, s', 'read, s']
    write_table(os.path.join(a.out, 'worlds.md'),
                ['world', 'its cells', 'cells in the solve', 'entries asked', 'price in the end', 'cells met',
                 'the second frame, s', 'the read, s'],
                [[name] + [run.counts.get(c, run.failed or '-') for c in columns] for name, run in runs],
                'The second frame starts from the assets alone. The read still visits every lamp of the world.\n'
                'What may be held is a share, so a larger world can halve the price once more and ask more: where the '
                'prices differ,\ncompare at one price (--set price=0.01953125 held=1).')


def held(a):
    scene = (a.scene or ['hall'])[0]
    truth = reference_of(a, scene)
    runs = [('held=' + h, render(a, 'held' + h, scene, 'held=' + h)[0]) for h in a.held]
    base = truth if truth is not None else runs[-1][1].picture()
    exposure = exposure_of(base) if base is not None else 1
    row, below, unknown = [], [], []
    for label, run in runs:
        p, u = run.picture(), run.picture('_unknown')
        row.append((label, shown(p, exposure) if p is not None else run.failed))
        below.append(('difference by blocks', difference(p, base) if p is not None and base is not None else None))
        unknown.append(('weight unknown', shown(u, 1) if u is not None else None))
        pair = number(against(p, base, a.lamp))
        run.pair = pair
    write_sheet(os.path.join(a.out, 'held.png'), [row, below, unknown], a.size)
    counts_table(os.path.join(a.out, 'held.md'), runs)
    print('against the %s: ' % ('path tracer' if truth is not None else 'last of them') +
          '; '.join('%s mean %s, rms of the blocks %s' % (label, *run.pair) for label, run in runs))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('what', choices=['pictures', 'moved', 'worlds', 'held'])
    ap.add_argument('--build', default=os.path.join(ROOT, 'cpp', 'out', 'build'))
    ap.add_argument('--out', default=os.path.join(ROOT, 'cpp', 'out', 'evidence'))
    ap.add_argument('--scenes', default=os.path.join(ROOT, 'cpp', 'out', 'scenes'))
    ap.add_argument('--size', type=lambda s: tuple(int(n) for n in s.split('x')), help='480x270; worlds 96x54')
    ap.add_argument('--threads', type=int, default=12)
    ap.add_argument('--set', nargs='*', default=[], metavar='KEY=VALUE', help='keys handed to every run')
    ap.add_argument('--scene', nargs='*', help='the scenes in the place of the usual ones')
    ap.add_argument('--full', nargs='*', help='pictures: the scenes the full solve is made of (hall, workshop)')
    ap.add_argument('--reference', nargs='*', default=[], metavar='NAME=FILE.npy')
    ap.add_argument('--held', nargs='*', default=['0.3', '0.1', '0.03', '0.01'])
    ap.add_argument('--lamp', type=float, default=1.0)
    ap.add_argument('--again', action='store_true', help='make every run anew')
    a = ap.parse_args()
    a.size = a.size or (WORLDS_SIZE if a.what == 'worlds' else SIZE)
    a.reference = dict(r.split('=', 1) for r in a.reference)
    a.out, a.scenes, a.build = map(os.path.abspath, (a.out, a.scenes, a.build))
    os.makedirs(a.out, exist_ok=True)
    {'pictures': pictures, 'moved': moved, 'worlds': worlds, 'held': held}[a.what](a)


if __name__ == '__main__':
    main()
