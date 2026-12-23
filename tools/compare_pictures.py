#!/usr/bin/env python3
"""Two or three pictures held against each other: a sheet to look at, and the numbers by blocks.

    python3 tools/compare_pictures.py PICTURE.npy [PICTURE.npy] REFERENCE.npy [--names a,b,ref] [--sheet OUT.png]
                                      [--range 0.2] [--exposure E] [--halves FIRST.npy SECOND.npy | --batches FOLDER]
                                      [--crops 3]

The last picture is the one the others are held against. All are linear, height x width x 3; a larger one is brought to
the smallest size by a box filter where the sizes are whole multiples, and refused otherwise.

THE SHEET, every column a picture, all at one exposure:
    row 1    the pictures;
    row 2    (picture - reference) / the reference's local level, pixel by pixel: blue darker, red brighter, grey equal,
             full colour at --range; under the reference its own error by halves in the same colours, so that what is
             noise is seen beside what is not;
    row 3    the same by blocks of 8 x 8, the worst block framed;
    then     the places of the worst blocks, enlarged, of every picture and its difference.
The local level is the reference's mean over the 3 x 3 blocks about the pixel, and at least a twentieth of its mean.

THE NUMBERS, for the whole picture and for 24 large blocks (6 across, 4 down):
    ratio    mean(picture) / mean(reference)
    error    the mean of |picture - reference| over the blocks of 8 x 8, as a share of the mean of the reference there
    noise    the reference's own error in the same measure, |first half - second half| / 2: an error at its size is not
             the picture's
    step     PATTERNS. The relative difference is averaged over 4 pixels on each side of an upright or level line 16
             pixels long; the step is the difference of the two sides. Noise averages out and an edge between two entries
             or two bands does not. Its root mean square is taken where the reference is itself smooth.
    detail   SHADOWS. The light at 4 x 4 less its mean over 36 x 36, of the picture against that of the reference: the
             slope (1: as deep as they should be, below 1: washed out or missing) and the correlation (1: in place).
The reference's halves are the two pictures of --halves, or are made of the batches in the folder --batches
(BASE_s<first>.npy with BASE_s<first>_samples.txt, BASE the reference's name); with neither, or with fewer than two
batches, its REF_error.npy is taken, and it is said which.
"""
import argparse
import glob
import os
import re

import numpy as np
from PIL import Image, ImageDraw, ImageFont

import pictures as P

BLOCK = 8
ACROSS, DOWN = 6, 4
GREY, BLUE, RED = np.array([0xef] * 3, float), np.array([0x1c, 0x5c, 0xab], float), np.array([0xb8, 0x25, 0x2b], float)
INK, PAPER = (0x20, 0x20, 0x20), (0xff, 0xff, 0xff)


def fit(a, w, h, name):
    if a.shape[1] % w or a.shape[0] % h or a.shape[1] // w != a.shape[0] // h:
        raise SystemExit('%s is %d x %d: not a whole multiple of %d x %d' % (name, a.shape[1], a.shape[0], w, h))
    return P.block_mean(a, a.shape[1] // w)


def halves_of(path, given, folder):
    """(first, second, what they are) or (None, None, why not)."""
    if given:
        return P.load(given[0]), P.load(given[1]), 'the two pictures given'
    if not folder:
        return None, None, 'no halves and no batches given'
    base = os.path.basename(path)[:-4]
    found = []
    for f in glob.glob(os.path.join(folder, base + '_s*.npy')):
        m = re.fullmatch(re.escape(base) + r'_s(\d+)\.npy', os.path.basename(f))
        count = f[:-4] + '_samples.txt'
        if m and os.path.exists(count):
            found.append((int(m.group(1)), float(open(count).read().split()[0]), f))
    if len(found) < 2:
        return None, None, 'fewer than two batches in the folder given'
    found.sort()
    sums, weights = [0.0, 0.0], [0.0, 0.0]
    for _, n, f in found:
        k = int(weights[1] < weights[0])
        sums[k] = sums[k] + n * P.load(f)
        weights[k] += n
    return (sums[0] / weights[0], sums[1] / weights[1],
            '%d batches, %g and %g samples' % (len(found), weights[0], weights[1]))


def box(a, r):
    """The mean over (2 r + 1)^2 places, those outside left out."""
    pad = np.pad(np.cumsum(np.cumsum(a, axis=0), axis=1), ((1, 0), (1, 0)))
    h, w = a.shape
    y0, y1 = np.maximum(np.arange(h) - r, 0), np.minimum(np.arange(h) + r + 1, h)
    x0, x1 = np.maximum(np.arange(w) - r, 0), np.minimum(np.arange(w) + r + 1, w)
    total = pad[y1][:, x1] - pad[y0][:, x1] - pad[y1][:, x0] + pad[y0][:, x0]
    return total / np.outer(y1 - y0, x1 - x0)


def steps(g):
    """The steps of a field across upright and across level lines (4 pixels a side, 16 along), as one array of two."""
    out = []
    for a in (g, g.T):
        side = np.apply_along_axis(np.convolve, 1, a, np.r_[np.ones(4), -np.ones(4)] / 4.0, 'same')
        out.append(np.apply_along_axis(np.convolve, 0, side, np.ones(16) / 16.0, 'same'))
    return np.stack([out[0], out[1].T])


def detail(a):
    small = P.block_mean(a[:, :, None], 4)[:, :, 0]
    return small - box(small, 4)


class Held:
    """A picture against the reference, by luminance (the mean of the three channels)."""

    def __init__(self, a, ref, level):
        self.a, self.ref = a.mean(axis=2), ref.mean(axis=2)
        self.relative = (self.a - self.ref) / level
        self.blocks = P.block_mean((self.a - self.ref)[:, :, None], BLOCK)[:, :, 0]
        self.block_ref = P.block_mean(self.ref[:, :, None], BLOCK)[:, :, 0]
        self.block_level = P.block_mean(level[:, :, None], BLOCK)[:, :, 0]
        self.steps = steps(self.relative)
        edges = np.abs(steps(self.ref / level))
        self.smooth = edges < 0.05
        self.detail, self.detail_ref = detail(self.a), detail(self.ref)

    def error(self, part=(slice(None), slice(None))):
        return np.abs(self.blocks[part]).mean() / max(self.block_ref[part].mean(), 1e-300)

    def ratio(self, part=(slice(None), slice(None))):
        return self.a[part].mean() / max(self.ref[part].mean(), 1e-300)

    def step(self, part=(slice(None), slice(None))):
        s = self.steps[(slice(None),) + part][self.smooth[(slice(None),) + part]]
        return np.sqrt((s * s).mean()) if s.size else float('nan')

    def shadows(self, part=(slice(None), slice(None))):
        x, y = self.detail_ref[part].ravel(), self.detail[part].ravel()
        xx, xy, yy = (x * x).sum(), (x * y).sum(), (y * y).sum()
        return (xy / xx if xx > 0 else float('nan')), (xy / np.sqrt(xx * yy) if xx > 0 and yy > 0 else float('nan'))

    def worst(self, count):
        """The worst blocks by relative difference, no two within 6 blocks of each other: (row, column, value)."""
        r = self.blocks / self.block_level
        left, out = np.abs(r).copy(), []
        for _ in range(count):
            j, i = np.unravel_index(np.argmax(left), left.shape)
            if left[j, i] <= 0:
                break
            out.append((j, i, r[j, i]))
            left[max(0, j - 6):j + 7, max(0, i - 6):i + 7] = 0
        return out


def shown(a, exposure):
    return (255.0 * np.clip(a * exposure, 0.0, 1.0) ** (1.0 / 2.2) + 0.5).astype(np.uint8)


def coloured(r, full):
    t = np.clip(np.nan_to_num(r) / full, -1.0, 1.0)[:, :, None]
    return (GREY + np.abs(t) * (np.where(t < 0, BLUE, RED) - GREY) + 0.5).astype(np.uint8)


def font(size):
    try:
        return ImageFont.truetype('DejaVuSans.ttf', size)
    except OSError:
        return ImageFont.load_default()


def sheet(out, names, pics, helds, noise, exposure, full, crops):
    h, w = pics[0].shape[:2]
    gap, bar, columns = 8, 22, len(pics)
    up = lambda a: np.repeat(np.repeat(a, BLOCK, axis=0), BLOCK, axis=1)
    half = 32
    places = []
    for k, held in enumerate(helds):
        places += [(k,) + p for p in held.worst(crops)]
    zoom = max(1, (w - gap) // (2 * (2 * half)))
    crop_h = 2 * half * zoom
    total = 3 * (h + bar) + len(places) * (crop_h + bar) + bar
    img = Image.new('RGB', (columns * (w + gap) - gap, total), PAPER)
    draw, face = ImageDraw.Draw(img), font(13)

    def put(a, c, y, text, dx=0):
        draw.text((c * (w + gap) + dx + 2, y + 3), text, fill=INK, font=face)
        img.paste(Image.fromarray(a), (c * (w + gap) + dx, y + bar))

    y = 0
    for c in range(columns):
        put(shown(pics[c], exposure), c, y, '%s   (exposure %.3g, gamma 2.2)' % (names[c], exposure))
    y += h + bar
    fields = [(held.relative, held.blocks / held.block_level) for held in helds] + [noise]
    for c, f in enumerate(fields):
        if f is not None:
            what = 'less the reference' if c < len(helds) else 'own error by halves'
            put(coloured(f[0], full), c, y, '%s: %s, by pixel' % (names[c], what))
            put(coloured(up(f[1]), full), c, y + h + bar, 'the same by blocks of %d x %d' % (BLOCK, BLOCK))
            if c < len(helds) and helds[c].worst(1):
                j, i, _ = helds[c].worst(1)[0]
                x0, y0 = c * (w + gap) + i * BLOCK, y + h + 2 * bar + j * BLOCK
                draw.rectangle((x0 - 2, y0 - 2, x0 + BLOCK + 1, y0 + BLOCK + 1), outline=INK, width=2)
    y += 2 * (h + bar)
    for k, j, i, value in places:
        cy = min(max(j * BLOCK + BLOCK // 2, half), h - half)
        cx = min(max(i * BLOCK + BLOCK // 2, half), w - half)
        part = (slice(cy - half, cy + half), slice(cx - half, cx + half))
        big = lambda a: np.repeat(np.repeat(a, zoom, axis=0), zoom, axis=1)
        for c in range(columns):
            text = '%s at (%d, %d)' % (names[c], i * BLOCK, j * BLOCK)
            text += '; worst of %s, %+.0f %%' % (names[k], 100 * value) if c == 0 else ''
            put(big(shown(pics[c][part], exposure)), c, y, text)
            if c < len(fields) and fields[c] is not None:
                put(big(coloured(fields[c][0][part], full)), c, y, '', dx=2 * half * zoom + gap)
        y += crop_h + bar
    draw.text((2, y + 3), 'differences: blue darker, red brighter, grey equal; full colour at %g %%' % (100 * full), fill=INK, font=face)
    img.save(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pictures', nargs='+')
    ap.add_argument('--names', default='')
    ap.add_argument('--sheet', default='')
    ap.add_argument('--range', type=float, default=0.2)
    ap.add_argument('--exposure', type=float, default=0.0)
    ap.add_argument('--halves', nargs=2, default=None)
    ap.add_argument('--batches', default=None, help='a folder with the batches of the reference')
    ap.add_argument('--crops', type=int, default=3)
    a = ap.parse_args()
    if len(a.pictures) not in (2, 3):
        raise SystemExit('two or three pictures, the reference last')
    names = a.names.split(',') if a.names else [os.path.basename(p)[:-4] for p in a.pictures]
    if len(names) != len(a.pictures):
        raise SystemExit('--names gives %d names for %d pictures' % (len(names), len(a.pictures)))
    pics = [P.load(p) for p in a.pictures]
    w, h = min(p.shape[1] for p in pics), min(p.shape[0] for p in pics)
    w, h = w - w % BLOCK, h - h % BLOCK
    sizes = ['%d x %d' % (p.shape[1], p.shape[0]) for p in pics]
    small = min(p.shape[1] for p in pics), min(p.shape[0] for p in pics)
    pics = [fit(p, small[0], small[1], n)[:h, :w] for p, n in zip(pics, names)]
    for n, p, s in zip(names, pics, sizes):
        bad = int((~np.isfinite(p)).any(axis=2).sum())
        print('%-20s %s, mean %.6g, largest %.4g%s' % (n, s, np.nanmean(p), np.nanmax(p), ', NOT FINITE at %d pixels (taken as 0)' % bad if bad else ''))
    pics = [np.where(np.isfinite(p), p, 0.0) for p in pics]
    ref = pics[-1]
    first, second, what = halves_of(a.pictures[-1], a.halves, a.batches)
    lum = ref.mean(axis=2)
    level = np.maximum(box(lum, BLOCK + BLOCK // 2), 0.05 * lum.mean())
    helds = [Held(p, ref, level) for p in pics[:-1]]
    noise = noise_error = None
    if first is not None:
        off = 0.5 * (fit(first, small[0], small[1], 'half') - fit(second, small[0], small[1], 'half'))[:h, :w].mean(axis=2)
        own = Held((lum + off)[:, :, None], lum[:, :, None], level)
        noise = (own.relative, own.blocks / own.block_level)
        noise_error = own.error
        print('the reference\'s own error by halves: %s; step %.4f' % (what, own.step()))
    else:
        f = a.pictures[-1][:-4] + '_error.npy'
        if os.path.exists(f):
            e = P.load(f)
            k = e.shape[1] // small[0]
            var = P.block_mean(np.mean(e, axis=2)[:, :, None] ** 2, k)[:h, :w] / (k * k)
            se = np.sqrt(P.block_mean(var, BLOCK)[:, :, 0]) / BLOCK
            noise_error = lambda part=(slice(None), slice(None)): (np.sqrt(2.0 / np.pi) * se[part].mean() /
                                                                   max(P.block_mean(lum[:, :, None], BLOCK)[:, :, 0][part].mean(), 1e-300))
            what += '; taken from its standard error by pixel'
        print('the reference\'s own error: %s' % what)
    exposure = a.exposure if a.exposure > 0 else 0.9 / max(np.percentile(ref, 98), 1e-300)
    pct = lambda x: '%7.2f %%' % (100 * x)
    print('\n%-20s %9s %9s %9s %9s %7s %6s   by channel' % ('whole picture', 'ratio', 'error', 'noise', 'step', 'detail', 'corr'))
    for n, p, held in zip(names, pics, helds):
        slope, corr = held.shadows()
        channels = ' '.join('%.4f' % (p[:, :, c].mean() / max(ref[:, :, c].mean(), 1e-300)) for c in range(3))
        print('%-20s %9.4f %9s %9s %9.4f %7.3f %6.3f   %s' % (n, held.ratio(), pct(held.error()), pct(noise_error()) if noise_error else '-', held.step(), slope, corr, channels))
        for j, i, value in held.worst(a.crops):
            print('    worst block at pixel (%d, %d): %+.1f %%, %.4g for %.4g' % (i * BLOCK, j * BLOCK, 100 * value, held.block_ref[j, i] + held.blocks[j, i], held.block_ref[j, i]))
        big = np.where(held.smooth, np.abs(held.steps), 0.0)
        axis, y, x = np.unravel_index(np.argmax(big), big.shape)
        print('    largest step where the reference is smooth: %+.1f %% across the %s line at pixel (%d, %d)' % (100 * held.steps[axis, y, x], 'upright' if axis == 0 else 'level', x, y))
    print('\n24 large blocks: column, row; the pixel of the corner; the mean of the reference; noise; then for each picture ratio, error, step, detail, corr, worst 8 x 8 (its pixel)')
    rows, columns = h // BLOCK, w // BLOCK
    for b in range(DOWN):
        for c in range(ACROSS):
            part = (slice(b * rows // DOWN, (b + 1) * rows // DOWN), slice(c * columns // ACROSS, (c + 1) * columns // ACROSS))
            pixels = tuple(slice(s.start * BLOCK, s.stop * BLOCK) for s in part)
            quads = tuple(slice(s.start * BLOCK // 4, s.stop * BLOCK // 4) for s in part)
            line = '%d,%d (%4d,%4d) %9.4g %9s' % (c, b, pixels[1].start, pixels[0].start, lum[pixels].mean(), pct(noise_error(part)) if noise_error else '-')
            for held in helds:
                r = (held.blocks / held.block_level)[part]
                j, i = np.unravel_index(np.argmax(np.abs(r)), r.shape)
                slope, corr = held.shadows(quads)
                line += ' | %6.3f %9s %7.4f %6.2f %5.2f %+6.0f %% (%d,%d)' % (held.ratio(pixels), pct(held.error(part)), held.step(pixels), slope, corr, 100 * r[j, i], (part[1].start + i) * BLOCK, (part[0].start + j) * BLOCK)
            print(line)
    if a.sheet:
        sheet(a.sheet, names, pics, helds, noise, exposure, a.range, a.crops)
        print('\nwrote %s' % a.sheet)


if __name__ == '__main__':
    main()
