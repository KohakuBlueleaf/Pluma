#!/usr/bin/env python3
"""The gaze against its truths, all of them, by one command: runs the property programs of
cpp/apps/backend/gaze/properties/ and prints the tables (docs/gaze.md 9).

    python3 tools/gaze_table.py [--build cpp/out/build] [--logs cpp/out/gaze_table] [--threads 12] [--look 8]
                                [--parts truths,unasked,noise,furnace,prices,budget,grown,fresh,late,sky,turned,repeat,processes] [--set key=value ...]
                                [--noisy opening,lamp,lamp_reflects,mirror,speck] [--streams 8] [--print]

The programs are built first, with -DBOLT_RESEARCH_FP64=ON. Every run's output is kept in --logs, one file a run, and
--print makes the tables again from those files without running anything. --look may be a list: the gaze's column is then
made once for each. --set hands a further key to every run of the gaze (any count of ../solve_keys.hpp).

The numbers are the mean light of a face over the closed form's, less 1, the largest over the case's faces; in brackets
the worst single piece. Those above --mark (0.01) are in bold. A run that failed is said to have failed, with its words.
"""
import argparse
import os
import re
import resource
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASES = {'facing': '1.25 and .5', 'furnace': 'e / (1 - rho)', 'furnace_box': 'e / (1 - rho)',
         'furnace_all': 'e / (1 - rho)', 'opening': 'rho L share', 'opening+neighbour': 'rho L share',
         'mirror': 'image of the lamp', 'glass': 'followed by hand', 'spot': 'I cos / r^2', 'lamp': 'rho L share',
         'lamp_reflects': 'rho L share', 'chain_contact': 'hand sums', 'chain_rooms': 'hand sums',
         'chain_even': '1 on every side', 'chain_slow': 'hand sums', 'window_late': 'hand sums', 'screen_late': 'hand sums', 'screen_open': 'hand sums', 'screen_thin': 'hand sums', 'screen_sky': 'hand sums', 'spot_late': 'hand sums', 'own_late': 'hand sums', 'own_screen': 'hand sums', 'far_lamp': 'rho L share', 'mirror_in_cell': 'hand sum', 'speck': 'rho L share', 'bright_beside': 'hand sums'}
# The screens let few lines through, and their cell's table is made once by so many lines a side and kept with it: what
# 2 x 2 leave (12 % of the light behind a screen one line in twenty gets through) no stream averages out.
FINE = {c: ['lp=8', 'ld=8'] for c in ('screen_late', 'screen_open', 'screen_thin', 'screen_sky', 'own_screen')}
FURNACES = ['facing', 'chain_rooms', 'furnace_all', 'mirror_in_cell']
PRICES = 'price=0.7,7,21,45,90,300'
# The cases of the budget: enough faces, one behind the other, that what is held can be more than nothing.
BUDGET = [('furnace_all', []), ('lamp_reflects', []), ('chain_even', ['rooms=10', 'n=2', 'K=2']),
          ('chain_contact', ['rooms=5', 'n=2', 'K=2']), ('chain_contact', ['rooms=10', 'n=2', 'K=2'])]
SMALL = ['solve=gaze', 'n=4', 'K=2', 'beam=4', 'price=1e-3']
REPEAT = [('furnace_all', []), ('mirror', []), ('spot', []), ('chain_rooms', [])]
MOVES = {'ball': ['furnace_all', 'move=glass ball', 'shift=.05,.1,.05'],
         'lamp': ['mirror', 'move=lamp', 'shift=-.05,0,.1'], 'camera': ['furnace_all', 'move=camera', 'shift=-.2,0,-.1']}


class Runs:
    def __init__(self, a):
        self.a, self.broken = a, []

    def __call__(self, log, program, *keys):
        """The text of a run: made now, or read again with --print."""
        path = os.path.join(self.a.logs, log + '.log')
        if not self.a.print:
            env = dict(os.environ, OMP_NUM_THREADS=str(self.a.threads))
            limit = self.a.memory * 10 ** 9
            with open(path, 'w') as f:
                subprocess.run(['nice', '-n', '5', os.path.join(self.a.build, program), *keys], stdout=f,
                               stderr=subprocess.STDOUT, env=env,
                               preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (limit, limit)))
            print('ran %s' % log, file=sys.stderr)
        text = open(path).read() if os.path.exists(path) else 'failed: not run'
        for line in text.splitlines():
            if re.search(r'(refused|failed): ', line):
                self.broken.append('%s: %s' % (log, line[:300]))
        return text


def table(head, rows):
    print('\n| ' + ' | '.join(head) + ' |\n|' + '---|' * len(head))
    for r in rows:
        print('| ' + ' | '.join(r) + ' |')


def short(x):
    return '%.1f %%' % (100 * x) if abs(x) >= 0.01 else '%.1g' % x


def against_truth(text, mark):
    m = re.search(r'truth - 1: (\S+) to (\S+) \| pieces rms \S+ worst (\S+) on|'
                  r'truth - 1: (\S+) to (\S+) \| pieces rms (?:\S+) *worst (\S+)', text.replace(',', ''))
    if not m:
        return 'not in the solve' if re.search(r'not in the solve$', text, re.M) else 'no answer'
    low, high, worst = [float(g) for g in m.groups() if g is not None]
    mean = max((low, high), key=abs)
    out = '%s (%s)' % (short(mean), short(worst))
    black = re.search(r'that is in it (\d+) \((\d+) pieces', text)
    if black and int(black.group(1)):
        return '**%s, %s pixels on %s pieces without light**' % (out, black.group(1), black.group(2))
    return '**%s**' % out if abs(mean) > mark else out


def truths(run, a, extra):
    looks = a.look.split(',')
    rows = []
    for c, truth in CASES.items():
        row = [c, truth]
        for l in looks:
            row.append(against_truth(run('truth_%s_look%s' % (c, l), 'gaze_truths', c, 'solve=gaze', 'n=4', 'K=4', 'samples=0',
                                         'price=0', 'look=' + l, 'width=480', 'height=320', *FINE.get(c, []), *extra), a.mark))
        row.append(against_truth(run('full_%s' % c, 'gaze_truths', c, 'n=4', 'K=4', 'samples=0', *FINE.get(c, [])), a.mark))
        rows.append(row)
    print('\n## The truths at price 0 (n 4, K 4)\n\nThe full solve is by its entries alone (event_share 0 and every share in '
          'the field). The tables of the screens\' cells are made by 8 x 8 lines, all others by 2 x 2.')
    table(['case', 'truth'] + ['gaze, look ' + l for l in looks] + ['full solve'], rows)


def unasked(run, a, extra):
    looks = a.look.split(',')
    rows = []
    for c in ('lamp', 'lamp_reflects', 'opening', 'far_lamp'):
        row = [c]
        for l in looks:
            for price in ('0', '1e9'):
                t = run('asked_%s_look%s_%s' % (c, l, price), 'gaze_truths', c, 'solve=gaze', 'n=4', 'K=4', 'samples=0', 'beam=2',
                        'price=' + price, 'look=' + l, *extra)
                row.append(against_truth(t, a.mark))
        rows.append(row)
    print('\n## The direct light on a face asked (price 0) and on one that was not (price 1e9)\n\nIn these cases all light is direct, '
          'so both must give the closed form.')
    table(['case'] + ['look %s, %s' % (l, w) for l in looks for w in ('asked', 'not asked')], rows)


def noise(run, a, extra):
    rows = []
    for c in a.noisy.split(','):
        for l in a.look.split(','):
            mean, rms, worst, drawn = [], [], [], []
            for stream in range(21, 21 + a.streams):
                t = run('noise_%s_look%s_%d' % (c, l, stream), 'gaze_truths', c, 'solve=gaze', 'n=4', 'K=4', 'samples=0', 'price=0',
                        'beam=' + ('1' if c == 'speck' else '2'), 'width=24', 'height=16', 'look=' + l, 'stream=%d' % stream, *extra)
                m = re.search(r'truth - 1: (\S+) to (\S+) \| pieces rms (\S+), worst (\S+) on', t)
                if m:
                    # A channel that is left out reads 0: the other end of the range is the face's.
                    mean.append(max((float(m.group(1)), float(m.group(2))), key=abs))
                    rms.append(float(m.group(3)))
                    worst.append(float(m.group(4)))
                    drawn.append(int((re.search(r'(\d+) connections', t) or [0, 0])[1]))
            n = len(mean)
            if n < 2:
                rows.append([c, l, 'no answer', '', '', '', ''])
                continue
            middle = sum(mean) / n
            one = (sum((x - middle) ** 2 for x in mean) / (n - 1)) ** 0.5
            rows.append([c, l, '%+.4f +- %.4f' % (middle, one / n ** 0.5), '%.4f' % one, '%.3f' % (sum(x * x for x in rms) / n) ** 0.5,
                         '%.3f, %.3f' % (sum(worst) / n, max(worst)), '%d' % (sum(drawn) / n)])
    print('\n## The noise of one frame: %d streams each, shares of the truth\n\nThe mean of the face with its standard error, and what '
          'one stream scatters by.' % a.streams)
    table(['case', 'look', 'mean of the face', 'one stream', 'rms of the pieces', 'worst piece: mean, largest', 'connections'], rows)


def furnace(run, a, extra):
    rows = []
    for c in FURNACES:
        t = run('furnace_' + c, 'gaze_furnace', c, 'solve=gaze', 'n=4', 'K=4', 'look=' + a.look.split(',')[0], 'cells=1')

        def ends(name):
            m = re.search(re.escape(name) + r'\s+\d+ \| mean \S+ \| (\S+) .*? (\S+) \| measure', t)
            return '%s to %s' % m.groups() if m else '-'
        above = re.search(r'above 1: (\d+) of (\d+) out-entries, (\S+) of', t)
        rows.append([c, ends('(B1) received'), ends('(B2) phi, by the column'), ends('(B2) the free passage by the row'),
                     ends("(B3) lines' weight over P"), '%s of %s (%s)' % above.groups() if above else '-'])
    print('\n## The white furnace of the looks: least to largest')
    table(['case', 'received', 'phi by the column', 'by the row', "lines' weight over P", 'r / (1 - phi) above 1 (measure)'], rows)


def prices(run, a, extra):
    print('\n## The chains over the prices: found against the document\'s sums')
    for c, keys in (('chain_contact', ['n=1', 'K=1', 'look=4']), ('chain_rooms', ['n=2', 'K=2', 'look=8'])):
        t = run('price_' + c, 'gaze_truths', c, 'solve=gaze', 'samples=0', 'beam=2', PRICES, *keys, *extra)
        rows = []
        for part in t.split('  region at price ')[1:]:
            panes = re.search(r'sums: (\d+) panes in the solve \(found (\d+)\)', part)
            asked = [x == y for x, y in re.findall(r'(?:front|back) (\d) \((\d)\)', part)]
            worst = 0.0
            for m in re.finditer(r'sends (\S+) (\S+) (\S+) by the sums, (\S+) (\S+) (\S+) found', part):
                v = [float(g) for g in m.groups()]
                worst = max([worst] + [abs(v[i + 3] / v[i] - 1) for i in range(3)])
            rows.append([part.split(',')[0], '%s, %s' % panes.groups() if panes else '-',
                         'all as the sums' if all(asked) else '**%d of %d not**' % (asked.count(False), len(asked)), short(worst)])
        print('\n' + c)
        table(['price', 'panes by the sums, found', 'sides asked', 'light, largest difference'], rows)
    t = run('price_lamp', 'gaze_truths', 'lamp_reflects', 'solve=gaze', 'n=2', 'K=2', 'samples=0', 'look=8', 'beam=2',
            'price=0.1,20,1000', *extra)
    rows = []
    for part in t.split('  region at price ')[1:]:
        cells = re.search(r'cells in the solve:(.*)', part)
        faces = re.search(r'\n  asked:(.*)', part)
        rows.append([part.split(',')[0], cells.group(1).strip() if cells else '-', (faces.group(1).strip() if faces else '') or 'none',
                     against_truth(part, 1.0)])
    print('\nOne lamp: in the solve, outside it, and with the floor not asked')
    table(['price', 'in the solve', 'asked', 'the floor against the truth'], rows)


def budget(run, a, extra):
    rows = []
    for c, own in BUDGET:
        name = c + (' (%s)' % own[0].replace('=', ' ') if own else '')
        t = run('budget_%s%s' % (c, own[0].replace('=', '') if own else ''), 'gaze_truths', c, 'solve=gaze', 'samples=0',
                'look=' + a.look.split(',')[0], 'width=240', 'height=160', 'beam=2', 'price=' + a.price, 'held=.3,.1,.03,.02,.01',
                *(own or ['n=4', 'K=4']), *extra)
        for m in re.finditer(r'budget \| held_most (\S+), price from (\S+) to (\S+) \| H / B (\S+) \| light missing (\S+) of the '
                             r'closed form(?:, (\S+) of the solve at price 0, at most (\S+) by H and the brightest light)? \| (.*)', t):
            held, start, end, share, truth, zero, bound, work = m.groups()
            first = float(start) == 0
            missing, share = float(zero or 'nan'), float(share)
            rows.append([name, 'price 0' if first else held, end, short(share), '' if first else short(missing),
                         '' if first else short(float(bound)), '' if first or share == 0 else '%.2f' % (missing / share),
                         short(float(truth)), work])
    print('\n## The budget: the demand held against the light that is missing (the price starts at %s beams)\n\nMissing is what '
          'the pixels read less than at price 0. The bound is section 6\'s, H times the brightest light. The column against the '
          'closed form (its mean over each piece) holds the quadrature too.' % a.price)
    table(['case', 'held at most', 'price at the end', 'H / B', 'light missing', 'its bound', 'missing over H / B',
           'against the closed form', 'work'], rows)


def grown(run, a, extra):
    rows = []
    # The light of the opening scatters more from stream to stream: with 8 of them a change of 5 % is not told there.
    for c, streams in (('opening', 64), ('furnace_all', 8)):
        t = run('grown_' + c, 'gaze_grown', c, *SMALL, 'times=2,8', 'streams=%d' % streams, *extra)
        # The report's line when it has changed (only the lines that moved are printed), else as in the world alone.
        count = lambda text, what: (re.findall(what, text) or ['same'])[-1]
        alone = t.split('\n  noise: the first world')[0]
        rows.append([c + ', alone', '', '', '', '', count(alone, r'(\d+) connections'), count(alone, r'(\d+) assets made')])
        for part in re.split(r'\n(?=(?:behind|beside|far), \d+ times)', t)[1:]:
            mean = re.search(r'changes by (\S+) \+- (\S+) of it, \S+ standard errors: (.*?) \(told from (\S+) on', part)
            ratio = re.search(r'the change is (\S+) of', part)
            rows.append([part.split(':')[0], '%s +- %s' % mean.group(1, 2) if mean else 'no answer', mean.group(4) if mean else '-',
                         '-' if not mean else '**a change**' if 'CHANGE' in mean.group(3) else 'no change seen',
                         ratio.group(1) if ratio else 'no noise',
                         count(part, r'is: .*?(\d+) connections'), count(part, r'is: .*?(\d+) assets made')])
    print('\n## The world grown (closed bright rooms added)\n\nThe light the first world\'s cells give back, the grown world less '
          'the first, as a share of it: the mean over streams (64 for the opening, 8 for the furnace) with its standard error. "No '
          'change seen" leaves room for a change as large as the mean change plus "told from", and never means equal. One stream\'s change over its noise is beside it.')
    table(['world', 'mean change', 'told from', '', 'one stream over its noise', 'connections', 'assets'], rows)


def fresh(run, a, extra):
    rows = []
    for name, keys in MOVES.items():
        t = run('fresh_' + name, 'gaze_fresh', *keys, *SMALL, *extra)
        apart = re.search(r'against a fresh process: (\d+) of (\d+)', t)
        moved = re.search(r'against after it .*?: (\d+) of', t)
        made = re.search(r'after the move: .*?(\d+) assets made', t)
        rows.append([name, '%s of %s' % apart.groups() if apart else '-', moved.group(1) if moved else '-', made.group(1) if made else 'same'])
    print('\n## The frame from nothing')
    table(['moved', 'out-entries not the same to the bit as in a fresh process', 'changed by the move', 'assets made again'], rows)


def late(run, a, extra):
    rows, panes = [], []
    screen = ['look=2', 'points=1', 'tries=1', 'lp=8', 'ld=8']
    for c in ('chain_contact', 'chain_even', 'chain_slow', 'chain_rooms', 'spot_late', 'own_late', 'sky_late', 'sky_late_h', 'window_late', 'screen_late', 'screen_open', 'screen_thin', 'screen_sky', 'own_screen'):
        for n, K in ((1, 1), (2, 2), (4, 4)):
            if c in ('window_late', 'screen_late', 'screen_open', 'screen_thin', 'screen_sky', 'own_screen') and n == 1:
                continue
            t = run('late_%s_n%d' % (c, n), 'gaze_late', c, 'n=%d' % n, 'K=%d' % K, 'beam=2', *(screen if c in ('screen_late', 'screen_open', 'screen_thin', 'screen_sky') else screen + ['line_price=.1'] if c == 'own_screen' else ['look=4', 'streams=2', 'line_price=.1'] if c == 'spot_late'
                      else ['look=4', 'streams=8'] if c == 'chain_rooms' else ['look=4', 'streams=8', 'line_price=.1'] if c == 'own_late' else ['look=4', 'streams=8'] if c == 'sky_late_h' else ['look=4']), *extra)
            edges = t.split('  the clear pane, by halving')[0]
            found = re.findall(r'(above|below) by \S+: \d+ panes by the sums, (.*?); (\d+) waves, the last cell joined in wave (\d+);'
                               r'.*? - 1: (\S+)( \+- \S+)? at most', edges)
            if not found:
                rows.append([c, '%d, %d' % (n, K), 'no answer', '', '', '', ''])
                continue
            other = sum(f[1] != 'the region as they say' for f in found)
            worst = max(found, key=lambda f: abs(float(f[4])))
            rows.append([c, '%d, %d' % (n, K), str(len(re.findall(r'^  at ', edges, re.M))), '**%d of %d not**' % (other, len(found)) if other else 'all as the sums',
                         str(max(int(f[2]) for f in found)), str(max(int(f[3]) for f in found)), worst[4] + worst[5]])
            joins = [int(w) for w in re.findall(r'joins at \S+, in wave (\d+) of', t)]
            if joins:
                before, after = re.search(r'not in the solve \|.*?1: (.*?) at most', t), re.search(r'\n    in the solve .*?1: (.*?) at most', t)
                change = re.findall(r'by joining, (.*?): (.*?), in one', t)
                twice = re.search(r'twice: (.*)', t)
                panes.append([c, '%d, %d' % (n, K), '%d to %d' % (min(joins), max(joins)), before.group(1), after.group(1),
                              max(change, key=lambda x: abs(float(x[1].split()[0])))[1], twice.group(1)])
            elif c in ('window_late', 'screen_late', 'screen_open', 'screen_thin', 'screen_sky', 'own_screen'):
                panes.append([c, '%d, %d' % (n, K), 'never: its lines pass the demand on', '', '', '', ''])
    print('\n## What only the last waves let in: a pair of prices, 1e-3 and 1e-6 off, about every end of the demand')
    table(['case', 'n, K', 'ends', 'region', 'most waves', 'latest joining, wave', 'light over the sums - 1, largest'], rows)
    print('\nThe clear pane before the lamp, just before it joins and just after')
    table(['case', 'n, K', 'joins in wave', 'light before', 'light after', 'change by joining', 'twice the light would read'], panes)


def sky(run, a, extra):
    rows = []
    # A table by few lines would hide what the case is about: the panel's cell is of triangles.
    for c in ('sky_boards', 'sky_boards_g', 'sky_boards_s', 'sky_boards_h', 'sky_room', 'sky_wide', 'sky_wide_g', 'sky_wide_s', 'sky_wide_h', 'sky_furnace',
              'sky_panel', 'sky_panel_g', 'sky_panel_h'):
        own = ['n=2', 'K=4', 'samples=0', 'lp=8', 'ld=8'] if 'panel' in c else ['n=4', 'K=4', 'samples=0']
        cells = []
        for price in ('0', '1e9'):
            mean = []
            for stream in range(21, 21 + a.streams):
                t = run('sky_%s_%s_%d' % (c, price, stream), 'gaze_truths', c, 'solve=gaze', *own, 'beam=2', 'price=' + price,
                        'look=' + a.look.split(',')[0], 'stream=%d' % stream, *extra)
                m = re.search(r'truth - 1: (\S+) to (\S+)', t)
                if m:
                    mean.append((float(m.group(1)) + float(m.group(2))) / 2)
            if len(mean) < 2:
                cells += ['no answer', '']
                continue
            middle = sum(mean) / len(mean)
            one = (sum((x - middle) ** 2 for x in mean) / (len(mean) - 1)) ** 0.5
            cells += ['%+.4f +- %.4f' % (middle, one / len(mean) ** 0.5), '%.4f' % one]
        m = re.search(r'truth - 1: (\S+) to (\S+)', run('sky_full_' + c, 'gaze_truths', c, *own))
        rows.append([c] + cells + ['%s to %s' % (short(float(m.group(1))), short(float(m.group(2)))) if m else 'no answer'])
    print('\n## The light of the sky: %d streams each, the mean of the least and the greatest face and channel less the truth\n\n'
          'Uniform, with _g a gradient, with _s the arcade\'s, with _h bright at the horizon. Asked sides find it by their looks, held ones (price 1e9) by '
          'connections, and get the sky and the emission alone. One look\'s directions are those of a whole side, so a side is '
          'off as a whole: read what one stream scatters by.' % a.streams)
    table(['case', 'asked', 'one stream', 'held', 'one stream', 'full solve'], rows)


def turned(run, a, extra):
    rows = []
    # The counts a user gets (render_gaze, normal): the fault is one of few lines.
    counts = ['solve=gaze', 'samples=0', 'price=10', 'held=.01', 'line_price=.1', 'beam=1', 'width=480', 'height=480']
    for c in ('turned_mirror', 'turned_cell', 'turned_both', 'turned_twice', 'turned_slab'):
        for n in ('4', '8'):
            for l in a.look.split(','):
                mean, rms, worst = [], [], []
                for stream in range(21, 21 + a.streams):
                    t = run('turned_%s_n%s_look%s_%d' % (c, n, l, stream), 'gaze_truths', c, *counts, 'n=' + n, 'K=4', 'look=' + l,
                            'stream=%d' % stream, *extra)
                    # (With `held` the solve at price 0 is printed before it.)
                    m = re.findall(r"faces' mean over the truth - 1: (\S+) to (\S+) \| pieces rms (\S+), worst (\S+) on", t)
                    if m:
                        mean.append((float(m[-1][0]) + float(m[-1][1])) / 2)
                        rms.append(float(m[-1][2]))
                        worst.append(float(m[-1][3]))
                if len(mean) < 2:
                    rows.append([c, n, l, 'no answer', '', '', ''])
                    continue
                middle = sum(mean) / len(mean)
                one = (sum((x - middle) ** 2 for x in mean) / (len(mean) - 1)) ** 0.5
                rows.append([c, n, l, '%+.3f +- %.3f' % (middle, one / len(mean) ** 0.5), '%.3f' % one,
                             '%.2f' % (sum(x * x for x in rms) / len(rms)) ** 0.5, '%.1f' % max(worst)])
    print('\n## A lamp\'s light turned by a mirror or glass onto a wide floor: %d streams each, K 4, shares of the truth\n\n'
          'By the counts of render_gaze\'s normal. The mean must be the truth; what one stream leaves from piece to piece is seen in '
          'a picture as patches.' % a.streams)
    table(['case', 'n', 'look', 'mean of the floor', 'one stream', 'rms of the pieces, one stream', 'worst piece'], rows)
    rows = []
    for c in ('turned_mirror', 'turned_cell', 'turned_both', 'turned_twice', 'turned_slab'):
        for n in ('4', '8'):
            # The same at a price that holds the floor; the look plays no part there.
            t = run('turned_held_%s_n%s' % (c, n), 'gaze_truths', c, *[k for k in counts if k[:5] not in ('price', 'held=')],
                    'price=1e9', 'n=' + n, 'K=4', *extra)
            m = re.search(r"faces' mean over the truth - 1: (\S+) to (\S+) \| pieces rms (\S+), worst", t)
            rows.append([c, n] + (['%+.3f' % ((float(m.group(1)) + float(m.group(2))) / 2), '%.2f' % float(m.group(3))] if m else
                                  ['no light at all: -1', '1'] if re.search(r'\| floor +not in the solve', t) else ['no answer', '']))
    print('\nThe same floor held (price 1e9), one stream: what a turn brings is then asked for by nobody')
    table(['case', 'n', 'mean of the floor', 'rms of the pieces'], rows)


def repeat(run, a, extra):
    rows = []
    for c, own in REPEAT + [(w, ['n=1', 'price=10']) for w in a.scenes.split(',') if w]:
        t = run('repeat_' + os.path.basename(c).split('.')[0], 'gaze_repeat', c, *(own or ['n=4', 'price=1e-3']), 'K=2', 'beam=4',
                'threads=%d,1' % a.threads, *extra)
        for part in re.split(r'\n(?=at \d+ threads)', t)[1:]:
            parted = [(m.group(1).strip(), m.group(2)) for m in re.finditer(r'\n  (.{36}) (.*)', part)]
            off = [(n, v) for n, v in parted if not v.startswith('0 of')]
            rows.append([os.path.basename(c), part.split('\n')[0], 'the same to the bit in every stage' if parted and not off else
                         '**first at: %s**' % off[0][0] if off else 'no answer', off[-1][1] if off else ''])
    print('\n## The same frame made again, against the first at %d threads' % a.threads)
    table(['world', 'run', 'where it parts', 'the last stage that parts'], rows)


def processes(run, a, extra):
    rows = []
    for c in list(CASES) + [w for w in a.scenes.split(',') if w]:
        small = ['n=1', 'price=10', 'K=2', 'beam=4'] if '/' in c else ['n=4', 'price=1e-3', 'K=4', 'beam=2']
        made = [run('process_%s_%s' % (os.path.basename(c).split('.')[0], t), 'gaze_repeat', c, 'once=1', 'threads=' + t.split('_')[0],
                    'look=' + a.look.split(',')[-1], *small, *extra) for t in ('6', '12', '12_again')]
        lines = [re.findall(r'^stage (\S+) \d+ numbers: (.*)$', t, re.M) for t in made]
        row = [os.path.basename(c)]
        for other in lines[1:]:
            off = [x[1] for x, y in zip(lines[0], other) if x != y]
            row.append('no answer' if not lines[0] or len(other) != len(lines[0]) else '**first at: %s**' % off[0] if off else 'the same to the bit')
        rows.append(row)
    print('\n## The same frame by separate processes, every stage: one at 6 threads against two at 12')
    table(['world', '6 against 12', '6 against 12, again'], rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--build', default=os.path.join(ROOT, 'cpp/out/build'))
    ap.add_argument('--logs', default=os.path.join(ROOT, 'cpp/out/gaze_table'))
    ap.add_argument('--threads', type=int, default=12)
    ap.add_argument('--memory', type=int, default=60, help='GB of address space a run')
    ap.add_argument('--look', default='8')
    ap.add_argument('--price', default='1e5', help='where the budget starts, in beams: high, so that what may be held decides')
    ap.add_argument('--mark', type=float, default=0.01)
    ap.add_argument('--parts', default='truths,unasked,noise,furnace,prices,budget,grown,fresh,late,sky,turned,repeat,processes')
    ap.add_argument('--set', nargs='*', default=[])
    ap.add_argument('--streams', type=int, default=8, help='of the part noise')
    ap.add_argument('--noisy', default='opening,lamp,lamp_reflects,mirror,speck', help='the cases of the part noise')
    ap.add_argument('--scenes', default='', help='scenes for the part repeat, beside its cases')
    ap.add_argument('--print', action='store_true')
    a = ap.parse_args()
    parts = {'truths': truths, 'unasked': unasked, 'noise': noise, 'furnace': furnace, 'prices': prices, 'budget': budget, 'grown': grown, 'fresh': fresh, 'late': late, 'sky': sky, 'turned': turned, 'repeat': repeat, 'processes': processes}
    unknown = [p for p in a.parts.split(',') if p not in parts]
    if unknown:
        raise SystemExit('no part %s; the parts are %s' % (unknown[0], ', '.join(parts)))
    os.makedirs(a.logs, exist_ok=True)
    run = Runs(a)
    for p in a.parts.split(','):
        parts[p](run, a, a.set)
        sys.stdout.flush()
    if run.broken:
        print('\n## Runs that did not end well\n')
        for b in run.broken:
            print('- ' + b)


if __name__ == '__main__':
    main()
