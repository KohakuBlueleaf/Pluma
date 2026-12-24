#!/usr/bin/env python3
"""The swarm: an open square at night, and over it 4,096 small things in 64 clusters of 64, seen from three distances.

    python3 cpp/scenes/swarm.py [--out FOLDER] [NAME ...]

Each NAME is written as street.py writes its scenes: FOLDER/NAME.gltf with its buffer and its regions file. No NAME: all.

    swarm_far        the whole swarm within some 4 x 4 pixels of a picture of 960 x 540
    swarm_middle     a cluster about a pixel wide
    swarm_near       a thing several pixels wide

The three differ by the camera alone, which stands on one line through the middle of the swarm. Every surface is a two-sided
diffuse quad of the street's palette and every light a quad. A strong lamp stands behind the swarm and is seen through it, one
beside it. The regions file names two sets of groups (docs/scenes.md): `clusters`, each cluster a group, and `swarm`, all of it one.
"""
import argparse
import os
import random
import sys

import street
from street import panel

street.LAMPS['flood'] = ((1, .86, .68), 90)
street.MATERIALS.append('flood')

CLUSTERS, THINGS = 4, 4          # along each axis
SPACING, SLOT = .8, .11          # between the middles of clusters, and of things in one
MIDDLE = (0, 2.2, 0)
SLOPE = .18                      # of the cameras' line
FOV_Y = 64
VIEWS = {'swarm_far': 324, 'swarm_middle': 160, 'swarm_near': 6.5}
PAINTS = ('ink', 'slate', 'ivory', 'terracotta', 'jade', 'brass', 'blue', 'oak')


def crate(a, b, s):
    """An open box: five sides."""
    return (panel(a, 0, -s, 0, 2 * s, 0, 2 * s), *(panel(a, j * s, 0, 0, 0, 2 * s, 2 * s) for j in (-1, 1)),
            *(panel(b, 0, 0, j * s, 2 * s, 2 * s, 0) for j in (-1, 1)))


def stool(a, b, s):
    """A seat on four boards and a back."""
    return (panel(a, 0, 0, 0, 2 * s, 0, 2 * s), panel(b, 0, .5 * s, -s, 2 * s, .9 * s, 0),
            *(panel(b, j * .8 * s, -.52 * s, k * .8 * s, .3 * s, .96 * s, 0) for j in (-1, 1) for k in (-1, 1)))


def shelf(a, b, s):
    """A back, two sides and four boards."""
    return (panel(a, 0, 0, -s, 2 * s, 2 * s, 0), *(panel(a, j * s, 0, .03 * s, 0, 2 * s, 1.9 * s) for j in (-1, 1)),
            *(panel(b, 0, k * s, .03 * s, 1.9 * s, 0, 1.9 * s) for k in (-.9, -.3, .3, .9)))


def fins(a, b, s):
    """Eight leaves one behind the other."""
    return tuple(panel(b if i % 2 else a, 0, .1 * s * (i % 3 - 1), (i - 3.5) * .27 * s, 1.8 * s, 1.7 * s, 0)
                 for i in range(8))


SHAPES = (crate, stool, shelf, fins)


def turned(quads, quarters):
    """The quads turned about the upright axis by quarters of a turn."""
    def turn(p):
        for _ in range(quarters):
            p = (p[2], p[1], -p[0])
        return p
    return tuple((material, tuple(turn(p) for p in corners)) for material, corners in quads)


def square(m):
    for i in range(-5, 5):
        for k in range(-5, 5):
            m.cell('square/floor', 'tile%d_%d' % (i, k), (8 * i + 4, 0, 8 * k + 4),
                   panel('slate' if (i + k) % 2 else 'ivory', 0, 0, 0, 7.98, 0, 7.98))
    for i in range(-3, 3):
        m.cell('square/walls', 'back%d' % i, (4 * i + 2, 0, -14), panel(('terracotta', 'ivory', 'jade')[i % 3], 0, 2.6, 0, 3.96, 5, 0))
        for s, paint in ((-1, 'blue'), (1, 'ivory')):
            m.cell('square/walls', 'side%d_%d' % (s, i), (s * 13, 0, 4 * i + 2), panel(paint, 0, 2.6, 0, 0, 5, 3.96))
    m.cell('square/lamps', 'behind', (0, 2.2, -6), panel('flood', 0, 0, 0, 1.4, 1.4, 0), panel('ink', 0, 0, -.05, 1.5, 1.5, 0))
    m.cell('square/lamps', 'beside', (6, 3, 1), panel('flood', 0, 0, 0, 0, 1, 1, -1), panel('ink', .05, 0, 0, 0, 1.1, 1.1))
    for i, (x, z, lamp) in enumerate(((-9, 9, 'honey'), (9, 9, 'ice'), (-9, -9, 'coral'), (9, -9, 'honey'))):
        m.cell('square/lamps', 'post%d' % i, (x, 0, z), panel('ink', 0, 2, 0, .12, 3.9, 0),
               panel(lamp, 0, 4.1, 0, 1.4, 0, 1.4, -1), panel('ink', 0, 4.16, 0, 1.5, 0, 1.5))


def swarm(m):
    draw = random.Random(7)
    cluster = 0
    for at in ((i, j, k) for i in range(CLUSTERS) for j in range(CLUSTERS) for k in range(CLUSTERS)):
        middle = [c + (a - (CLUSTERS - 1) / 2) * SPACING + draw.uniform(-.1, .1) for c, a in zip(MIDDLE, at)]
        thing = 0
        for slot in ((i, j, k) for i in range(THINGS) for j in range(THINGS) for k in range(THINGS)):
            origin = tuple(round(c + (a - (THINGS - 1) / 2) * SLOT + draw.uniform(-.005, .005), 5) for c, a in zip(middle, slot))
            a, b = draw.sample(PAINTS, 2)
            quads = draw.choice(SHAPES)(a, b, draw.choice((.028, .034, .04)))
            m.cell('swarm/c%02d' % cluster, 't%02d' % thing, origin, *turned(quads, draw.randrange(4)))
            thing += 1
        cluster += 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default=os.path.join(street.ROOT, 'out', 'scenes'), help='the folder of the files')
    ap.add_argument('names', nargs='*', metavar='NAME', help='of: ' + ', '.join(VIEWS))
    a = ap.parse_args()
    unknown = [n for n in a.names if n not in VIEWS]
    if unknown:
        ap.error('unknown scene %s; the names: %s' % (', '.join(unknown), ', '.join(VIEWS)))
    for name in a.names or VIEWS:
        m = street.Model()
        square(m)
        swarm(m)
        away = VIEWS[name]
        m.view = ((MIDDLE[0], round(MIDDLE[1] + SLOPE * away, 5), away), MIDDLE)
        street.FOV_Y = FOV_Y
        m.write(a.out, name)
        with open(os.path.join(a.out, name + '.regions'), 'a') as f:
            for c in range(CLUSTERS ** 3):
                f.write('group clusters swarm/c%02d\n' % c)
            f.write('group swarm swarm\n')


if __name__ == '__main__':
    sys.exit(main())
