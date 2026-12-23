#!/usr/bin/env python3
"""The street scenes: an arcade hall at night, the district round it, and larger worlds behind the same view.

    python3 cpp/scenes/street.py [--out FOLDER] [NAME ...]

Each NAME is written as FOLDER/NAME.gltf with its buffer and its regions file (docs/scenes.md, "glTF"), and the path is
given to the programs as a SCENE. FOLDER is cpp/out/scenes unless given; the files are not committed. No NAME: all.

    hall             a three-storey arcade of shops, one block (metres, +Y up)
    district         the hall in its street: towers, tramways, bridges and markets, seven blocks
    district_x2, _x4, _x8
                     the district with more blocks behind the camera until it has 2, 4, 8 times its cells
    hall_object, district_object      the cart in the hall moved
    hall_lamp, district_lamp          the lantern in front of the camera moved
    hall_camera, district_camera      the camera moved, a step aside and forward

One camera sees all but the last two (the regions file's last line). A world holds the smaller ones cell for cell, in
their order, so that a cell has one number in all of them, and a variant differs from its scene by the place of one cell
or of the camera. Every surface is a two-sided quad, diffuse or (one mirror) an ideal metal; every light is a quad. A
cell is the box of its quads with a margin, and no two boxes overlap: the script tests it and stops where it does not
hold.
"""
import argparse
import json
import os
import struct
import sys
from math import atan2, cos, sin, tau

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

EYE, TARGET, FOV_Y = (0, 2, 6), (0, 2, -20), 64
EYE_MOVED, TARGET_MOVED = (.8, 2.2, 4.5), (-.4, 1.8, -20)
MARGIN = 0.005   # of a cell's box round its quads
BLOCK = 48       # the pitch of the blocks along x and z
REACH = 4        # the blocks from the middle to the edge of the district and of the larger worlds

SURFACES = {'ink': (.055, .083, .115), 'slate': (.18, .24, .29), 'ivory': (.8, .73, .58),
            'terracotta': (.68, .18, .09), 'jade': (.08, .44, .38), 'brass': (.74, .46, .13),
            'blue': (.12, .24, .58), 'oak': (.42, .205, .095), 'silver': (.89, .93, .96)}
MIRRORS = ('silver',)
LAMPS = {'honey': ((1, .56, .21), 3), 'ice': ((.28, .73, 1), 4), 'coral': ((1, .14, .055), 6),
         'silk': ((1, .81, .58), 14)}
LAMP_ALBEDO = (.12, .12, .12)
MATERIALS = [*SURFACES, *LAMPS]

# The cells a variant moves, by the end of their name, and by how much.
MOVES = {'object': ('hall/cart', (2.7, 0, -1.6)), 'lamp': ('concourse5/lantern', (1.2, 0, -1.8))}


def panel(material, x, y, z, w, h, d, sign=1):
    """A quad centred at (x, y, z), perpendicular to the axis whose size is 0; the sizes are full."""
    size = (w, h, d)
    a = size.index(0)
    b, c = (a + 1) % 3, (a + 2) % 3

    def corner(u, v):
        p = [x, y, z]
        p[b] += u * size[b] / 2
        p[c] += v * size[c] * sign / 2
        return tuple(round(i, 5) for i in p)
    return material, tuple(corner(u, v) for u, v in ((-1, -1), (1, -1), (1, 1), (-1, 1)))


def ribbon(material, a, b, half):
    """A flat strip from a to b, `half` its half width as a vector."""
    def edge(p, s):
        return tuple(round(v + s * d, 5) for v, d in zip(p, half))
    return material, (edge(a, -1), edge(b, -1), edge(b, 1), edge(a, 1))


def with_corner(quad, index, x):
    """The strip with one corner moved to `x`: a mitre where two strips meet, so that they share no area."""
    material, corners = quad
    corners = list(corners)
    corners[index] = (x, *corners[index][1:])
    return material, tuple(corners)


class Model:
    def __init__(self, variant=None):
        self.move = MOVES.get(variant)
        self.view = (EYE_MOVED, TARGET_MOVED) if variant == 'camera' else (EYE, TARGET)
        self.moved = 0
        self.nodes, self.meshes, self.accessors, self.views = [], [], [], []
        self.data = bytearray()
        self.mesh_of = {}
        self.boxes = []
        self.triangles = self.lamps = 0

    def mesh(self, quads):
        """The mesh of a list of quads; the same list gives the same mesh."""
        if quads not in self.mesh_of:
            primitives = []
            for material, corners in quads:
                points = [corners[i] for i in (0, 1, 2, 0, 2, 3)]
                offset = len(self.data)
                self.data.extend(b''.join(struct.pack('<fff', *p) for p in points))
                stored = list(struct.iter_unpack('<fff', self.data[offset:]))
                index = len(self.accessors)
                self.views.append({'buffer': 0, 'byteOffset': offset, 'byteLength': 72, 'target': 34962})
                self.accessors.append({'bufferView': index, 'componentType': 5126, 'count': 6, 'type': 'VEC3',
                                       'min': [min(c) for c in zip(*stored)], 'max': [max(c) for c in zip(*stored)]})
                primitives.append({'attributes': {'POSITION': index}, 'material': MATERIALS.index(material)})
            self.mesh_of[quads] = len(self.meshes)
            self.meshes.append({'primitives': primitives})
        return self.mesh_of[quads]

    def cell(self, room, name, origin, *quads):
        """One cell: quads placed at `origin`, and the box round them."""
        name = room + '/' + name
        if self.move and name.startswith('hall/') and name.endswith(self.move[0]):
            origin = tuple(round(o + d, 5) for o, d in zip(origin, self.move[1]))
            self.moved += 1
        self.nodes.append({'name': name, 'translation': list(origin), 'mesh': self.mesh(quads)})
        axes = list(zip(*(p for _, corners in quads for p in corners)))
        self.boxes.append((name, [round(o + min(v) - MARGIN, 5) for o, v in zip(origin, axes)],
                           [round(o + max(v) + MARGIN, 5) for o, v in zip(origin, axes)]))
        self.triangles += 2 * len(quads)
        self.lamps += sum(material in LAMPS for material, _ in quads)

    def check(self):
        """Stops where two boxes overlap or the variant's cell is not there once. The most cells that touch one cell."""
        if self.move and self.moved != 1:
            sys.exit('street: the cell to move, %s, was met %d times' % (self.move[0], self.moved))
        order = sorted(self.boxes, key=lambda b: b[1][2])
        touching = dict.fromkeys((b[0] for b in self.boxes), 0)
        for i, (name, lo, hi) in enumerate(order):
            for other, lo2, hi2 in order[i + 1:]:
                if lo2[2] > hi[2]:
                    break
                over = [min(hi[k], hi2[k]) - max(lo[k], lo2[k]) for k in range(3)]
                if min(over) > 0:
                    sys.exit('street: the boxes of %s and %s overlap' % (name, other))
                if sorted(over)[0] == 0 and sorted(over)[1] > 0:
                    touching[name] += 1
                    touching[other] += 1
        return max(touching.values())

    def write(self, folder, name):
        touching = self.check()
        os.makedirs(folder, exist_ok=True)
        materials = []
        for m in MATERIALS:
            mirror = m in MIRRORS
            row = {'name': m, 'doubleSided': True, 'pbrMetallicRoughness': {
                'metallicFactor': int(mirror), 'roughnessFactor': int(not mirror),
                'baseColorFactor': [*SURFACES.get(m, LAMP_ALBEDO), 1]}}
            if m in LAMPS:
                row['emissiveFactor'], strength = LAMPS[m]
                row['extensions'] = {'KHR_materials_emissive_strength': {'emissiveStrength': strength}}
            materials.append(row)
        gltf = {'asset': {'version': '2.0', 'generator': 'cpp/scenes/street.py'},
                'extensionsUsed': ['KHR_materials_emissive_strength'], 'scene': 0,
                'scenes': [{'nodes': list(range(len(self.nodes)))}], 'nodes': self.nodes, 'meshes': self.meshes,
                'materials': materials, 'accessors': self.accessors, 'bufferViews': self.views,
                'buffers': [{'uri': name + '.bin', 'byteLength': len(self.data)}]}
        base = os.path.join(folder, name)
        with open(base + '.bin', 'wb') as f:
            f.write(self.data)
        with open(base + '.gltf', 'w') as f:
            json.dump(gltf, f, separators=(',', ':'))
            f.write('\n')
        with open(base + '.regions', 'w') as f:
            for cell, lo, hi in self.boxes:
                f.write('box %s %s\n' % (cell, ' '.join(map(str, lo + hi))))
            f.write('camera %s\n' % ' '.join(map(str, [*self.view[0], *self.view[1], FOV_Y])))
        largest = max((hi[0] - lo[0]) * (hi[2] - lo[2]) for _, lo, hi in self.boxes)
        print('%s: %d cells of %d kinds, %d triangles, %d lamps; at most %d cells touch one, the widest covers %.0f m2' %
              (base + '.gltf', len(self.boxes), len(self.meshes), self.triangles, self.lamps, touching, largest))


def arcade(m, block):
    """Three storeys of eight bays on each side of a nave, with shops, a mirror and a red beacon it shows."""
    for level in range(3):
        for bay in range(8):
            at = (0, 4 * level, 21 - 6 * bay)
            for s, wing in ((-1, 'W'), (1, 'E')):
                shop = '%s/L%d/%s%d' % (block, level, wing, bay)
                kind = (bay + level + s) % 3
                paint = ('jade', 'terracotta', 'blue')[kind]
                lamp = ('ice', 'honey', 'honey')[kind]
                m.cell(shop, 'lining', at,
                       panel('ivory', s * 9.92, 2, 0, 0, 3.86, 5.92, -s),
                       panel(paint, s * 9.85, 1.95, 0, 0, 2.8, 4.7, -s),
                       panel('brass', s * 9.8, 2.87, 0, 0, .12, 4.63, -s))
                m.cell(shop, 'deck', at, panel('oak', s * 7, .055, 0, 5.5, 0, 5.92))
                m.cell(shop, 'partition', at, panel('ivory', s * 7, 2, -2.93, 5.5, 3.81, 0))
                m.cell(shop, 'pendant', at,
                       panel('ink', s * 6.8, 3.74, 0, 2.38, 0, 1.39, -1),
                       panel(lamp, s * 6.8, 3.69, 0, 2.2, 0, 1.22, -1))
                m.cell(shop, 'desk', at,
                       panel('oak', s * 5.26, .56, 0, 0, .98, 3.25, -s),
                       panel('ivory', s * 5.87, 1.09, 0, 1.46, 0, 3.47),
                       panel('ink', s * 6.16, 1.41, -.87, 0, .62, .87, -s),
                       panel('brass', s * 5.21, .86, 0, 0, .08, 3.24, -s))
                m.cell(shop, 'portal', at,
                       panel('ink', s * 4.15, 3.66, 0, 0, .57, 5.97, -s),
                       panel('brass', s * 4.1, 3.78, 0, 0, .08, 5.94, -s),
                       panel('ivory', s * 4.15, 1.7, -2.73, 0, 3.34, .48, -s),
                       panel(paint, s * 4.1, 1.71, -2.73, 0, 3.31, .24, -s),
                       panel('ink', s * 4.15, .18, 0, 0, .29, 4.88, -s))
                if (s, bay, level) == (1, 4, 0):
                    m.cell(shop, 'mirror', at, panel('silver', 4.06, 1.89, 0, 0, 2.89, 4.77, -1))
                elif (s, bay, level) == (-1, 7, 0):
                    m.cell(shop, 'beacon', at,
                           panel('coral', -4.06, 2, 0, 0, 2.46, 1.6),
                           panel('ice', -4.06, 2, 1.21, 0, 2.46, .35))
                elif level:
                    m.cell(shop, 'parapet', at,
                           panel('slate', s * 4.06, .65, 0, 0, .52, 4.85, -s),
                           panel('brass', s * 4.06, 1.1, 0, 0, .09, 4.87, -s))
            if not level:
                nave = '%s/L0/concourse%d' % (block, bay)
                m.cell(nave, 'paving', at,
                       panel('slate', 0, 0, 0, 8.42, 0, 5.98),
                       panel('ink', 0, .012, 0, 4.12, 0, 5.96),
                       *(panel('brass', j * 2.17, .014, 0, .09, 0, 5.96) for j in (-1, 1)))
                m.cell(nave, 'truss', at,
                       panel('ink', 0, 11.7, 0, 8.08, .46, 0),
                       panel('brass', 0, 11.44, 0, 8.08, 0, .32, -1),
                       panel('ivory', 0, 11.98, 0, 8.08, 0, 5.9, -1))
                if bay in (2, 5, 7):
                    m.cell(nave, 'lantern', at,
                           panel('silk' if bay == 2 else 'honey', 0, 5, 0, 5, 0, 2.3, -1),
                           panel('brass', 0, 5.1, 0, 5.19, 0, 2.47, -1),
                           *(panel('ink', j * 2, 8.25, 0, .074, 6.21, 0) for j in (-1, 1)))
    # A cart that stands free on the nave's floor: the object a variant moves.
    m.cell(block, 'cart', (-1.35, 0, -2.4),
           *(panel('terracotta', j * .8, .62, 0, 0, .8, 1.1, j) for j in (-1, 1)),
           *(panel('terracotta', 0, .62, j * .55, 1.6, .8, 0, j) for j in (-1, 1)),
           panel('oak', 0, 1.02, 0, 1.7, 0, 1.2),
           *(panel('brass', j * .7, 1.52, .5, .07, .98, 0) for j in (-1, 1)),
           panel('jade', 0, 2.04, 0, 1.8, 0, 1.3),
           *(panel('ink', j * .6, .22, 0, 0, .36, .36, j) for j in (-1, 1)))


def market(m, block, s):
    """Seven booths along one side of the hall."""
    for i in range(7):
        booth = '%s/market%s/booth%d' % (block, 'W' if s < 0 else 'E', i)
        p = (s * 17, 0, 18 - 6 * i)
        fabric = ('jade', 'blue', 'terracotta')[i % 3]
        m.cell(booth, 'plinth', p, panel('slate', 0, 0, 0, 11.85, 0, 5.97))
        m.cell(booth, 'display', p,
               panel('oak', -s * 1.71, .58, 0, 0, 1.07, 4.3, -s),
               panel('ivory', -s, 1.12, 0, 1.76, 0, 4.48),
               *(panel(('brass', 'jade', 'terracotta')[j % 3], -s * 1.3, 1.31, j * .45, 0, .36, .38, -s)
                 for j in range(-4, 5)))
        m.cell(booth, 'wall', p, panel(fabric, s * 2.66, 1.6, 0, 0, 3.1, 5.91, -s))
        m.cell(booth, 'posts', p, *(panel('brass', -s * 2, 1.59, j * 2.71, .13, 3.08, 0) for j in (-1, 1)))
        m.cell(booth, 'canopy', p,
               *(ribbon(fabric, (0, 4.68, 0), (j * 2.84, 3.19, 0), (0, 0, 2.97)) for j in (-1, 1)),
               panel('honey', 0, 3.55, 0, 1.86, 0, 4.86, -1))
        m.cell(booth, 'fringe', p,
               *(panel('coral' if j % 2 else 'ice', -s * 2.94, 2.86, j * .57, 0, .69, .34, -s)
                 for j in range(-4, 5)))


def tramway(m, block, x, z):
    """A road with two walks, lamps and benches, a tied arch over it and a clock."""
    for i in range(8):
        strip = '%s/tramway/strip%d' % (block, i)
        p = (x, 0, z + 21 - i * 6)
        m.cell(strip, 'road', p,
               panel('ink', 0, 0, 0, 8.95, 0, 5.95),
               *(panel('ivory', j * 3.98, .012, 0, .091, 0, 5.89) for j in (-1, 1)),
               *(panel('slate', j * .87, .016, 0, .13, 0, 5.91) for j in (-1, 1)),
               *(panel('brass', j * .87, .022, 0, .051, 0, 5.91) for j in (-1, 1)))
        if i in (0, 7):
            m.cell(strip, 'crossing', p, *(panel('ivory', j * .81, .05, 0, .52, 0, 2.7) for j in range(-4, 5)))
        for side, s in (('left', -1), ('right', 1)):
            m.cell(strip, side + '_walk', p,
                   panel('slate', s * 6.74, .025, 0, 4.41, 0, 5.95),
                   panel('brass', s * 4.7, .045, 0, .13, 0, 5.95))
            if i % 2:
                # The arm rises .75 a metre and ends at the post's edge (half width .065).
                m.cell(strip, side + '_lamp', p,
                       panel('ink', s * 5, .54, .075, .46, .93, 0),
                       panel('brass', s * 5, 2.42, 0, .13, 4.68, 0),
                       panel('ink', s * 5, 2.42, 0, 0, 4.68, .13),
                       ribbon('brass', (s * 4.935, 3.89 + .065 * .75, 0), (s * 3.88, 4.73, 0), (0, .071, 0)),
                       panel('ink', s * 3.97, 4.76, 0, 2.16, 0, .68),
                       panel('ice', s * 3.67, 4.67, 0, 1.45, 0, .52, -1))
            else:
                m.cell(strip, side + '_bench', p,
                       *(panel('oak', s * (5.07 + k * .18), .62, 0, .16, 0, 2.5) for k in range(4)),
                       *(panel('oak', s * 5.7, .86 + k * .18, 0, 0, .16, 2.5) for k in range(2)),
                       *(panel('ink', s * 5.34, .34, k, .8, .52, 0) for k in (-1, 1)))
    for k in range(-3, 4):
        span = '%s/viaduct/span%d' % (block, k)
        p = (x + k * 2.25, 0, z)
        h = 12.8 - .26 * k * k
        m.cell(span, 'deck', p,
               panel('slate', 0, 8.4, 0, 2.22, 0, 3.2, -1),
               panel('brass', 0, 8.81, 1.6, 2.22, .74, 0),
               panel('ice', 0, 8.34, 0, 1.79, 0, 1.86, -1))
        m.cell(span, 'web', p,
               *(ribbon('ivory', (0, h, 0), (j * 1.1, 12.8 - .26 * (k + j * .5) ** 2, 0), (0, .22, 0))
                 for j in (-1, 1)),
               *(with_corner(ribbon('brass', (0, h, -.08), (j * 1.05, 9.26, -.08), (.051, 0, 0)), 3 if j < 0 else 0, 0)
                 for j in (-1, 1)))

    def radial(i, r, d=0):
        return r * sin(i * tau / 12), 11 + r * cos(i * tau / 12), d
    m.cell('%s/viaduct' % block, 'clock', (x, 0, z + 1.65),
           *(('brass', (radial(i, 1.5), radial(i, 1.72), radial(i + 1, 1.72), radial(i + 1, 1.5)))
             for i in range(12)),
           panel('ink', 0, 11, -.04, 3.26, 3.26, 0),
           *(ribbon('honey', radial(i, 1.16, .05), radial(i, 1.45, .05),
                    (.057 * cos(i * tau / 12), -.057 * sin(i * tau / 12), 0)) for i in range(12)),
           ribbon('ivory', radial(0, 0, .09), radial(10, .8, .09), (0, .08, 0)),
           ribbon('coral', radial(0, 0, .13), radial(2, 1.18, .13), (0, .05, 0)))


def tower(m, block, x, z, s, height, paint):
    """A tower of five suites a storey with lit windows, awnings at the street and a stepped roof."""
    building = '%s/tower%s' % (block, 'W' if s < 0 else 'E')
    for level in range(height):
        for bay in range(5):
            suite = '%s/L%d/suite%d' % (building, level, bay)
            p = (x + s * 9, 4 * level, z + 12 - 6 * bay)
            glow = ('ice', 'honey', 'honey', 'ink', 'slate', 'ink', 'ice')[(level * 3 + bay * 2 + s) % 7]
            m.cell(suite, 'spandrel', p,
                   panel('slate', 0, .55, 0, 0, .94, 5.94, -s),
                   panel('ivory', 0, 3.65, 0, 0, .63, 5.94, -s),
                   panel('ink', -.23 * s, 3.3, 0, .78, 0, 5.94, -1),
                   panel(paint, -.59 * s, 3.51, 0, 0, .26, 5.94, -s),
                   *(panel('ivory', 0, 2.15, j * 2.76, 0, 2.23, .4, -s) for j in (-1, 1)))
            m.cell(suite, 'window', p,
                   panel('ink', .52 * s, 2.16, 0, 0, 2.32, 5.6, -s),
                   panel(glow, .46 * s, 2.15, 0, 0, 1.92, 4.99, -s),
                   *(panel('brass', .37 * s, 2.15, j * 1.25, 0, 2.18, .12, -s) for j in (-1, 0, 1)))
            m.cell(suite, 'core', p,
                   panel('slate', 10 * s, 2, 0, 0, 3.94, 5.96, s),
                   panel('ink', 9.93 * s, 2, 0, 0, 2.9, 5.25, -s),
                   panel('oak', 5.31 * s, .05, 0, 9.16, 0, 5.96),
                   panel('ivory', 5.31 * s, 2, -2.94, 9.16, 3.84, 0))
            if bay == 0:
                m.cell(suite, 'end', p,
                       panel('ink', 5 * s, 2, 3.02, 9.98, 3.84, 0),
                       panel(paint, 5 * s, .64, 3.09, 9.83, .91, 0),
                       panel('ivory', 5 * s, 3.79, 3.12, 10.17, .26, 0),
                       *(panel('honey' if (i + level) % 3 else 'slate', s * (1.25 + i * 2.49), 2.33, 3.08, 1.96, 1.96, 0)
                         for i in range(4)),
                       *(panel('brass', s * (1.25 + i * 2.49), 2.33, 3.14, .1, 2, 0) for i in range(4)))
            if level == 0:
                m.cell(suite, 'awning', p,
                       *(ribbon('ivory' if j % 2 else paint, (-.68 * s, 3.22, j * .72), (-2.25 * s, 2.63, j * .72),
                                (0, 0, .35)) for j in range(-3, 4)),
                       panel('brass', -2.25 * s, 2.55, 0, 0, .15, 5.04, -s),
                       panel('honey', -1.39 * s, 2.62, 0, 1.16, 0, 2.95, -1))
        diamond = [ribbon('coral', (0, y, .09), (j * .49, 2, .09), (.07, 0, 0)) for j in (-1, 1) for y in (.64, 3.36)]
        m.cell('%s/L%d' % (building, level), 'sign', (x + s * 8, 4 * level, z + 15.6),
               panel('brass', 0, 2, 0, 1.4, 3.84, 0), panel('ink', 0, 2, .05, 1.27, 3.74, 0),
               *(with_corner(q, 3 if i < 2 else 0, 0) for i, q in enumerate(diamond)))
    for i in range(3):
        w, d = 11.8 - i * 3.18, 31.8 - i * 6.19
        m.cell(building + '/roof', 'step%d' % i, (x + s * 14, height * 4 + i * 1.35, z),
               panel('slate', 0, .7, d / 2, w, 1.28, 0),
               panel('ivory', 0, 1.31, 0, w, 0, d),
               panel('brass', 0, .9, d / 2 + .04, w, .19, 0),
               panel('ink', -s * w / 2, .7, 0, 0, 1.19, d, -s))


def boulevard(m, block, x, z, seed):
    tramway(m, block, x, z)
    tower(m, block, x, z, -1, 4 + seed % 4, 'jade' if seed % 2 else 'blue')
    tower(m, block, x, z, 1, 5 + (seed + 1) % 4, 'terracotta')


def district(m, times):
    """The hall's block and six more, then blocks behind the camera until there are `times` as many cells."""
    arcade(m, 'hall')
    for s in (-1, 1):
        market(m, 'hall', s)
    boulevard(m, 'hall', 0, -BLOCK, 1)
    near = (('N1', 0, -2), ('N2', 0, -3), ('N3', 0, -4), ('E1', 1, -1), ('W1', -1, -1), ('S1', 0, 1))
    for seed, (name, i, k) in enumerate(near, 2):
        boulevard(m, name, i * BLOCK, k * BLOCK, seed)
    # The new blocks stay inside the square the district spans: how near two layers of a floor may lie is taken against
    # the largest coordinate of a scene. Those behind the camera come first, then those beside the view, the most
    # turned away from it first.
    taken = {(0, 0), (0, -1)} | {(i, k) for _, i, k in near}
    span = range(-REACH, REACH + 1)
    free = [(i, k) for k in span for i in span if (i, k) not in taken]
    free.sort(key=lambda p: (p[1] < 1, abs(p[1]) + abs(p[0]) if p[1] >= 1 else -atan2(abs(p[0]), -p[1]), p))
    goal = times * len(m.boxes)
    for seed, (i, k) in enumerate(free, len(near) + 2):
        if len(m.boxes) >= goal:
            break
        boulevard(m, 'R%d_%d' % (i, k), i * BLOCK, k * BLOCK, seed)
    if len(m.boxes) < goal:
        sys.exit('street: no room for %d times the cells' % times)


def make(name):
    scene, _, variant = name.partition('_')
    times = {'x2': 2, 'x4': 4, 'x8': 8}.get(variant, 1)
    m = Model(variant)
    if scene == 'hall':
        arcade(m, 'hall')
    else:
        district(m, times)
    return m


NAMES = ['hall', 'hall_object', 'hall_lamp', 'hall_camera', 'district', 'district_object', 'district_lamp',
         'district_camera', 'district_x2', 'district_x4', 'district_x8']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default=os.path.join(ROOT, 'out', 'scenes'), help='the folder of the files')
    ap.add_argument('names', nargs='*', metavar='NAME', help='of: ' + ', '.join(NAMES))
    a = ap.parse_args()
    unknown = [n for n in a.names if n not in NAMES]
    if unknown:
        ap.error('unknown scene %s; the names: %s' % (', '.join(unknown), ', '.join(NAMES)))
    for name in a.names or NAMES:
        make(name).write(a.out, name)


if __name__ == '__main__':
    main()
