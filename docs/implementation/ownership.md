# 2. Ownership (A4)

Ownership gives every surface point one cell. The solve and the read count a surface's light in
its cell, so a point with no owner would lose its light and a point with two would count it twice.

- A surface point strictly inside a region belongs to that region's cell.
- A triangle that crosses a region's boundary is **clipped** by the region (exact clipping of a
  polygon by the region's planes); each cell owns its piece. Both cells use the same plane, so
  the pieces meet without a gap.

## A surface in the plane of a face

A surface that **lies in the plane of a face** belongs to the cell out of which its front side
looks. It lies "just inside" that cell, and a ray leaving it into the room crosses the face at
distance 0.

**When a triangle lies in a face's plane.** When its three corners are within
`owner_face_plane x S` of it, `S` the scene's largest |coordinate| (the triangles' corners and the
regions' planes' points: the cube of side `2 S` that holds them).
- The entry bounds the ROUNDING of such a distance relative to `S`. So the tolerance does not grow
  with the triangle or the region, and the triangles of one modelled offset are all in or all out.
- A large surface a modelled millimetre inside a face is a surface of the cell, not the face's.
- The tolerance must lie below the region's half-thickness: a triangle within it of a face of a
  thinner region is refused (the planes of its faces are not told apart at that size of the
  coordinates).
- A triangle that an edge of the region holds in two planes is in the least face.

**The two cells of a face use ONE plane.** A face is shared by exactly two cells, so "lies in this
face" is one fact about the triangle and the plane. Faces across within the data's rounding (planes
within the tolerance of each other) classify against the canonical member's plane (the least region
and face of the group), by the signed distance `sign x (canonical normal . (corner - canonical point))`:
the same number from both sides up to the sign. Two planes a modelled gap apart are two planes, and
each cell uses its own.

**A two-sided surface in a face's plane is two one-sided surfaces**, one for each cell.
- The side that looks out of a cell is that cell's. A line that enters through the face meets it
  from outside at distance 0.
- The side that faces the cell's own interior is the neighbour's, which owns it as its own front. A
  line that reaches the face from inside leaves the cell there and meets that side in the cell
  across, once. What the surface does to it, its emission as a side's, its coverage and its straight
  pass are that cell's alone; a connection that crosses the face counts the surface in the cell it
  enters.
- That side must have a cell across. Where it is owned across over part of the piece only, the scene
  is refused (the rest of that side lies in the empty space, A3). Where it has none (the face is
  exposed) the cell answers that side as any back.

**A surface that looks INTO the region whose face it lies in** belongs, by the same rule, to the
cell across the face. Where no region lies across (the face's exposed part), that cell is the empty
space, which owns no surface (A3): the surface would vanish from every line. So a triangle of which
more than a thousandth of its area no cell owns is refused at load, naming the triangle and the
region faces that hold its plane. Below that, the area (a strip the cut's own rounding leaves) is
reported (`Ownership::unowned_area`).

**What a regions file must satisfy:** every surface lies inside a region, or in a face of a region
that it looks out of, or in a face of a region with another region across it at that part. A region
about a one-sided sheet therefore extends on both sides of it, or ends in the sheet only on the side
the sheet looks away from.

## What follows for a line

- **On entering a cell.** When a ray enters a cell through a face at a point `q`, the cell
  first asks, in the face's two coordinates, whether one of its own in-plane surfaces holds
  `q`; if so that is the first event, at distance 0. Only then are the cell's other surfaces
  tested, for `t > 0` strictly.
- A ray that starts inside a closed mesh, or meets a one-sided surface from behind, is
  absorbed: no light is reflected and none passes.
- **Two surfaces in one plane** (a box's bottom on a floor: one looks down, one up). Each lies
  just inside its own cell, that is, just behind its own plane as its front sees it. So of two events
  at the same distance in one plane, the one met from behind comes first: a ray that reaches the
  plane is absorbed there and never reaches the other. This is a statement about the surfaces alone,
  and every tracer follows it, the one without cells too. Two coincident surfaces that face the same
  way are one surface given twice and are refused at load.

**A line on an edge.** Two triangles that share an edge leave no line between them: every line that meets the edge is
met by at least one of the two, and one that meets it exactly by both. This is decided by one function for every line
against a triangle (`frontend/common/line_triangle.hpp`, after Woop, Benthin and Wald, 2013), of the triangle's cells, of
the cells in formulas and of the path tracer without cells:
- The corners are taken from the line's origin and sheared so that the line becomes an axis (that of the direction's
  largest component). Where a corner then lies beside the axis follows from the line and that corner alone, so it is
  the same number in every triangle that has the corner, however it is rounded.
- The line passes an edge from `a` to `b` on the side that the sign of `a.x b.y - a.y b.x` says. The sign is exact, and it is
  the opposite one for the edge from `b` to `a`. So the two triangles of an edge, which run along it in opposite senses,
  put the line on opposite sides of it, or both on it.
- The line meets the triangle when no two of its three edges have opposite signs. The distance is the mean of the corners'
  own along the axis, weighted by the three numbers. A triangle that the line sees along its plane is not met.

There is no margin. A point in the plane of a face is held against the triangles that lie in it by the same rule, in the
face's two coordinates.

It asks that the two triangles hold the same numbers for the corners of their edge. Triangles that share corners in the
scene do. Where a region cuts them, each is cut by itself, and they still do, inside the cell:
- Whether a corner is inside, on a plane or outside follows from the corner, the plane and one tolerance for the whole
  scene, so both keep it or both lose it.
- The new corner on an edge is reckoned from the edge's two ends alone, always from the end inside to the end outside,
  whichever way the triangle runs along it.
- The planes of a region cut in one order, so the ends that a later plane finds on the edge are again the same in both.
  A triangle that lies in a face is not cut by that face's plane, and neither is an edge that it shares.

Two cases stay outside: triangles that touch without sharing corners, whose edges are two, and the line in a region's face
along which a surface goes on in the next cell. There the surface is in two cells, and a line that comes to the cut to a
rounding is judged by each cell with its own distance to the face.

**A line that leaves a surface meets the rest of the plane there.** A line meets a plane once, at one
point, and that point may hold several surfaces. Each lies just behind its own plane, so the surfaces
of a plane lie at two depths: those that face one way at one, those that face the other way at the
other. A box's bottom, facing down, lies above the floor's surface, facing up; a pegboard's back face,
facing the wall, lies in front of the wall's surface.

A line that has met a surface `h` at the point and goes on along `d` therefore finds
- the surfaces of that plane that face the other way than `h` and hold the point, AHEAD of it, when
  `d` points to the side `h` faces;
- nothing of the plane when `d` points to the other side.

It meets them at the point itself (the point lies in their triangle: a test of the point, no ray, no
offset), each once, and what it does there follows from that surface in turn. So:
- A line that passes an uncovered point of a partly covered surface, is transmitted or refracted by a
  dielectric, smooth or frosted, or crosses the boundary of a medium goes on to the surfaces ahead. A
  perforated board whose back face lies in the plane of the wall behind it shows the wall through its
  holes; the light that leaves a glass body's bottom face meets the floor under it, and the light the
  floor scatters up meets the glass.
- A line that is scattered or reflected into the front of `h` meets the surfaces that face the other
  way from outside (the underside of a glass body standing on a floor, the back of a perforated plate
  in front of the wall); one that turns toward the back meets nothing of the plane.
- A shadow line is the same: the surfaces it still owes are met in that order, a partly covered one
  with the weight `1 - a`, an opaque one ending it.
