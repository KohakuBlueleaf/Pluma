# 1. Scene

A scene is what every later stage starts from: surfaces with materials, a camera, a list of convex
regions that the cells will be made of, media, and sources with no geometry. The scene gives its
regions; nothing in the implementation cuts a scene into cells.

- **Surfaces**: triangles, each with a material and a flag `two_sided`. A closed mesh is one-sided
  with outward normals; its inside is opaque and black.
- **Materials**: the plainest is a Lambert reflector with albedo `rho` in [0, 1) per channel and an
  emitted radiance `Le` (zero for most), both constant on a triangle. A mirror, a base colour
  texture and the surfaces of glTF's material model (section 13) are the others.
- **Camera**: a pinhole, `width x height` pixels, one ray through each pixel's centre unless a
  sub-pixel lattice is asked for.
- **Regions**: convex polyhedra (1.1) with disjoint interiors, which may touch.
- **The empty space** is one more cell: the complement of the union of the regions. It owns
  no surface. A ray that leaves every region and meets no other goes to the **sink**: no light
  comes back but the environment's (4.1).
- **(A3)**: every surface point lies in a region. A scene with a surface in the empty space is
  refused at load.

## 1.1 A region is a convex polyhedron

A region about an object should lie as close to it as its planes allow, and a host's own cells are
whatever convex shapes it has. So a region is any convex polyhedron, and an oriented box (a centre,
three orthonormal axes, three half-extents) is only the plainest.

- A region is the intersection of half-spaces, given as a list of **faces**: a plane (an
  outward unit normal `n` and a point of it) and the face's own first axis `u`, a unit vector
  in the plane; the second is `v = n x u`. Nothing about a face refers to the world's axes.
- A face's polygon is its plane clipped by the region's other planes: convex, computed
  exactly at load. A plane that leaves no polygon of positive area bounds nothing, and a list
  of planes that encloses no volume is no region: both are refused at load, saying which.
- The scene gives the faces. Helpers build the usual shapes with their axes: a box (the six
  faces and the axes it always had), a prism over a convex polygon, a box with corners or
  edges cut by planes.
- Regions have disjoint interiors and touch where two faces lie in one plane with opposite
  normals. Two regions whose interiors intersect in a positive volume are refused where ownership
  is made, with an error that names both: every surface point has one owner, and the first of two
  is never taken.
- Ownership clips by the region's planes, and a cell's ray form enters and leaves by them. The
  contract's questions are the same for every shape.
- **Nothing may depend on the hand of a face's frame.** A face given by a plane has `v = n x u`, a
  right-handed frame. A box has its region's axes, and on its three faces whose normal is minus an
  axis those are a left-handed frame (`u x v = -n`). Direction squares are named in the face's own
  `u, v`, and what relates two faces (the hand-over's direction part, the table) carries real
  directions from one frame to the other and never assumes a turn.
- A box given by six planes is the same region as the box given as a box: the same planes, first
  axes, corners and bounding rectangles, its corners in the other turn on those three faces.

## 1.2 A scene file: glTF 2.0 and its regions file

A scene may be read from a glTF 2.0 file (`.gltf` with its buffers or data URIs, or `.glb`)
beside a regions file. glTF has no word for regions and cutting is not part of the algorithm, so a
file with no regions file is refused.

The regions file is the repository's own plain format, at the same path with the extension
`.regions`: boxes, oriented boxes and convex polyhedra, a camera, an environment, lamps, material
overrides (the header of `scene/gltf.hpp` lists the lines). An override line changes a material's
factor before the rules below are applied (the factor's name, the numbers); each applied override is
reported with the value it replaced.

**Geometry and camera.**

- The node tree of the default scene (TRS or matrix; a matrix of negative determinant turns
  the winding over so the front stays the side the file means), meshes' primitives of
  triangles, strips and fans, indices of any unsigned type, accessors of any component type.
  A triangle is two-sided where its material is `doubleSided`, one-sided otherwise. A closed
  one-sided primitive of outward normals (every directed edge between welded vertices has its
  reverse once, positive volume) is a closed mesh.
- The camera is the first perspective camera of the scene's nodes (forward its -Z, up its +Y);
  its vertical field of view is the file's and the horizontal one follows the picture's aspect.

**Materials.**
- *Colour and kind.* Metallic 0 with roughness 1 is a Lambert surface of rho the base colour;
  metallic 1 with roughness 0 a mirror of rho the base colour; metallic 1 with base colour 0 a
  surface that reflects nothing. The emitted radiance is the emissive factor times
  `KHR_materials_emissive_strength`. A channel of rho outside [0, 1) is refused, never clamped.
- *Opacity* (13.5): `alphaMode` (OPAQUE, MASK, BLEND; any other word refused), `alphaCutoff`
  (default 0.5), the base colour factor's alpha (the law's `factor`) and, where the material has a
  base colour texture, that texture's alpha channel (the law's `texture`: the scene texture of the
  colour).
- *The clear coat* (13.6), from KHR_materials_clearcoat: `clearcoatFactor` and
  `clearcoatRoughnessFactor` (default 0) and the two textures (`clearcoatTexture`,
  `clearcoatRoughnessTexture`; texCoord 0, no transform), none of it where the file leaves it out.
  The extension's own normal texture is refused by name.

**What is refused, and by whom.**
- *The scene's rules* (`validate_materials`, `scene/material_rules.hpp`) refuse an alpha factor,
  cutoff, coat factor or coat roughness outside [0, 1], a normal scale that is not finite and a
  texture index the scene lacks.
- *The stage* refuses what it cannot answer, by a sentence, and never drops it: the triangle kind and the
  reference tracer refuse a coat over a mirror or a dielectric. Opacity, the coat and normal maps are read by
  every stage, the reference tracer (`ControlTracer`) too (13.4, "The reference end").
- *The reader* refuses at load, by name: any other metallic or roughness, transmission, a texture
  slot other than the base colour's, the coat's and the normal map's, COLOR_0, morph targets,
  sparse accessors and an extension required that is not read.
- A node with a skin is refused too.
- What is read and not used (the occlusion texture, `ior` and volume factors of a surface that does
  not use them, an attribute no material needs) and what the file lists and is not applied
  (animations, a list of skins: the static state is read) is named in the load report.

**Normal maps.** The reader keeps a normal map as data and does not apply it.
- A material's `normalTexture` becomes `Material::normal`: the scene's texture, texCoord 0, no
  transform; its three channels `c / 255` taken as linear numbers and mapped by `2 c - 1`; the
  `scale` multiplies the mapped x and y before the vector is normalised.
- The file's NORMAL is the triangle's corner normals (`Triangle::normal`, the shading normals of
  13.4). Its TANGENT (xyz and the handedness `w = +1 or -1`) is the corner tangents
  (`Triangle::tangent`, `tangent_w`; all 0 where the file gave none, and `has_tangent()` says so).
- The reader refuses by name a tangent that is not a unit vector, a `w` that is not +1 or -1 and a
  tangent parallel to its corner's normal.

Where a triangle has a normal texture and no tangent, whoever applies the map derives the frame PER
TRIANGLE. With the corner positions `p0, p1, p2` and texture coordinates `(u, w) = (u, 1 - v)` (the
image's up: glTF's `v` runs down):

    e1 = p1 - p0,  e2 = p2 - p0,  (du1, dw1) = uv1 - uv0,  (du2, dw2) = uv2 - uv0
    r = 1 / (du1 dw2 - du2 dw1)
    T = (e1 dw2 - e2 dw1) r      the direction of increasing u
    B = (e2 du1 - e1 du2) r      the direction of the image's up

- The shading normal `N` is the interpolated corner normal where the triangle is smooth, else the
  triangle's.
- The tangent is `T` made orthogonal to `N` and normalised, `w = +1` if `cross(N, T) . B >= 0` and
  `-1` otherwise, and the bitangent is `w cross(N, T)` (glTF's rule).
- A triangle whose `du1 dw2 - du2 dw1` is 0 has no frame, and the map is not applied there (the
  surface's own normal).

## 1.3 Lamps with no geometry, and the sky

A scene may carry, beside its surfaces, sources that have no geometry of their own (data in
`scene/lamps.hpp`; `Scene::points`, `spots`, `directionals`, `sky`; the constant `environment` is
the special case of the sky). In the framework's definition (4.1, 5.3) a lamp without
geometry is a source of the EMPTY SPACE; the environment and a directional lamp are the object
beyond the face at infinity, a boundary value of the solve. Every number is radiometric, a channel
at a time, in the scene's units; nothing is converted by a luminous efficacy.

- **Point light** `{position, intensity I}`: power per steradian, the same in every direction.
  It lays the irradiance `I / r^2` on a surface at distance `r` that faces it (the surface's
  cosine is the event's); its power is `4 pi I`.
- **Spot light** `{position, axis, inner, outer, I}`: a point light of intensity `I a(cos t)`, `t`
  the angle to the unit `axis` (the way it points), with glTF's law `a(c) = s^2`, `s = clamp((c -
  cos outer) / (cos inner - cos outer), 0, 1)` (1 for `c` at least `cos inner` when the angles are
  equal); `0 <= inner <= outer <= pi`. Its power is `I 2 pi ((1 - cos inner) + (cos inner - cos
  outer) / 3)`.
- **Directional light** `{direction, E, half_angle}`: light travelling along the unit `direction`
  that lays the irradiance `E` on a surface perpendicular to it; the power through a disc of radius
  `R` across it is `E pi R^2` (`R` the scene's bounding sphere). `half_angle` 0 is a delta in
  direction (a sun at a point of the sky). Above 0 (radians, below `pi / 2`) it is a disc of
  uniform radiance `L = E / Omega` over the cap of half angle `half_angle` about `-direction`,
  `Omega = 2 pi (1 - cos half_angle)`: the perpendicular irradiance is still `E`, to a relative
  `sin^2(half_angle / 2)`. A
  tracer draws a direction uniform in the cap (density `1 / Omega`, radiance `L`); the front end's
  source of 5.3 holds both: the delta (`half_angle` 0) and the disc.
- **Sky** `{width, height, rgb}`: the radiance that reaches the scene from every direction, held as
  it is given (one radiance a pixel, constant over the pixel's solid angle), equirectangular:
  row `j` the polar angles `pi j / height` to `pi (j + 1) / height` from +y, column `i` the azimuths
  `2 pi i / width` to `2 pi (i + 1) / width` of `atan2(z, x)` in `[0, 2 pi)`, the value of a pixel
  the radiance seen looking ALONG a direction of the pixel. A scene has a sky map or a non-zero
  constant environment, not both.

**How a stage reads them** is the table of 5.3 (the lamp side's lines, the read's connection, the
sink's answer). A point light and a spot are delta sources, counted by connection only. A directional
light is a delta in direction. The constant environment and the sky answer a line that has left
every region with their radiance. A cell's own source never holds any of them: they are the empty
space's.

**What is refused.** `validate_lamps` (`scene/lamp_rules.hpp`) names the lamp and refuses a negative
or non-finite channel, a direction or an axis that is not a unit vector, a cone out of order, an
angular size outside `[0, pi / 2)`, a sky whose array is not `3 x width x height` or holds a negative
value, and a sky with a constant environment. Every tracer and front end reads every kind of lamp: none is dropped.

**In files.** The glTF reader reads KHR_lights_punctual: a light on a node, the node's place, its -Z
the direction; colour times intensity taken as the scene's intensity or irradiance as given; `range`
is read and not used. The regions file takes the lines `point`, `spot`, `directional` (1.2). The scene
kit's `point_room`, `spot_room`, `sun_room` (a window cut into a wall, the sun outside) and
`sky_room` (a sky map of 64 x 32 pixels with a sun glow) carry one kind each.
