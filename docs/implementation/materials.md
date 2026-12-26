# 13. The ray end's materials

The law of every material, written once as pure functions that the path tracer, the particles and the
cells ask: the medium, the metallic-roughness surface (13.1), smooth and frosted glass (13.2, 13.3),
shading normals (13.4), opacity (13.5), the clear coat (13.6) and normal maps (13.7).

## A homogeneous medium (fog)

Formulation 6.4: unscattered passage through a medium is a sharp branch, a scattering in it a
smoothing vertex. The medium is first the ray end's, the path tracer's (the control's) and the particles' that
share its walk: they are what the cell side of a medium (below) is held against.
The medium's law is a module of its own (`material/medium.hpp`), pure functions of the medium's
numbers that the path tracer and the cells ask.

- **What it is.** A medium fills one region of the scene (a region holds at most one). Its
  parameters, as the scene kit's documents give them: the **extinction** `sigma` (per unit length,
  one number for the three channels, so a free flight is one distance), the **albedo** `alpha`, a
  channel in `[0, 1)` (the share of a collision that scatters), and a **phase function of one
  parameter**. The documents do not name the law: it is taken to be the Henyey-Greenstein law of
  mean cosine `g` in `(-1, 1)`, `p(cos) = (1 - g^2) / (4 pi (1 + g^2 - 2 g cos)^(3/2))`, `cos`
  between the direction the line arrived along and the one it leaves along (it integrates to 1 over
  the sphere and its mean cosine is `g`).

  One more number, `Le`, a radiance a collision adds: the medium emits `sigma Le` per unit length,
  the emission rule below. `sigma` is content, not a parameter of the algorithm: a scene scaled by
  `s` has its extinctions divided by `s` (rule 0.2 holds). A surface inside a medium's region is
  walked as always: the path tracer needs no ownership.
- **The free flight.** A line carries the optical depth `tau` it may still travel before it
  scatters, drawn once for the line as `tau = -ln(1 - u)`, `u` keyed by (the path, the event, the
  purpose `flight`); its density is `exp(-tau)`, and in length `sigma exp(-sigma t)`. A medium
  crossed over a length `l` consumes `sigma l` of it; when `tau < sigma l` the line scatters at the
  distance `tau / sigma` from where it entered the medium's region (or started in it). The rest goes
  on to the next medium in order, past surfaces met and sharp branches: by the exponential law's
  lack of memory this is the free-flight law along the whole piecewise line.

  **A closed solid that transmits displaces the medium** (as in the cells, 7.1): the length `l` is
  what lies outside such solids, for the flight and for the transmittance alike. The tracer finds
  them along each segment by itself (`ControlTracer::in_solids`): the line is in a closed mesh after
  it met a surface of it from the front, until it meets one from behind; a mesh whose first surface
  ahead is met from behind holds the start; a solid in another counts by their union; the surfaces
  of the plane a line has just left are not crossed. A thin sheet is no closed mesh and displaces
  nothing.

  A line given no depth (a shadow line, the formulation's `transmit`) never scatters: each medium it
  crosses multiplies the weight of its passage by `exp(-sigma l)`. Unscattered passage is not a
  sharp event of the mark (next-event estimation sees through it with that weight), so the emission
  rule of section 11 is unchanged.
- **A scattering** is a smoothing event at a point inside the region where the flight ends;
  it has no normal and keeps the direction the line arrived along. Its weight (`rho`) is
  `alpha`: the new direction is drawn from `p` itself, about the arrival direction
  (`cos = (c + g (c^2 + 3) / 2 + g^2 c + g^3 (c^2 - 1) / 2) / (1 + g c)^2`, `c = 2 u - 1`, the
  classical inversion written without the division by `g`, so `g = 0` is the uniform sphere
  with no branch; the turn about the arrival direction is `2 pi` times a second number), so
  `f / density = alpha`. `1 - alpha` of the flux is absorbed in the medium. The walk's cut
  counts a scattering as an event, and the walk's largest albedo includes a medium's
  albedo when its extinction is above 0 (a medium that cannot scatter returns no event).
- **The event's law toward a direction** (what next-event estimation asks): `pi` times the
  density with which the event draws that direction, a Lambert side's cosine (not positive
  behind it), `pi p(cos)` for a scattering; the event returns `rho` times this over `pi`
  toward that direction.
- **The direct light at a scattering.** The same estimate as at a surface: a point uniform
  in the solid angle of an emitter chosen by area; its value is `alpha p(cos) (omega / P) Le
  T`, `T` the weight of the shadow line (the product of the transmittances of every medium
  it crosses from the point to the emitter, the scattering's own region included). At a
  surface event the same `T` multiplies the estimate (1 where the line crosses no medium).
- **The emission rule.** The medium's collision emits `Le` (a flight of density `sigma exp(-
  sigma t)` times `Le` is the emission `sigma Le` per unit length with its attenuation). No
  next-event estimate draws a medium, so it is counted wherever a line meets a collision,
  as a sharp surface's emission is (the emission rule of section 11 for surfaces is
  unchanged).
- **The particles** draw a flight for each segment, keyed by the particle and the event; at
  a scattering the flux takes `alpha` and `1 - alpha` of it is booked as absorbed in the
  medium's region (its crossings are the faces it passes). A particle's walk is the
  control's. Particles from an emitting medium are not built (refused).
- **Identities.** (a) The law (check `medium_law`): the phase function integrates to 1 and has mean
  cosine `g` by quadrature; the sampler's binned shares equal the integral of its density, its mean
  cosine is `g`, a drawn direction is a unit vector at the cosine drawn with a uniform turn; the
  free-flight sampler's mean is `1 / sigma`, its share beyond `l` is `exp(-sigma l)`, its binned
  shares are the density's integrals.

  (b) A medium of zero extinction: every picture is the same to the bit as the scene's without the
  medium.

  (c) The medium furnace: every surface and the medium return the share `rho` and emit `Le`; by the
  walk's own form every pixel is `Le (1 - rho^N) / (1 - rho)` to rounding, the camera outside the
  medium and inside it, and the furnace with the medium's albedo changed is not that value.

  (d) The particles' ledger: emitted = absorbed in surfaces + absorbed in the medium + sink + cut,
  and every region's net flux out is its emission less its absorption.

  (e) Next-event estimation and the walk's own form agree within their noise on a scene with fog
  (this holds `sample` against `response` and the free flight against the transmittance).
- **Scene.** `fog`: scene 1's room and a block of fog standing on the floor under the
  lamp, its own region (`sigma` 1.2, `alpha` 0.8, `g` 0.3), seen from the room's camera.

### The medium as a kind of cell of the front end

The medium kind (`frontend/medium/`) holds a convex region filled with the medium of the
paragraphs above and has one method that makes its unified cell (5.1). It takes the law from
`material/medium.hpp` (the flight, the transmittance, the phase function and its sampler, the
half-power solid angle of its lobe) and writes no formula of the law itself.

- **Geometry.** The region's faces with their own axes, polygons and position grid (a count
  `n` along the longest edge), the cell's `K`; nothing is blocked (the medium is no opaque
  content). The cell's own frame has the region's centre as origin and the world's axes.
- **The ray part.** A line that enters through a face, starts inside, or leaves an event of the cell
  flies the distance the law draws for its own key, its start and its direction (the exponential law
  again for every answer: by its lack of memory the draws of the cells and answers a line passes are
  the free flight of the whole line).

  If the flight ends before the region's face the answer is an EVENT at that point: no row (the
  medium is a rays-only cell), the handle holds the point and the direction the line arrived along
  (the point in three words, the direction as the octahedral map of the sphere in the fourth, each
  coordinate a signed 32-bit number: a unit vector's error is below `1e-9`), and the value `Le`
  times the line's weight where the medium emits; otherwise it is a PASS with the weight of the line
  (the chance of that is the transmittance, which is why the pass carries no factor).

  `kernel` toward a direction or a point is `alpha p(cos)` with the density `p(cos)` (the law's own,
  per steradian) and the segment that leaves the cell.

  `transmit` of a whole segment is the law's transmittance over the length of the part that lies in
  the region (the planes of its faces clip the segment, however far outside it starts or ends).
- **Which line is the line of the cell's row.** The formulation (6.4) calls a lobe sharp when its
  half-power solid angle is below a direction bin, `2 pi / K^2` for a cell of `K x K` squares; the
  half-power solid angle of the Henyey-Greenstein lobe, from the law, is `2 pi (1 - c)` with `c` the
  cosine at which `p` falls to half its peak (`4 pi` while it never does: `|g|` below 0.119).

  A lobe wider than a square (the isotropic phase function, `g = 0.3` at `K = 4`: 3.0 against 0.39)
  is smooth and an event has `n = 0` lines: the line of the cell's row (`i = 0`) is the phase
  function drawn about the arrival direction, with weight `alpha` and density `p`, and the kernel is
  given: what the connection stands for is that line, so its emission is counted by the connection
  and not again by the line.

  A lobe narrower than a square (`g = 0.9` at `K = 4`: 0.02; `g = -0.9`, a backward lobe, the same)
  is a sharp event: the whole phase function is one ray line (`n = 1`, `i = 0`, the same draw,
  weight `alpha`, density `p`), the line of the cell's row (`i = 1`) carries nothing, and no kernel
  is given (a connection would count again what the ray line meets).

  The rule is the formulation's and sits in the cell: the back end sees only `lines` and a kernel
  present or absent. A sharp lobe puts all scattered light into the KEPT block (the lobe keeps its
  direction through the cell), a smooth one only the unscattered passage; what scattered goes to the
  MIXED block.
- **The field part** is the framework's builder on the ray part: the cell declares that it
  gives the rays only, with `costs.max_event_lines` 1 for a sharp lobe and 0 for a smooth one.
- **Emission.** Where the medium emits (`Le` above 0) the value at an event is its emission and the
  cell has no source: the light the medium emits is met by lines (a collision), never put into the
  field and never drawn by a connection, so what it lights is dark in a solved field. The cells of a
  scene do not have this gap: the medium of a triangle region is in its cell's source (5.2, "The
  medium's emission").
- **Cases settled.** The draw of a flight is keyed by the line's key and its own start and
  direction, so that lines that carry one key (the probes of `legal()`) still draw their
  own flights. A line that starts on a face of the region and a line that leaves an event
  are the same question. The handle's direction is quantised (above); the point is exact.
- **Medium-cell comparisons** (the law is checked separately by `medium_law`): `legal()` on a thin,
  a default and a thick medium (optical depth 0.2, 1.8, 5 across the box), an isotropic one, a
  forward- and a backward-peaked one and a box with a corner cut off; the share of lines that pass
  is `exp(-sigma chord)` by the region's own planes; `transmit` of whole segments against a count of
  points inside; the cosines the event draws, binned, against the integral of the kernel's density
  (the law's density for a sharp lobe).

  The field part of the builder, 12 builds apart, against light particles walked analog in the
  region (the share leaving through each face, apart for what never scattered and what scattered:
  the standard error of a block is the spread of the builds, measured and not computed from the
  lines' number) and the KEPT block against the closed form, the mean of `exp(-sigma chord)` where
  the exit is that face.

  The emission a line meets against its closed form.

  Through the room (`apps/frontend/medium/fog_kind.cpp`): the rays-only picture against the path
  tracer's; and the pictures of the whole back end (the frame, then the read) at `e = 0` and `0.02`
  against the rays-only picture of the same cells, by blocks, for the default, the forward-peaked
  (`g = 0.9`) and the backward-peaked (`g = -0.9`) medium: a sharp lobe goes through the read as
  every other kind does (its ray lines go on as camera lines, one chain a line); at `e = inf` the
  forward- and backward-peaked pictures are within the noise, and the default medium's bare field
  has the bins' own deviation, which falls with the cells' bins (`n 3, K 2` to `n 6, K 4`).

## The surface model (a material's law)

The ray end (the control, the particles and the scenes with their reference pictures) holds every
material the goal names before the cells and the field hold it: without a reference nothing can be
judged.

A material has three parts. Its LAW is a set of pure functions of the material, the side met and two
directions (`material/`: evaluate, draw with its weight, the density; it depends on no cell, no
scene and no tracer). The control (a path tracer over one list of triangles) takes it from there,
with the direct light by both its forms combined as stated below, and the particles follow the same
walk. Its scenes have reference pictures made by the control. The cell side of a material is another
piece, behind the unified cell of section 5: the formula kind and the line-built kind hold the
materials of this section (12 names what is left out); the first kind of cell (`TriangleCell`,
`make_cells`) holds Lambert and mirror surfaces only and refuses a scene with another material or a
medium in words.

## 13.1 Rough surfaces (the metallic-roughness surface)

**The material.** `gltf` set: base colour `c` (in [0, 1) a channel), `metallic` `m` and
`roughness` `r` in [0, 1]. It does not emit (refused at load: an emitter is a Lambert
emitter). `alpha = max(r^2, alpha_min)`, `alpha_min` a truncation (1e-4): a lobe narrower
than that is drawn at `alpha_min`, a mirror is the sharp law of section 11.

**Its kind of event.** A lobe is not a finite set of branches, however narrow: the event is
SMOOTHING in the rule of section 11 (it resets the count of sharp events; emission met after
it is counted by its own next-event estimate).

**The law.** `n` the normal of the side met, `wo` toward the viewer, `wi` toward the light,
both above that side, `mu_o = n.wo`, `mu_i = n.wi`, `h = normalize(wo + wi)`, `x = wo.h`:

- `D(h) = alpha^2 / (pi ((n.h)^2 (alpha^2 - 1) + 1)^2)` (GGX) and `V = 1 / (2 (mu_i
  sqrt(mu_o^2 (1 - alpha^2) + alpha^2) + mu_o sqrt(mu_i^2 (1 - alpha^2) + alpha^2)))`
  (Smith's height-correlated visibility, `G2 / (4 mu_o mu_i)`, with `G2 = 1 / (1 + L_o +
  L_i)`, `L` Smith's Lambda, and `G1 = 1 / (1 + L)`); the denominator of `D` is EVALUATED as
  `q = alpha^2 (n.h)^2 + s^2` with `s^2` the squared length of the part of `h` perpendicular
  to `n` (`h - (n.h) n`, taken from the vector), the same number as `(n.h)^2 (alpha^2 - 1) + 1`
  in exact arithmetic, never as `1 - (n.h)^2`: for a lobe narrower than the type's step of
  `1 - c^2` (`alpha` below about 0.01 in single precision) that difference cancels and the
  density that is evaluated is no longer the law that the visible-normal draw samples. Every
  place that evaluates `D` (the metallic-roughness law, the clear coat's lobe, the frosted
  dielectric's reflection and transmission) is the one function `ggx::ggx_d(n, h, alpha^2)`;
- the Fresnel terms of Schlick, `F_m(x) = c + (1 - c)(1 - x)^5` (the metal lobe) and `F_d(x) =
  0.04 + 0.96 (1 - x)^5` (the dielectric layer over the base: index 1.5, the index enters with
  the smooth dielectric, 13.2);
- `f = D V (m F_m(x) + (1 - m) F_d(x))`, the single-scattering reflections;
- `+ K (m F_ms,m + (1 - m) F_ms,d)`, their multiple scattering (Kulla and Conty 2017), `K =
  (1 - A1(mu_o)) (1 - A1(mu_i)) / (pi (1 - A1_avg))`, `F_ms = F_avg^2 A1_avg / (1 - F_avg (1 -
  A1_avg))`, `F_avg = F0 + (1 - F0) / 21` (`F0 = c` of the metal, 0.04 of the dielectric);
- `+ (1 - m) c (1 - E(mu_o)) (1 - E(mu_i)) / (pi (1 - E_avg))`, the diffuse base under the
  dielectric layer: it takes what the layer leaves. `E(mu) = 0.04 (A1 - A5) + A5 + F_ms,d (1 -
  A1)` is the layer's directional albedo at `mu` (multiple scattering included), `E_avg` the
  same formed of the means below.

`A1(mu, r)` is the albedo of the single-scattering GGX lobe for `F = 1`, `integral D V mu_i
dwi = E[G2 / G1]` over the normals visible from `wo` (0 where the reflection falls below the
side), and `A5` the same weighted by `(1 - x)^5`; `A_avg` is the cosine-weighted mean `2
integral A mu d mu`. They are TABLES made once, at the first use: nodes `mu = (i / 47)^2`,
`r = (j / 47)^2` (48 x 48, dense where the lobes change fastest), each by a midpoint grid of
96 x 96 points of the square taken through the visible-normal map (Heitz 2018) to a
reflection; read bilinearly in the node coordinates `47 sqrt(mu)`, `47 sqrt(r)`; the means
are integrals of the interpolation in `mu` (exact: a piecewise linear function times `mu`)
and linear in `r`. A node at `mu = 0` has `G2 / G1 = 1`. Where `1 - A1_avg` or `1 - E_avg`
is 0 the term it divides is 0 (a lobe that loses nothing has nothing to restore).

**Why this law and not the appendix's literal mix.** The glTF appendix weights the diffuse term by
`1 - F(wo.h)` per direction; at a grazing view of a narrow lobe the reflection takes `F(mu_o)` of
the light near the mirror direction and the diffuse term, evaluated at its own half vector, is not
reduced by it: the literal mix returns 1.31 in a channel (plastic, roughness 0.15, `mu_o` 0.1,
brute-force quadrature of its own `f`), energy from nowhere. The law above is the coupling that
cannot: it is reciprocal (`K`, the coupling and the reflections are symmetric in `wo, wi`) and
passive, because its albedo is `m [E_ss,m + F_ms,m (1 - A1)] + (1 - m) [E + c (1 - E)]` with `E_ss,m
<= A1`, `F_ms <= 1` and `E <= 1`, hence at most 1 in every channel.

What survives the tables is their error: the specular term is exact and `E` is the tables'
quadrature and interpolation; the check bounds the albedo's excess above 1 and the closed form's
distance to the brute-force quadrature by one named threshold (`check_rough_tables`, 2e-3 absolute),
and measures them (no albedo of the grid is above 1: the largest is 0.996; the closed form is within
1.5e-3 of the quadrature).

**The law prepared.** What the law reads of the material and of the viewer alone (the layers'
constants, the viewer's albedos A1 and A5 at `mu_o`, the dielectric layer's `E` there and at the
means, the multiple scattering's and the diffuse base's factors of the viewer, the techniques'
shares at `mu_o`, `G1(mu_o)`, the scatter normaliser) is made ONCE for an event
(`rough_prepare(material, side, wo)`: `RoughPrepared`) and read by `rough_response` and
`rough_sample` for every direction of that event.

The plain signatures prepare and call the same overload (one implementation), and every value is the
one the formulas give, with the same operations in the same order and in the same precision: bit for
bit. The form lives with its event: nothing is kept across events.

**Drawing a direction.** Three techniques, one for each term of the law, each drawing by a density
proportional to its term:

- the reflections: the GGX normals visible from `wo`, reflected (density `p_s = G1(mu_o) D(h) /
  (4 mu_o)`); the term over `p_s` is `F G2 / G1`, at most 1 in a channel;
- the multiple scattering: its shape in `wi` is `(1 - A1(mu_i)) mu_i` (the rest of `K` and `F_ms`
  are constants of `wo`), so its density is `p_m = (1 - A1(mu_i)) mu_i / (pi N)`, `N =
  2 integral (1 - A1) mu d mu` through the table's own interpolation; the term over `p_m` is the constant
  `(1 - A1(mu_o)) F_ms N / (1 - A1_avg)`. It is drawn by inversion, exactly, not by a fit: in `s =
  sqrt(mu)` the tables are linear (read bilinearly in `47 sqrt(mu)`), the density in `s` is `4 (1 -
  A1) s^3` and its cumulative over an interval between two nodes is a quintic polynomial; the
  tables carry the cumulative at every node (a 48 x 48 array made with them, blended in roughness as
  `A1` is), the interval is found by bisection over the 48 nodes and the position in it by Newton
  steps held in the interval's bracket, then `mu = s^2`; the azimuth is uniform. `N` over `1 -
  A1_avg` is within 6e-3 of 1 over roughness 0.05 to 1 (the mean of `K` is the integral of the
  interpolation as linear in `mu`, a little different from the one the tables are read by: the
  response keeps it, the draw uses its own `N`, and the draw's weight carries the ratio);
- the diffuse base: the cosine (`mu_i / pi`); the term over it is `c (1 - E(mu_o))(1 - E(mu_i)) /
  (1 - E_avg)`, at most `c (1 - E(mu_o)) / (1 - E_avg)` in a channel.

The shares `P_s, P_m, P_d` are the albedos of the three terms at `mu_o` (the channel means: `m (c
(A1 - A5) + A5) + (1 - m)(0.04 (A1 - A5) + A5)`; `(1 - A1)(m F_ms,m + (1 - m) F_ms,d)`; `(1 - m) c
(1 - E)`) over their sum (`P_s = 1` when all are 0; `P_m = 0` where `A1_avg = 1`, which has no
multiple-scattering term). The density is the mixture's, `p = P_s p_s + P_m p_m + P_d mu_i / pi`,
the weight `f mu_i / p`, 0 where the draw falls below the side. One keyed number decides the
technique (purpose `LOBE`), the two of the direction are the technique's (the inversion takes the
first), the two of a Lambert surface are unchanged. Where the law is drawn whole for an event of the
formula kind (`WholeLineFn`) the first number decides the technique too and goes on within its
interval: of `N` draws whose first numbers are laid evenly each technique then gets `N P_t` to
within one, by no chance.

*The weight is bounded.* Each term is at most `B_t p_t` (the three bounds above: `B_s = 1`, `B_m =
(1 - A1(mu_o)) F_ms N / (1 - A1_avg)`, `B_d = c (1 - E(mu_o)) / (1 - E_avg)`, the largest channel),
so `f mu_i / p <= sum B_t p_t / sum P_t p_t <= max_t B_t / P_t` (a mediant), a number of `mu_o` and
the material, `rough_weight_bound`. A term with share 0 has no `f` (its albedo is the share). The
bound is tight where one technique carries nearly all (a metal: about 1 / albedo-share, near 1); it
is large where a technique carries little and its term is not constant (a plastic at normal
incidence: `1 / P_s`, 25 and more, the reflections' Fresnel factor reaching 1 only at `wo . h` near
0, which a draw seldom meets: measured 1.1). Measured (check `rough_law`; largest weight over the
mean weight; first number: the multiple scattering drawn by the cosine, 2^21 draws a case; second:
by its own density, as above, 2^18 draws), grey metal 0.9, metallic 1:

| roughness | cos_o 0.05 | cos_o 0.2 | cos_o 0.5 | cos_o 1 |
| --- | --- | --- | --- | --- |
| 0.05 | 189 / 1.00 | 36 / 1.02 | 2.7 / 1.01 | 1.00 / 1.00 |
| 0.10 | 120 / 1.02 | 22 / 1.01 | 6.7 / 1.01 | 1.00 / 1.00 |
| 0.15 | 35 / 1.07 | 19 / 1.01 | 4.1 / 1.01 | 1.00 / 1.00 |
| 0.20 | 12 / 1.10 | 9.9 / 1.02 | 5.0 / 1.01 | 1.00 / 1.00 |
| 0.25 | 4.3 / 1.10 | 5.0 / 1.04 | 3.3 / 1.01 | 1.13 / 1.00 |
| 0.50 | 1.1 / 1.06 | 1.2 / 1.15 | 1.2 / 1.15 | 1.08 / 1.09 |

and the largest weight over its bound is below 1 in every case of the check (4 materials, 7
roughnesses 0.05 to 1, 4 cosines; largest 0.998). What does not move: `f` (the response is the same
code: reciprocity 5.5e-15, the albedo grid's closed form against the quadrature 1.46e-3) and the
density's integral (the check of the sampler against its density, below).

**The direct light at such an event: both forms, combined.** Next-event estimation draws a point
uniform in the solid angle its emitter subtends (section 7), density `p_l = P(emitter) / Omega`; the
walk draws `wi` by the mixture, density `p`.

A narrow lobe under a wide lamp is estimated well by the walk, a wide lobe under a small lamp by
next-event estimation; the two are combined by multiple importance sampling with the power heuristic
(Veach 1997): the emitter point of next-event estimation adds `f mu_i Le / p_l` times `w_l = p_l^2 /
(p_l^2 + p^2)`, `p` the mixture's density at that direction; the emitter met by the walk's own next
line with no sharp surface between adds its weight times `Le` times `w_b = p^2 / (p_l^2 + p^2)`,
`p_l` that emitter's density seen from the event (the triangle's share of the emitters' area over
its solid angle there). `w_l + w_b = 1` for every direction both can draw, so the sum equals each
alone in expectation: next-event estimation alone (`w_l = 1`, the walk's hit not counted) and the
walk's own form (every emission met counted, no point drawn).

A path cut after `N` events still follows the line leaving its last event for that hit, so that the
combined form holds the same classes as next-event estimation alone. A Lambert event keeps
next-event estimation alone (nothing moves where there is no rough surface); an emitter met after a
sharp surface counts whole, as before.

**The control and the particles.** The control draws and weighs by the law and combines the direct
light as above; the walk's cut takes the largest albedo of the law (its closed form's largest over a
grid of cosines) as a Lambert surface's `rho_max`; the cut that follows is the one of section 7
("The walk's cut").

A light particle follows the same walk: at a rough event the direction is drawn by the mixture with
the arriving direction as `wo` (the law is reciprocal) and the flux is multiplied by the weight; the
light tracer of the caustic's truth connects a particle at such an event to the pinhole with the
law's `f` for (toward the eye, toward where the particle came from).

**Identities (law check `rough_law`; property program `rough_control`).**
- the law: reciprocity to rounding; the albedo at most 1 in every channel over a grid of
  roughness (0.05 to 1), metallic (0, 0.5, 1), a bright and a coloured base and `mu_o` (0.05
  to 1), by brute-force quadrature where its grid resolves the lobe and by the sampler's draws
  everywhere, the draws' albedo equal to the quadrature's within 4 standard errors; the
  sampler's draws follow the density they report (two moments, a histogram of nine polar by
  eight azimuthal cells, the integral of the density against the share of draws that fall below
  the surface); the literal mix's excess is printed as a row;
- the control: a ball of a rough material in a room whose every surface emits 1 and reflects
  nothing shows `A(wo)` at each pixel (the quadrature's, at the facet) by each of the three
  forms of the direct light; on two scenes with lamps from large to small and lobes from wide
  to narrow the three forms agree within their standard errors on the light of the paths of at
  most three events before the emitter.

**Scenes.** A row of balls by roughness, metal and plastic, in a room (a wide ceiling lamp and a
small bright one); the glossy case of the fault page: a gold ball (metal, roughness 0.2) under a
ceiling lamp, its highlight, beside a mirror ball and a diffuse ball.

## 13.2 The smooth dielectric (glass)

**The material.** `gltf` set with `transmission` 1, `roughness` 0 and `metallic` 0: base colour
`c` in [0, 1), `ior` `n` (glTF's default 1.5), and a volume `attenuation` `sigma` (per unit
length a channel, `-ln(c_att) / d` of the volume extension, 0 for none). It does not emit. Its
surface is a closed mesh with outward normals: the front side is the outside (index 1), the
back side the inside (index `n`); a transmitting surface of any other kind (transmission below
1, a rough one, an open sheet) is refused by the control in words until it is built
(13.3 for the rough one).

**Its kind of event.** SHARP in the rule of section 11: a finite set of branches. A line that
meets it follows ONE branch, drawn (below), counts one sharp event, and goes on to the next
event of its line; the chain is cut at its `(N + 1)`-th sharp event as section 11 says, `N`
for the largest weight a branch carries (the crossing colour `sqrt(c)`, for the glass: a chain
of reflections carries 1 and ends by the probability of the reflection, which falls with every
internal reflection except beyond the critical angle, where it is 1 and the chain is the cut's).

**The law.** For a line arriving along `d` at a side of normal `n` (facing the line) with the
indices `n_i` (the side it comes from) and `n_t`: `eta = n_t / n_i`, `cos_i = -d.n`,
`sin_t^2 = (1 - cos_i^2) / eta^2`. Beyond the critical angle (`sin_t^2 > 1`) the whole is
reflected, `F = 1`. Else `cos_t = sqrt(1 - sin_t^2)` and the exact unpolarised Fresnel term is
`F = (r_s^2 + r_p^2) / 2`, `r_s = (n_i cos_i - n_t cos_t) / (n_i cos_i + n_t cos_t)`, `r_p =
(n_t cos_i - n_i cos_t) / (n_t cos_i + n_i cos_t)`. The reflected direction is `d - 2 (d.n) n`,
the refracted `d / eta + (cos_i / eta - cos_t) n` (Snell's law). `F` is reciprocal in the sense
that the term of the refracted line seen from the other side is the same: `F(cos_t, 1 / eta) =
F(cos_i, eta)`, and `F + T = 1` with `T` the transmitted share by the flux of the amplitude
coefficients (`T_s = n_t cos_t t_s^2 / (n_i cos_i)`, likewise `T_p`).

**The branches.** A reflection is drawn with probability `F` and carries 1 (a reflection is
untinted); a refraction with probability `1 - F` and carries `sqrt(c)` (the base colour's
square root at each crossing of a body: a body takes `c` once, in and out) times the factor
of radiance across a refraction, `(n_i / n_t)^2` for a line that carries radiance toward the
camera (the radiance divided by the square of the index is the invariant: a line that enters
and leaves a body has taken 1). One keyed number draws the branch (purpose `BRANCH`); a passage
that meets several glass surfaces draws the next numbers from the first by the same hash.
A light particle follows the same branches with the flux form, which has no factor of the
index.

**Inside.** A line that has entered a body is inside it until it leaves by a refraction;
over each of its segments inside it takes the Beer-Lambert factor `exp(-sigma l)` of the
body's volume (a glass reflected from inside stays inside). In the cells the same factor is taken
over the WHOLE path inside the body, cell after cell: a line inside the body (it entered by a face
at a point of the body's cross-section there, or left a transmitting surface toward its inside)
takes `exp(-sigma l)` for its path `l` in the cell when it passes out by a face, and the surface
it meets takes it for the path since it entered or started in that cell.

**The direct light.** A shadow ray does not pass a sharp surface (section 11): the light that a
glass body carries to a smoothing event is found by the line that leaves that event and passes
the glass to the emitter, and counts whole (an emitter met after a sharp surface counts
whole): the bright spot below a glass ball under a lamp is such a caustic, noisy by its
nature. The truth of the family `L S+ D` (the light tracer of the caustic) follows the same
branches.

**The budget of a trapped line.** Total internal reflection carries weight exactly 1, so no
albedo bound ends a line trapped between the flat faces of a body, and none is invented: no
absorption is added to make it converge. The chain inside a body ends after a work budget, the
numerics' `glass_chain_budget` (a number of consecutive events of a transmitting body's surfaces in
one cell; a work budget, not a physical bound): the cell answers ENDED with `Answer::unresolved`, the
weight the line still carries. A stage books it in its own ledger entry `unresolved` (flux: not
absorbed, not cut, not lost) and counts the lines ended so; the reads count them too. A picture
or a table that has unresolved lines says how many, and the flux they hold bounds what they could
add.

**Cases settled.** (1) A body whose faces are flat traps the line that enters it near the silhouette
(it meets the faces inside past the critical angle, again and again): a smooth ball never does; such
a ball's judged pixels are those met at a cosine of 0.5 or more, and shading normals (13.4) remove
the trapping.

(2) A smooth dielectric on a surface in the plane of one of its faces: in the control a line that
leaves the face goes on to meet the surfaces of that plane that face the other way and hold the
point (section 2), so the light that leaves a slab's bottom face meets the floor beneath it and the
light the floor scatters up meets the slab; the cells' side does not hold it (a cell skips the
plane), and a scene for the cells keeps the two apart (a ball touches its floor in a point only).

(3) The particles' ledger books the flux cut at the walk's cut in the region where it stands (a line
trapped in a flat-faced body), so that a region's flux out less in equals its emitted less absorbed
less cut; a line that leaves a surface lying in a face of its region goes inward without leaving the
region.

**Identities and comparisons (law check `glass_law`; property programs `glass_control` and
`particles_ledger_glass`).**
- the law: `F` against an independent computation by the amplitude coefficients, `F + T = 1`,
  `F(cos_t, 1 / eta) = F(cos_i, eta)` and `F = 1` beyond the critical angle; the refracted
  direction obeys Snell's law and is a unit vector; the branch frequencies of the drawn
  branches equal `F`.
- the glass furnace: a clear glass ball in a room whose every surface emits 1 and reflects
  nothing shows at each of its pixels `F + (1 - F) c` (every line that enters leaves, however
  many internal reflections lie between, and the factors of the index cancel), with `F` the
  term at the pixel's facet; a slab of attenuating glass facing the camera shows at each
  pixel it covers `F + (1 - F)^2 c T / (1 - F T)`, `T = exp(-sigma d / cos_t)` (`d` the
  thickness): the series of its internal reflections, `F` the same at both faces. A pixel's
  own standard error holds on the whole (rms z below 1.25, no channel beyond 5).
- the three forms of the direct light agree on a scene with glass in it (the light that
  passes the glass is the walk's whichever form).
- a reference comparison for caustics: the family `L S+ D E` through the glass ball by the estimator, on a
  picture 12 times finer (the faceted ball's caustic has structure that 6 x 6 lines of a
  pixel miss), against the light tracer: the totals and the pixels within their errors.
- the particles' ledger closes with glass in the room (a ball, a slab).

**Scenes.** A glass ball under a ceiling lamp, the bright spot on the floor below it, in the room
with a diffuse ball beside it; a slab of tinted glass standing before a red and a green box.

## 13.3 The frosted dielectric (rough glass)

**The material.** `gltf` set with `transmission` 1, `metallic` 0 and `roughness` above 0 (at
0 it is the smooth dielectric of 13.2): base colour `c`, index `n`, volume `sigma`, the body a
closed mesh as in 13.2 (the front the outside, index 1; the back the inside, index `n`).
`alpha = max(r^2, alpha_min)` as in 13.1.

**Its kind of event.** SMOOTHING (a lobe, however narrow): a line that meets it ends its passage
there, and next-event estimation and the walk's own next line share the direct light by the
power heuristic of 13.1, now over both sides of the surface. A line meets the surface from
either side; from behind it is inside the body.

**The law.** One microfacet normal `h` at a time, with the exact Fresnel term `F(wo.h)` of the
two indices (`n_o` of the side `wo` is on, `n_t` of the other), the distribution `D`, Smith's
masking and the visibility of 13.1; `wo` toward the viewer, `wi` toward the light.
- Reflection (`wi` on the side of `wo`): `h = normalize(wo + wi)`, `f_r = F D G2 / (4 |n.wo|
  |n.wi|)`, untinted; density `F G1(wo) D / (4 n.wo)`.
- Transmission (`wi` on the other side): the generalised half vector `h = +- (n_o wo + n_t wi) /
  |..|` taken to the side of the normal, which must have `wo.h > 0` and `wi.h < 0` and `F < 1`
  (past the critical angle of that microfacet there is no transmission); with `v = n_o wo + n_t
  wi` (Walter et al. 2007)

      f_t = |wi.h| |wo.h| / (|n.wo| |n.wi|) (1 - F) D G2 k / |v|^2 x sqrt(c),
      k = n_o^2 (radiance) or n_t^2 (flux),

  density `(1 - F) G1(wo) (wo.h) D / (n.wo) x n_t^2 |wi.h| / |v|^2`. `k` is the form: a
  line that carries radiance takes the factor of the refraction in `f`, a particle (flux) does
  not; the two are one law, `f_radiance / n_o^2 = f_flux / n_t^2`, and `f` is reciprocal in the
  form `f(wo, wi) / n_o^2 = f(wi, wo) / n_t^2` across the surface and symmetric for a
  reflection.
- The law is single scattering: its albedo (the flux form, `integral f |cos| dwi` over both
  sides) is the mean over the visible normals of `(F + (1 - F) sqrt(c)) G2 / G1`, at most 1,
  and what the microfacets shadow is lost, as the surface model's own quadrature of a white
  body of index 1.5 has it (cosine means 0.972, 0.952, 0.887, 0.798 at roughness 0.5, 0.6, 0.8,
  1). Nothing makes it up.
- the budget of the formula kind (5.1, THE BUDGET of a lobe): the albedo above at the arrival, split into
  its reflection `R(mu_o) = mean F G2 / G1` and its refraction `T(mu_o) = mean (1 - F) G2 / G1` (the
  draws that fall on the wrong side are 0), tables over the cosine made once for each roughness, index
  and side of a material from the law's own sampler (`rough_dielectric_budget`); the line's budget is
  `volume (R + T x the form's factor (n_o / n_t)^2 for radiance, 1 for flux x sqrt(c))`, times the coverage.

**Drawing a direction.** The normals visible from `wo` (Heitz 2018), then the reflection with
probability `F(wo.h)` or the refraction: the weight is `G2 / G1` (reflection) or `sqrt(c)
(n_o / n_t)^2 G2 / G1` (transmission, radiance; without the factor of the index for flux), 0
where the draw lies on the wrong side (a reflection below the surface or a transmission above it
has no lobe in the density). The density is the one above, whichever lobe drew it.

**Inside the body.** A line that meets the surface from behind has travelled inside the body
since its last event: it takes the Beer-Lambert factor `exp(-sigma l)` of that segment (a smooth
glass takes it the same way). The line's weight carries the factors of the index of each
crossing; a body entered and left has taken 1.

**The direct light.** At an event of this surface next-event estimation draws a point of an
emitter on either side of the surface: the cosine is the one against the facing normal, `f`
the law's, the density the law's, and the shadow line starts on the surface and goes into the
body if the point lies below it, where the body's own other surface is the first event and blocks
it (the light through a body is found at the events of its two faces and by the walk). A
Lambert surface's rule and a metal's are unchanged.

**Cases settled.** (1) A flat-faced ball is judged as in 13.2 (the furnace's pixels met at a
cosine of 0.5 or more). (2) The surface model's cosine mean at roughness 0.3 (0.977) does not
follow its own sequence (0.005 below that at 0.5, then 0.020 at 0.6): the quadrature and the
draws of the law give 0.992 there; printed, not judged. (3) A line with a transmission that
leaves the body at a grazing angle is lost to the microfacets' shadowing as the law has it.

**Identities (law check `frosted_law`; property programs `frosted_control` and `particles_ledger_glass`).**
- the law: reciprocity in the radiance form to rounding at 13,824 pairs (a reflection
  symmetric); the flux albedo at most 1 in every case of roughness 0.3, 0.6, 1, viewer
  outside and inside, cosines 0.3 to 1; the draws' albedo equal to the quadrature's within 4
  standard errors; the histogram of the drawn directions over the whole sphere (nine polar by
  eight azimuthal cells in each hemisphere) equal to the density's mass in each cell within 4.5
  standard errors of a count; the density integrates to 1 less the draws of the wrong side;
  the cosine mean outside against the surface model's quadrature (0.972, 0.952, 0.887, 0.798).
- the furnace: a frosted ball in the room whose every surface emits 1 shows, as the roughness
  falls (0.1, 0.05, 0.02), the smooth value `F + (1 - F) c` (mean over the pixels within 1e-3 of
  it), and below it, by the loss of the law, as it rises (0.3, 0.6: 0.971 and 0.716 of it), no
  pixel above 1.
- the three forms of the direct light agree on a frosted slab before a red box and a green
  ball (the light through the frosted glass is found by next-event estimation at its two
  faces and by the walk).
- the particles' ledger closes with frosted glass in the room.

**Scenes.** Three frosted balls (roughness 0.1, 0.3, 0.6) before a red box and a green ball under
a ceiling panel; a frosted slab before the same box and ball.

## 13.4 Shading normals (smooth-shaded meshes, normal maps)

**The data.** A surface point may carry a shading normal `n_s`: from vertex normals (a triangle's `normal`:
`n_s = normalize(w_0 n_0 + w_1 n_1 + w_2 n_2)`, `w` the barycentric weights; a mesh gets them from
`smooth_shade`, the average of the area-weighted face normals around a vertex within a crease angle of the
face: a ball's all, a cylinder's side but not its caps) or from a normal map (13.7, which carries the
interpolated normal through the texture). A flat triangle with no map has none, and its behaviour is
unchanged to the bit.

**What the geometry decides and what the lobes take.** The geometric normal decides the side (front or back,
inside or outside), the hits and every offset-free rule of the earlier sections; the lobes (their cosines,
their sampling, the Fresnel angles) take the normals below, all turned to the geometric normal's side, `n_g`
the one facing the line, `wo` the direction toward the viewer. This is the standard shading-normal rule: the
base law is evaluated about the shading normal, as for any renderer.
- The diffuse normal `n_d`: `n_s` turned to `n_g`'s side; where the viewer lies below its horizon (`wo . n_s <
  0` with `wo . n_g > 0`: the silhouette of a smooth mesh) bent toward the viewer in their plane until the
  viewer is `b` above the horizon, `n_d = b wo + sqrt(1 - b^2) q`, `q` the unit vector orthogonal to
  `wo` in the plane of `wo` and `n_s`, on `n_s`'s side; `b` is the numerics' `shading_bend_cosine` (0.01).
- The glossy normal `n_l`: `n_d` raised where the mirror reflection `R = 2 (n.wo) n - wo` of the viewer would
  leave below the geometric surface by less than `t = min(f wo.n_g, h)` (`R . n_g < t`; `f` the numerics'
  `shading_raise_fraction` (0.9), `h` its `shading_raise_height` (0.01)): rotated toward
  `n_g`, in their plane, just far enough that `R' . n_g = t`. With `X` the unit part of `n_d` across `n_g`,
  `I_x = wo . X`, `I_z = wo . n_g`, `a = I_x^2 + I_z^2`, `b = 2 (a + I_z t)`, `c = (I_z + t)^2`: `n' = N_x X +
  N_z n_g`, `N_z^2 = (b - sqrt(b^2 - 4 a c)) / (4 a)` for `I_x >= 0` (plus for `I_x < 0`), `N_x = sqrt(1 -
  N_z^2)`.
A Lambert surface with no clear coat takes `n_d`; every other law takes `n_l`: a mirror, a smooth dielectric
(its reflection and refraction about `n_l`), a metal, the metallic-roughness law as a whole (its diffuse base
too: one normal for the law), both lobes of a frosted dielectric, and a clear coat with its base (one normal
for the law, 13.6). The cosine of a lobe, in a weight or a kernel, is taken against that normal.

**The rule for a direction.** A direction `w` that the lobe puts on one side of the surface (`w . n_lobe` of
one sign) while it lies on the other side of the geometric surface (`w . n_g` of the other) is dropped,
wherever it comes from: a drawn continuation or a branch (a mirror's, a glass's reflection or refraction)
ends the path (the line is absorbed; a particle's flux is booked absorbed), a point of an emitter that
next-event estimation draws gives nothing, a kernel toward it is 0. This keeps light from leaking through a
surface the geometry does not open and from lighting a front from an emitter behind it. What it costs is
darkening: nothing is made. For a Lambert surface the lobe's cosine-weighted share that falls below the
geometric surface when the two normals make the angle `tau` is `(1 - cos tau) / 2`, so a smooth-shaded Lambert
ball in a room that emits 1 and reflects nothing shows `rho (1 + cos tau) / 2` at a pixel whose viewer lies
above the shading horizon, and `rho` as the mesh is refined (`tau` falls with the facet's angle); a mirror ball
shows `k` at every pixel, silhouette included, because the raised normal keeps the reflection above the
surface; and a smooth-shaded ball of glass has no total reflection trapped between facets.

**Energy.** Every line carries the base law's own weight (`rho` for a Lambert surface, the
metallic-roughness law's, the Fresnel branches'), at most its bound, and a direction the rule drops
carries 0, so a line never carries more than arrives and no clamp is needed; the kernel is the
expectation of the line of the cell's row (the base law's cosine about the same normal), so lines
and kernel are one law. The law is not reciprocal where the shading normal is tilted (the rule
depends on the viewer's side); the energy rule is what is kept.

**The same in the cell.** The triangle kind takes the rule at a point with a shading normal (a smooth triangle,
a normal map): the lines and the kernel of Lambert, mirror, metallic-roughness, clear-coated and transmitting
surfaces are the base law's about `n_d` or `n_l`, the dropped direction has weight 0 and no kernel. The
path tracer calls the same functions (`material/shading`: `shading_normals`, `raised_normal`, `same_side`).

**Identities (law check `shading_law`; property programs `shading_control` and `particles_ledger_rough`).**
- the law: `raised_normal` unit, `R' . n_g = t` where it acts and the identity where it does not, never farther
  from `n_g` than the normal it raises; the bend puts the viewer at `shading_bend_cosine`.
- the furnace: the smooth-shaded Lambert ball shows `rho (1 + cos tau) / 2` per pixel (the angle from the
  interpolated normal at the hit), its mean falling toward `rho` as the facets shrink (8 x 16, 16 x 32, 32 x 64
  facets) and no pixel above `rho`; the mirror ball `k` at every pixel; the smooth-shaded glass ball the smooth
  value `F + (1 - F) c` at the pixels met at a cosine of 0.5 or more, where the flat-faced ball traps and
  misses it.
- the three forms of the direct light agree on a scene of a smooth-shaded Lambert ball and cylinder and a
  smooth-shaded rough ball (the rule of the dropped direction is the same in sampling and in next-event
  estimation).
- the particles' ledger closes with the dropped flux booked absorbed.
- a flat-faced scene's picture is bit-identical to the one before.

**Scenes.** `shading_normals`: a coarse smooth-shaded ball (12 x 24 facets), a smooth-shaded cylinder (24
sides) and a smooth-shaded rough ball in the room, and `shading_normals_flat`, the same meshes with their flat
normals (the picture beside it); the balls of the scenes of 13.1 to 13.3 are smooth-shaded; `shaded_furnace`
is the furnace room with a ball of chosen facets and material.

## 13.5 Opacity (alpha masked and blended surfaces)

**The material.** Any surface of a material with `alphaMode` MASK or BLEND (glTF 2.0): the alpha of
its base colour at a point is `alpha = factor x texture alpha` (the base colour factor's alpha
times the alpha channel of the base colour texture, linear, filtered as the colour is; 1 where
there is none). `cutoff` (default 0.5) belongs to MASK. A material of alphaMode OPAQUE (the
default) has coverage 1 everywhere and is every other section's.

**The law.** A surface point is THERE with a coverage `a`: MASK `a = 1` where `alpha >= cutoff`,
else 0; BLEND `a = alpha` (clamped to [0, 1]); OPAQUE `a = 1`.

What `a` means: the fraction of the area around the point, below the scale of a piece, that the
surface covers: a line that arrives meets the covering part with probability `a` and the empty part
with probability `1 - a`, and a line that meets the empty part goes on as if nothing were there. The
operator of the surface is therefore the sum of two: the surface's own response times `a`, and the
pass, the identity along the line, times `1 - a`. Energy: the two parts carry `a` and `1 - a` of the
arriving weight; the surface's own part is the surface's own (at most 1 per column, as without
opacity), so a column of the whole sums to at most `a x (the surface's) + (1 - a)`, at most 1.

Emission is the surface's and is covered the same way: a emitted radiance `a Le`. Both sides of the
surface are met (a partly covered one-sided surface is covered from behind too: the back of the
covering part absorbs as the back of every one-sided surface does, the empty part goes on). Not
here: a coverage that varies inside a piece (it is the texture's at the point the line meets),
MASK's anti-aliasing (coverage by area at the scale of a texel).

**In the control** a line that passes an uncovered point of a partly covered surface CROSSES its
plane: the surfaces of that plane that face the other way and hold the point lie ahead of it
(section 2: a pegboard's back face lies in the plane of the wall behind it: through a hole the line
meets the wall, and the light the wall scatters into the room meets the board's back face where it
is partly covered). A shadow line is stopped by an opaque one of them.

**Its kind of event** (5.4): the surface's own event with every weight (its ray lines, its line of
the cell's row, its kernel, its emission) times `a`, plus ONE ray line that goes on straight, weight
`1 - a`, and no kernel for it

The pass line leaves in the line's own direction, bit for bit: the event's handle keeps the arriving
direction whole, its three components as given, for a surface that passes straight, not on the 2^-31
fixed point of the other handles; a direction rebuilt within rounding would be a turn to the walk,
which would then count the emission its connection had already taken. Where `a = 0` the cell goes on
as if the surface were not there (no event).

A shadow segment that crosses the surface is multiplied by `1 - a` (and by 0 where the surface is
opaque). The field part is the framework's: the straight light is KEPT. The coverage `a` is a
function of the point met (the texture at the point), never drawn: no number is spent on it.

**A line that does not come away** (the realisation on the card). Where two masked sheets of
different planes cross at one point and both are uncovered there, a line leaves out only the plane
it passed last, so it meets the two in turn at steps below the rounding of its position and never
ends. A line that has passed `uncovered_in_a_row` (5000) uncovered points in a row is therefore
ended as absorbed, and its weight is booked in the batch's cut, which is printed with every picture;
without crossing sheets no line comes near that count.

## 13.6 The clear coat (KHR_materials_clearcoat)

**The material.** A surface of any of the laws of this document with a clear coat: a dielectric
layer of index 1.5 over it, of `factor` `k` and `roughness` `r_c` in [0, 1] (each a factor times
the red or green channel of its texture: the extension's two textures), `k = 0` no coat. The
coat's normal is the surface's.

**The law.** With `f_b(wo, wi)` the base surface's response (Lambert's `rho / pi`, or the law of
13.1), `h = normalize(wo + wi)`, `F_c(x) = 0.04 + 0.96 (1 - x)^5` and the coat's own GGX of `alpha_c =
max(r_c^2, alpha_min)` (13.1's distribution, visibility and masking), the extension layers the coat
over the base as

    f_ext(wo, wi) = f_b(wo, wi) (1 - k F_c(wo.h)) + k F_c(wo.h) D_c V_c

the coat's specular lobe times its factor, and the base beneath it attenuated by what the coat
reflects at the half vector. It is reciprocal, but it CREATES LIGHT at grazing: the attenuation is
the Fresnel term of the half vector, not the coat's albedo toward the viewer, so a white Lambert
base under a coat of `k = 1` and roughness 0.3 has the albedo 1.325 at the cosine 0.05 (measured,
check `clearcoat_law`). A cell with a column above 1 is not a legal operator (5.1), so this
document's law replaces the attenuation by the largest one that is symmetric in the two directions
and cannot create light:

    f(wo, wi) = f_b(wo, wi) (1 - k max(E_c(mu_o), E_c(mu_i))) + k F_c(wo.h) D_c V_c

with `mu` the cosines against the normal and `E_c(mu) = 0.04 A1 + 0.96 A5` the albedo of the coat's
single-scattering lobe for `k = 1` (the tables of 13.1 at the coat's roughness: `A1` the GGX lobe's
albedo for `F = 1`, `A5` the same weighted by `(1 - x)^5`).

Why this is the one: the albedo is `A_b (1 - k E_c(mu_o)) + k E_c(mu_o)` at most, for ANY base of
albedo `A_b <= 1`, because an attenuation that is symmetric and must not exceed `1 - k E_c(mu_o)`
for every `wi` is at most `1 - k max(E_c(mu_o), E_c(mu_i))`; the sum is at most 1. Reciprocal
(symmetric in `wo, wi`); linear in the base; `k = 0` is the base.

What it loses: the single-scattering coat loses what its microfacets shadow (the albedo of the
coat's lobe is `E_c`, not `F`), and the base is attenuated by the larger of the two albedos, so a
white Lambert base under a coat of `k = 1` shows the albedo 0.952 at normal incidence (coat
roughness 0.05; 0.966 at 0.3) and 0.9999 at most at any angle (measured: the white bases of the
check, every roughness; the tables' own error, 2e-3, is the bound of the check).

### The budgets of the lobes (what the formula kind reads)

The coat's lobe has the flux `k E_c(mu_o)`. The base under the coat has, for each of its lobes, the
law's integral with the attenuation inside it. That is the albedo of the lobe minus `k` times the
integral of the lobe's `f cos max(E_c(mu_o), E_c(mu_i))`, which is NOT `1 - k E_c(mu_o)` times the
albedo (that is a bound: the base would carry more than the law gives it).

- A Lambert base keeps `1 - k 2 integral max(E_c(mu_o), E_c(mu)) mu dmu`, exact over the
  interpolation of `E_c` (linear in `s = sqrt(mu)` between the nodes: each interval cut where `E_c`
  crosses `E_c(mu_o)`, a Gauss rule on each piece), made once over (cos, `r_c`) and looked up.
- For the metallic-roughness base the terms that depend on `mu_i` alone (the multiple scattering's
  density `(1 - A1(mu_i)) mu_i`, the diffuse base's `(1 - E(mu_i)) mu_i`) keep one minus `k` the
  mean of the max over their density, the same integration, made once over (cos, base roughness,
  `r_c`).
- The single-scattering reflections keep `F0 (A1 - k M1) + (1 - F0)(A5 - k M5)`, `M1` and `M5` the
  means over the visible normals (the tables' own 96 x 96 midpoint draws) of the draw's weight `G2 /
  G1` and `G2 / G1 (1 - o.h)^5` times `max(E_c(mu_o), E_c(mu_i))`, made once over (cos, base
  roughness, `r_c`) like `A1` and `A5` and looked up trilinearly. `F0` is the colour (the metal's
  base colour, 0.04 for the dielectric), so a textured base colour enters the budget through the
  colour at the point and nothing else; the coat's factor and roughness may be textures too (the
  tables are over `r_c`, the factor is a multiplier).

**Drawing.** The law's own draw (the one the checks hold to the density): the coat's visible normal
reflected with probability `k / 2`, the base's own draw otherwise; weight `f cos / p`, `p` the
mixture's density `(k / 2) p_c + (1 - k / 2) p_b`. Its weight is bounded by `w_b / (1 - k / 2) + 2`,
`w_b = f_b cos / p_b` at the direction drawn (1 for a Lambert base at most; the metallic-roughness
law's own weight otherwise, bounded by `rough_weight_bound` of 13.1, the base's stated bound
`B_b(mu_o)`): the base's part is at most `w_b / (1 - k / 2)` because the attenuation is at most 1, the
coat's part is `k F_c G2 / G1 / (k / 2) <= 2`; with the base's draw bounded the coat's draw is bounded
by `B_b(mu_o) / (1 - k / 2) + 2` (`B_b = 1` for a Lambert base). Measured: the largest weight over
the pointwise bound 0.57 and over this stated bound in every case (a half million draws at six
cosines).

**Its kind of event.** The two forms of the law (docs 5.4, the rule of the rough metal's lobe):
the coat's lobe is a RAY line: the coat's visible normal reflected, weight `k F_c(x) G2 / G1`
(at most `k`, 0 below the surface), no kernel of its own; the base beneath keeps its own lines
(the Lambert line of the cell's row, the rough metal's ray line and its line of the cell's row), each weight
times `1 - k F_c(x)` at the direction the line was drawn along, and the base's kernel (a Lambert
surface's, the rough metal's diffuse base) times the same factor toward its direction. The two
forms sum to the law. The coat lobe is a ray line whatever its width: the kind has no width
rule for a lobe (the medium kind has one for its phase function, 13).

## 13.7 Normal maps (a shading normal from a texture)

A normal map gives the SHADING NORMAL of 13.4 at a hit from a tangent-space texture. Everything after
that is 13.4's rule (its normals, its dropped direction, its energy); nothing else is invented here.

**The data.** A material may name a normal texture (RGB; its bytes are read as they are, linear, not
sRGB-decoded; wrap and filter as the texture says) and a scale (glTF's `normalTexture.scale`, 1 by
default). A triangle always has texture coordinates `uv`; it may have vertex tangents (a unit direction
and a sign `w` = +-1 at each corner).

**The tangent frame at a hit.** `n` is the unit normal before the map: the interpolated vertex normal of
13.4 for a smooth triangle, the geometric normal of a flat one, in the orientation the triangle's front
looks out of. The frame `(t, b, n)`:
- where the mesh gives vertex tangents: `t` the barycentric interpolation of their directions, `w` the sign
  of the interpolated sign;
- else derived per triangle from the corners' positions `P` and coordinates `(u, v)` (glTF's: `v` runs
  down the image): `t = dP/du` and `up = -dP/dv` (the direction of falling `v`, the image's +Y) solved
  from the two edges against the two coordinate differences, `w = +1` if `cross(n, t) . up >= 0`, else
  `-1` (the handedness of the coordinates);
- then `t` made orthogonal to `n` and unit (`t - (n . t) n`, normalised), and `b = w cross(n, t)`.
This is the same frame as glTF's `bitangent = cross(normal, tangent.xyz) tangent.w`.

**The texel's decoding.** With `rgb` the texture's linear colour at the interpolated `uv` in [0, 1] and `s`
the scale, `v = (s (2 r - 1), s (2 g - 1), 2 b - 1)` and the mapped normal `n_map = normalize(v_x t +
v_y b + v_z n)`. The result is unit. It is `n` to the bit where `v_x = v_y = 0` and `v_z > 0` (the flat map
(0.5, 0.5, 1) at any scale, and scale 0) and `-n` where `v_x = v_y = 0` and `v_z < 0`.

**Degenerate frames.** There is no frame where the coordinates give no vertex tangents and span nothing (a
zero determinant: the three corners' coordinates on a line or a point) and where the tangent has no part
across `n` (a vertex tangent along the normal). The mapped normal is then `n`, whatever the texel; so it
is for the zero texel `v = 0` (nothing to renormalise). A map that leaves the normal as it was (a flat map,
no frame) leaves the event as it was, bit for bit.

**What follows (13.4).** `n_map` is the point's shading normal `n_s` of 13.4 (a back-side hit takes the front's
perturbed normal; 13.4 turns it to the side the line meets, which is glTF's flip of `N`, `T` and `B`): the
standard rule of that section, for opaque, coated and transmitting surfaces alike.

**In the triangle kind.** Where the material has a normal texture the event reads `n_map` at its point (the
texel by the barycentric `uv`, the vertex normals and tangents by the barycentrics of the parent triangle), and
takes 13.4's rule from it, as it does for a smooth triangle's interpolated normal. A material with no map on a
flat triangle is as before.

**Identities (check `normal_map_law`).** A flat map gives `n` bit for bit at every scale; the texel of a unit
vector gives that vector in the frame (rounding, 2e-15) and with the scale the vector with `x`, `y` times `s`,
renormalised; the result is unit; the derived frame is orthonormal (2000 random triangles, 7e-15), is `(+x,
+y, +z)` for `u` along `x` and `v` against `y`, keeps `b` up when `u` is mirrored; vertex tangents are used
where given, `w < 0` turns `b`; the degenerate cases above.

**Scenes.** `mapped_plate`: a screen of the room under its lamp with a 2 x 2 map (tilts toward +x, -x, +y,
-y of the tangent frame, 30 degrees); `mapped_furnace`: the furnace's room with a lossless reflecting screen
of one tilted texel; `mapped_flat`: the same screen at scale 0; the kit's `normal_plate`.

**The reference.** The path tracer reads the map by the same two functions (`tangent_frame`,
`mapped_normal`) and takes 13.4's law from it (13.4, "The same in the cell").
