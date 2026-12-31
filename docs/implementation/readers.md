# 7.1 The readers: observations of one solution (READ2)

A reader turns one solution into a picture in its own way: which part of the light it takes by lines
and which from the solved field. This file says what each reader takes, what the solve hands to it,
and what the camera's events share of the lamps and the sky. The read itself, its lines and its
gather, is in [`read.md`](read.md) 7 to 7.3.

A reader selects an observation, not a new transport or a different solution. There are two integrations over the
hemisphere, which the keys `gather=rank` and `gather=angular` choose, and five readers, which `reader=` chooses (`flight` is
the default). In this order, each does with the light what the one before does not:

- **Rank** (`reader=rank`, `gather=rank`) sends lines over the whole hemisphere of the event, evenly laid, and reads the solved
  light where each ends ([`read.md`](read.md) 7.1.1).
- **Finite angular domains** (`gather=angular`) takes a surface or a lamp that the event sees by the solid angle of its pieces and
  not by the lines that happen to meet it (7.1.1).
- **Field** (`reader=field`) sends no line: it reads the solved light at the event itself, smoothed over the surface.
- **Ray** (`reader=ray`) takes the lamps' light by connections and all other light by a few lines, one event further on, so
  that the bins of the event's own surface have no say.
- **Hybrid** (`reader=hybrid`) makes both estimates and weighs them, a group of receivers at a time.
- **Flight** (`reader=flight`) weighs nothing: it parts the light by what happened to it since it left the lamp, takes each part
  in the way that suits it, and adds the parts.
- **Quill** (`reader=quill`, in the gaze's frame alone) takes the part that has been scattered from places on the surfaces that
  look out on the solved light, and not from the patch of the event.

Below, `x` is the point of a camera event and `n` a spatial node.

## Field

The unexpanded event row including its emission; the discrete continuations are kept.
On eligible surfaces the row is replaced by the reconstruction `S(F)` below; `spatial=0` gives the raw row.

## The reconstruction S

It lives on a cell's own surface pieces, so it does not depend on the camera.
A piece gives a cubature: points with an area and the solved irradiance. The base pitch of the nodes is
`sqrt(sum a^2 / sum a)` over the areas of the pieces; on a face of the cell the nodes are refined where the
light is concentrated ("Finer nodes on a face", below) and stretched across a dark strip ("Surface charts").
Along one axis, at offset d from the nearest node, the three quadratic B-spline weights
are `(1/2-d)^2/2, 3/4-d^2, (1/2+d)^2/2`. A node carries a value and a slope, the slope limited for each
channel so that the reconstruction stays nonnegative, and the total flux of the pieces is preserved. The
albedo is applied once, at the camera's own event. Finite pieces and the pitch are its approximations.

## Surface charts

The nodes of `S`, and those of the calibration below, live on a chart: a connected component of the
graph whose vertices are the patches of the cell (5.5) and whose edges are the edges two patches
share, where the two are compatible: the same scene surface, side and material, both of one uniform
light or both of squares, the same kind of diffuse mean, and both dark or both not (the structurally
dark unknowns, 6.4).

A patch beside a dark patch is not dark itself, and a lit corridor between two dark strips is one
chart however narrow it is. Two charts share an edge but no node (a node is keyed by cell, chart and
place), so the reconstruction took different limits on the two sides of it, so a corridor cut in two
would show a seam that no light made.

A dark patch is in a chart of its own.

What keeps the two sides of a dark strip apart is the support, not the component. The metric of a
lit chart on a plane of the cell's faces (`receiver_metric`) stretches the chart's coordinate across
a strip of dark receiver that is less than three pitches wide, lies between lit parts of the chart
on both sides and is longer along the other axis than it is wide (an isolated dark sample is no
wall), at the rate `max(1/h, 3/w)` for the width `w` and the pitch `h`. Two nodes on the two sides
are then at least three apart, the diameter of the support of the quadratic B-spline, and no basis
function reaches across.

The cubature of the chart takes this metric, and so do the nodes of the calibration, at the pitch of
the cell's nodes (`receiver_barriers`, one function with the first; the pitch and the metrics are
made once for a read, `BroadLayout`).

### Finer nodes on a face

Of the patches of a chart whose arriving light is known (an open one is no patch of it here) let `a`
be the area, `A` the sum of the areas, `N` their number, `p = sqrt(sum a^2 / A)` the base pitch and
`w = |E|^2` the square of the arriving light over the three channels, by the patch's mean and
without its slopes. A lit chart of more than one patch on a plane of the cell's faces takes for the
two axes of the face the pitch

    h = max( sqrt(A / (6 N)), p f ),    f = min( 1, sum a w / sqrt(A sum a w^2) ),

and `f = 1` where no light arrives. `f` is the root of the share of the area on which `w` stands: so
the number of nodes over the lit part stays what it was over the whole, and even light gives `p`.
The bound is the pitch whose basis is as wide as a patch: no node is finer than that. Since `p` is
at least `sqrt(A / N)`, patches of one size are refined by `sqrt 6` an axis at the most.

The coordinate on such an axis is `x / h` from the least to the greatest centre of a patch, goes on
straight beyond the two, and rises faster across a dark strip; here the `h` of the strip's test and
of its rate is this refined pitch. The calibration's nodes are not refined: theirs is the pitch of
the cell's nodes.

Only these two coordinates are refined. The third axis goes by `p`, and so does the polynomial of a
node, which is in the offset over `p`: the integration, the slopes and the fit stay physical.

**The points of the cubature** must not miss a node. On every chart on a face of the cell, one of a
single patch or a dark one too (its coordinates are `x / p`), a triangle of a patch is cut into four
by the middles of its sides until its longest side, measured in the coordinates, is at most 1: that
side is measured once and halved for each cut, so all parts of a triangle have one depth, 6 at the
most. Each part gives three points. So where the light is concentrated the points depend on it too.

## Ray

The one-push split rule: at the event connect to the lamps and send `g x g` continuations (one
connection a source, one lobe, shell inverse bound two, no projected leaves); a continuation reads
the solved row at the next broad event. It goes by two halves and the instrument: what asks the
world, what reads the light, and the weights of the pixels ([`read_halves.md`](../read_halves.md)).
What no line can find, the light of a source without extent that came by a mirror or a smooth
interface, is made apart by a pass over those sources (`backend/carry/unfound/unfound_light`) and added by
the event's own row, or, where the cell holds its side by direction squares, by the event's response
toward each place such light comes to the patch from.

## Hybrid

On a certified receiver (a connectable kernel, an outgoing line law, a public diffuse point)
take the field `F`, the direct connection `D`, and one full continuation `V`, of which `Vbar` is the part
within the field's scale. With one weight a group of receivers,

    L = (1 - alpha) F + alpha [ D + S(Vbar) + (V - Vbar) ],
    alpha = min(1, sum m |D|^2 / sum m |F - D|^2),

`m` the differential area of a sample. The weights mix two estimates of the same light; they are not
physical fractions. Elsewhere Hybrid is the ray rule.

## Flight (First-Flight Read)

The solve holds the light that arrives at `x` as means over entries and patches, so a shadow's edge
or a small lamp is as coarse as they are. Flight measures again, from the point, the light whose
history is simple, and takes from the solution only the rest, which is smooth. An event is *sharp*
where it sends a line on in one direction (a mirror, a smooth interface) or into a lobe narrower
than a direction square, else *broad*. The light is parted by what happened to it since its
emission, and three disjoint shares are added at the same event:

    L(x) = D(x) + T(x) + C(x).

- `D`, the first flight: straight from a source, through nothing but passes that leave it straight.
  It is connected at `x` or read from the lamps' maps. External incidence (a sky) belongs to it.
- `T`, the turned light: after sharp events only. It is found in two ways, which share no path. By
  the lines from `x`: `g x g` continuations collect emission after a turn and nothing else, for
  emission met without a turn is in `D`, and a broad event ends the line because its light is in
  `C`; at a narrow lobe the line's event is connected to the sources without extent. And by a pass
  over the sources without extent, for the light of theirs whose first event was a mirror or a
  smooth interface: no line can hit such a source, and no branch answers toward a chosen point. It
  is `ReadInputs::unfound` ([`read_halves.md`](../read_halves.md) 3a), and every camera event adds
  it: by its response toward the places the light comes from where the patch keeps them, else by its
  row. A path tracer from the camera does not find this light either: a comparison with one does not
  show that it is missing.
- `C`, the complement: after at least one broad event. The solve has it; it is reconstructed by `S`
  and the material is applied once.

A receiver whose response depends on direction keeps its complement on direction nodes, made once a
solution and shared by the pixels ("The direction nodes", below).

An event may answer sharply and broadly at once: a diffuse base under a smooth coat, a rough surface
seen at a grazing angle, where its lobe is narrower than a direction square. Its response is parted
by scale (5.5): the sharp part goes on as lines and takes the whole light where they end, the broad
part is read as above.

An event that has no record of `C`, that emits, or that has a medium's row before it is read by the
Ray rule; both can stand in one picture.

Where no surface of the world turns light (the full solve says so, `Complement::nothing_turns`), `T`
is zero, no continuation is sent and `C` is not calibrated; `g` and `reps` then change only what is
sampled in `D`.

## The direction nodes

A side of direction squares has no slope to fit: its light is kept on nodes that have a place on the
chart and, each, a value by direction. An event joins both. The nodes are those of a chart, the
patches that belong together ("Surface charts", below), at the base pitch of `S`; they are not
refined, and have no slope and no limit.

**In space** a point is joined linearly from the corners of the simplex it lies in: three nodes on a
plane, four in space. The coordinates of a flat chart are its frame's two tangents over the pitch;
of one on a face of the cell, the chart's metric in the two axes of the face, which a dark strip
stretches; of a curved chart, the three axes of the cell over the pitch.

**In direction** a value is joined from three nodes at the most.
- *A flat chart* (the normals of its patches agree to the rounding) has the `K x K` middles of its
  own direction squares, joined linearly over the two triangles between four middles, and constant
  beyond the outermost.
- *A curved chart* has one set of directions for all its patches, for the same square of two patches
  is not the same direction: the `4 n^2 + 2` corners of an octahedron in the cell's axes whose faces
  are cut `n` times, `n` the least with `2 n^2 >= K^2 - 1`, joined over its triangles.

**What a patch gives.** In a flat chart, where its frame is the chart's, the light of its own square.
Else its light at that direction joined from its own squares, and that is unknown as soon as one
square with a weight in it is open.

**A node's value** in a direction is the mean over the patches, each weighed by its area on the node
(the integral of the node's weight over it) times the cosine of the direction to its normal; a patch
that does not face the direction has no part. For the arriving light only the patches count whose
light there is known, for the leaving light (what the cell's own sharp surfaces laid) all of them.
The arriving light is stored as radiance, by the measure `pi / K^2` of a square.

**The answer** has two parts: the law of the event over the arriving nodes, and the leaving light at
the direction away, which has no law. Each direction of the law gives its weight to the directions
it is joined from first, and these are then joined in space, so the law is spread once. Two
normalisations are taken, and they are not one:
- *in direction*, over the directions that some patch about the point faces. Beside the horizon some
  have none: they are left out and the others stand for them, for no light is known there, which is
  not to say that there is none;
- *in space*, each direction by itself, over the nodes that know it (for the leaving light, that have
  area there).

**Which events ask.** The nodes are asked only where every direction of the law leaves on the side of
the surface that the event is on. A law about a normal of its own (a normal map, a shading normal) can
have directions beyond the surface; such an event is read by the row of its own patch.

**No answer** is given in two ways that are kept apart:
- *A direction of the law that no patch about the point faces.* The event is in want of `C`, and is
  counted; its own patch is not asked. As no patch wraps (5.5) this is rare: it needs a law about a
  normal of its own beside the horizon, 155 of 517,881 events in a scene where nearly all
  surfaces have a normal map, none in two others.
- *A direction that is faced and known nowhere about the point, no node about the point, none with
  area at the direction away, or a law without weight.* The event is read by the row of its own
  patch; where that row names an open state it takes the Ray rule. An event whose row names an open
  state but that the nodes answer keeps their answer.

## What the solve hands to Flight

It is one record, `front::Complement`: by cell the arriving states of `C` before the material and
their slopes, on a side of direction squares what the cell's own sharp surfaces laid as leaving
light, and which states are *open*: what they lack is not known ([`gaze.md`](../gaze.md) 8).

An open state shapes no chart. On a side of squares it takes no part in the nodes of its own
direction, and the other directions of its patch do; where no patch about a point knows a direction
the event asks for, the point is read by its own patch, and an event that then names an open state
takes the Ray rule.

What is left out must be the very deposit of `D` and `T`, on the same pieces as the total, so that
the discretisation of a shadow's edge leaves with it; another sample of the same light does not
cancel.
- **The full solve** Holds one sum: it sends the first flight and the turned deposit once more
  through the solved operators and the tagged relation, and subtracts (`complement_of`).
- **The gaze** Sums each class for itself as it comes and subtracts nothing ([`gaze.md`](../gaze.md)
  11).

The whole solved light is handed over beside the record: the end of a continuation, the Ray rule and
a medium's row along a segment read it.

## Quill (`reader=quill`)

Quill reads `D` and `T` as Flight does. The rest is what places on the surfaces see when they look
out on the solved light; an event reads the places near it. It is made in the fused frame of the
gaze alone ([`read_halves.md`](../read_halves.md) 4d).

## The lamps of an event by place

`lampdraws=N` bounds the connections an event spends on the lamps with extent (0: every lamp).
- Where the world has no more than N, each is taken once.
- Else a lamp that spans at least `lampnear` of the event's hemisphere is taken for itself, and the
  others share what is left of the N as draws from the index of the sources
  (`carry/source_index.hpp`), each divided by its whole probability; half of them go to the lamps
  the cell's faces saw, where the solve says so ([`gaze.md`](../gaze.md) 7) and not all of these are
  near, and a near lamp that is drawn counts 0.

So the mean is that of all lamps for every N, and N decides the grain.

The lamps behind the surface are left out only where the cell says that its event answers nothing
from there (`Answer::front_side_only`; frosted glass does answer). Ray takes its lamps in the same
way.

**A lamp seen in a narrow lobe** is found by the lobe's line or by a connection, and the two part
its light by `p / (p + b)` and `b / (p + b)`: `p` the density of the line in that direction, `b` a
lower bound of the density with which the lamp proposes its points.

With every lamp taken, `b` is the least over all lamps. By place it is that of the lamp in question,
which the line asks when it hits one; near lamps are connected each for itself, and of those drawn
one is kept, in proportion to what each would send through the lobe if nothing stood in the way, and
stands for all.

## What neighbours know of a lamp

Whether a place sees a lamp whole, not at all or in part is geometry, and its neighbours share it.
The camera's events in a tile of `lamptile` x `lamptile` pixels (0: none is shared) that lie on one
plane of one cell, on a side that answers nothing from behind (`Answer::front_side_only`), are a
*group*: `G` is the rectangle about their points in that plane. Only what is proven is shared, never
a line or a number drawn. For a lamp whose light is all given by flat polygons `S` of even radiance
(`AnalyticEmitter`, with `Source::toward_complete`):

- *dark*: `G` lies behind `S`, or `S` behind the plane of `G`. What is left of `S` in front of that
  plane is meant below.
- *whole*: no surface has a part inside the convex hull of `G` and `S`. The hull of two flat convex
  polygons is bounded by their planes and by planes through an edge of the one and a corner of the
  other. A triangle is cut by those that have the hull on one side, and what remains of it inside
  stands in the way. To touch the hull is not to stand in it: a surface counts as touching where it
  reaches in by no more than the rounding of the coordinates, at the two planes and at the end of
  `S`, and by as much less as the hull is narrower on the way to `G`. The cells whose regions meet
  the hull are asked; one that has content and does not lend all of it as triangles, or takes weight
  off a line that meets none (no `PASSES_UNCHANGED`), is never proof.
- *hidden*: `G` and `S` lie on the two sides of a plane, and the opaque triangles in it, of whatever
  cell, cover the convex hull of the places where the segments between their corners cross it, each
  as wide as the rounding leaves it in doubt: the wider the flatter the segment meets the plane.
  Every line from `G` to `S` crosses the plane inside that hull. A triangle met from one side alone
  counts where that side looks at `G`.
- *in part*: nothing is claimed.

A lamp is whole where each of its polygons is whole or dark, and hidden where each is hidden or
dark.

The lists of a group come from the tree of the lamps, the branch of the largest bound first. It is
opened until the list has as many entries as an event may spend on lamps, or 64 where that is less;
one that then has no room is dark or hidden whole, as its box is, or stays closed and counts as in
part.

They are made for wide tiles first, of 4 x 4: what is dark, whole or hidden for the events of one
plane in a wide tile is so for those of them in each of its tiles, which asks only what the wide one
knew in part.

### What an event takes of its group's lamps

**Of a hidden lamp**: nothing.

**Of a whole lamp**: no line. With `M` the integral of radiance times direction over the lamp above
the horizons of the surface and of its law (Lambert's sum over the edges), `K` the event's response
(`kernel`, cosine included) and `n` the normal of the law (`Abilities::law`, the geometric one where
the cell does not say): the light is `c (n . M)`, `c` the least of `K(w) / (n . w)`, a channel each,
over the directions `w` to the lamp's corners and that of `M`.

Where the cell says that the law is Lambert's that is exact, and one `c` serves all lamps. Elsewhere
the mean over the `gd` x `gd` points the source proposes of `(K(w) - c (n . w)) L / p` is added:
together the integral of `K L` again, whatever `K` is, and the addition is small where `K` over its
cosine varies little over the lamp.

With the least for `c` it takes nothing away, but where that quotient has a hollow inside the lamp:
with the value in the peak of a gloss the few points would leave light below 0. No drawn point has a
say in `c`, so the mean stays exact.

Through a narrow lobe a whole lamp is connected without its line of sight.

**The lamps in part** are taken by the rule above, and the draws are dealt among them alone; where
none is left none is drawn.

How many draws follows what is in doubt: with `p = B / (B + W)`, `B` what the lamps in part may
bring, and `W` the irradiance of the whole ones, which is known, an event spends `p` x `lampdraws`
on them, rounded up, and 4 at least, so that a weak lamp whose half shadow begins there is come upon
often enough. In a half shadow `p` is 1; elsewhere the noise is about `sqrt(p)` of what it is with
every lamp in doubt, and the lines are `p` of them.

A lamp of even polygons may bring its irradiance if nothing stood in the way, by the same closed
form about the law's normal, and only a closed branch, a lamp of another kind, or one asked through
a narrow lobe goes by the bound of the index: that is many times the light of a large lamp seen from
its edge, which would take the draws from the lamps that do give light. Beside lamps whose light is
known such a bound is therefore lowered by the share of their own bounds that these give.

A lamp that is taken for itself, as each one is in a world with no more lamps than an event may draw
and as a near one is, gets 4 draws too where it is seen in part or by an event in no group: one line
would see all of it or nothing. The draws stand at even steps along the lamps' chances, and where
one falls inside a lamp's own places its point: those that share a lamp are spread over it in
strata.

**An event that knows nothing of its lamps**, for it is in no group or none is made, has the bound
of the tree alone, which is far over what a lamp gives that is seen from its edge. So it draws 4
candidates for each line, as it would draw lamps, weighs each by what its point would bring with
nothing in the way (the event's own response, the radiance and the density of the source: no ability
is asked), and sends the lines to those kept at even steps along these weights. The mean is that of
all candidates, whatever their weights. That costs no line but some time, and so an event of a
group, which knows more, does without.

A narrow lobe keeps all its draws, which send one line together. A lamp's map stands for the events
that see it in part, and is made for their number. A source that is no such lamp is taken as ever.

## A lamp in a flat mirror is one more lamp

A continued line comes to a lamp by a mirror as seldom as the lamp's image is small, and then brings
many times what is right: a single bright pixel.

By a perfect flat mirror (`Ability::FLAT_MIRRORS`: one reflected line, one reflectance) the image is
exact, and an event asks for it as for a lamp. Of the lamps that are flat polygons of even radiance
alone, and of the mirrors, triangles in one plane joined to convex polygons
(`front::MirroredLamps`).

**The image.** With `x'` the event's point reflected in the mirror's plane, what the event sees of
the lamp in the mirror is the lamp's polygon cut by the plane, on the side of the event, and by the
cone from `x'` through the mirror's outline: a convex polygon again. The light it would send with
nothing in the way is therefore known in closed form, by the sum over the edges above, about the
reflected normals and times the reflectance.

**The draws.** The images stand among the event's lamps in part, with that light as what they may
bring, and are drawn from with them in strata; a draw is a point of the cut polygon, evenly by its
area, weighed by `K(w)` toward the point of the mirror it is seen at, `w` the direction to there,
the reflectance and the cosine at the lamp over the squared length of both parts of the way. Both
parts are asked for what stands in the way. Where there are no more lamps than an event may draw,
the images have as many draws as there are of them, `lampdraws` at the most.

**What is claimed.** Nothing is claimed of an image but that it brings nothing, by geometry and for
a whole group: the group lies behind the mirror's plane, or the mirror below the group's; the lamp
has no part before the mirror, turns its back on the group's reflection, or lies, as seen from every
corner of that, outside of one and the same edge of the outline. That is so for all events between
the corners, for the sign asked for is that of a volume, which is linear in the event's point.

The wide tiles are asked first, and a tile asks only of the images its wide one kept.

What an event has so taken its continued lines leave out: the emission of such a lamp met after one
flat mirror and no other turn. Which way a line has come is said by `front::Way` alone
(`read_halves.md` 3b). An event without a group has no images, and its lines count everything they
meet, as do the lines of a narrow lobe.

## What neighbours know of the sky

The same groups ask the same three questions of the directions the sky's broad part comes from. They
are cut into the parts of `Source::toward_broad_parts`, `skyside` rows of them and twice as many
columns (0: none is asked), and the parts are joined four by four to larger squares, up to eighths
of the sphere.

A square is asked as the cone of a convex polygon of directions that holds it: a border along a
circle of latitude is replaced, on the side of the pole, by the great circle through its ends, and
on the side of the equator by the one that touches it in its middle, so that the square stays
inside.

**The proofs at infinity.** `S` at infinity changes this in the proofs above: the hull of `G` and
the cone has no end, its sides go through an edge of `G` and a direction of the cone's edge or
through two such directions; a plane is crossed behind `G` by a direction that falls to it, and the
flatter it falls the wider is the doubt.

**The order of the questions.** A square that is neither dark, whole nor hidden is cut in four; a
single part that is not is in part. The squares that may bring most, by their light and the cosine
of their middle, are asked first, and a group asks no more questions than one for 16 lines its
events would send to the sky, beyond which they cost more than they save; what is left unasked is in
part.

A group that has fewer than 16 questions, as on a curved surface where every triangle is a plane of
its own, is not asked, for its squares would stay so large that draws over them scatter more than
those of the sky's own law, and it keeps to that. As for the lamps the wide tiles are asked first,
and a tile asks again only what was in part.

A sun, where it is the only source without a place beside the sky, is asked in the same way as the
cone about its disc.

### What an event takes of its group's squares

Of a whole square above the horizons of the surface and of its law an event takes `c (n . M)`, `M`
the stored integral of radiance times direction over the square (`BroadParts::moment`), with one `c`
for all whole squares: the least of `K(w) / (n . w)`, a channel each, along the normal and eight
directions about it, at the tangents 1 and 4 to it; `K(n)` where the law is Lambert's. Elsewhere the
rest, `(K(w) - c (n . w)) L`, is drawn over these squares, without a line.

The squares in part, and the whole ones that a horizon cuts, are drawn from in strata; only those in
part need a line of sight. The chance of a square is what it may bring, times what the solve saw of
it (6.6) over its share; where the law is not Lambert's, half of it goes instead by its light times
`K` toward its middle.

They get as many draws as the law of the whole sky would send above the surface out of `skyn`, for
below it none leaves a line: the same lines, dealt among what is in doubt. The rest of the closed
squares gets as many as that law would send there, 4 at least.

**A gloss beside the sky.** Where the law is not Lambert's a gloss may count as broad and still be
far narrower than a square of the sky. Its peak is then come upon by one draw in hundreds, which
knows nothing of the gloss and weighs forty times the others: a bright pixel.

So one draw in three goes along the event's own law instead (the field-law line,
`line(handle, lines, u)`). Their numbers are laid evenly, so each part of the answer, a matt ground
and a gloss, gets its share of them to within one (I below).

**The weight of a direction.** A direction `w` is weighed by how often either kind comes to it,
together: `K(w) L(w) / (n_s p_s(w) + n_o p_o(w))`, `p_s` the chance of its square times the sky's
density there (`BroadParts::along`), `p_o` the density of the law (`KernelValue::density`). No draw
then weighs more than the smaller of what the two would give it alone, and the mean is that of
either.

That needs no squares: an event that knows nothing of the sky, one in no group or any without
`skyside`, draws in the same two ways, by the sky's own law (6.6) and by its own, and only a law
that is the cosine and nothing more keeps all draws for the sky's, for its own would find no more.
Such a law the cell names (`law`), and where it does not its density shows it, which is then linear
in the direction.

A direction that falls in a closed square gives the rest there without a line, one that falls in a
hidden square nothing: there are fewer lines and not more.

Of a sun seen whole the connection is made without its line, of a hidden one not at all. An event in
no group, and a sky of several environments, are served as ever.

## Where the sky is open

The squares in doubt are far wider than most openings, a window or an arch at the end of a gallery:
nine in ten of the draws dealt among them end on a wall, and a floor lit by such an opening is all
grain.

**A group looks.** One line for `skylook` (8) of those that its events will send, over its squares
in doubt by what they may bring, with numbers that nothing else uses. It notes on a grid twice as
fine as that of the parts how many lines went to each place and how many came through. Half of each
count is laid on the eight places beside, for openings hang together, and the groups of the tiles up
to 3 around that face the same way (a cosine of .9 or more) add theirs, each tile further away for a
quarter of the one before: a far opening stands alike for all of them, a near one does not, and
there the group's own lines have the say.

**What a place is worth.** A place is then worth `L sqrt(v)`: `L` its light by the cosine, `v` the
share of the lines toward it that came through. The cosine is that of the place's middle and taken
as .05 at least, for the middle may lie below the horizon that its border stands above; this shapes
a chance that is divided out again, and the mean does not hang on it. A draw there is all or
nothing, so its scatter is `L^2 v / p`, and the sum over the places is least for chances like that
root; by `v` itself nothing would be won over places taken alike.

Of the chance of the squares in doubt three quarters goes to these places; the rest stays with the
squares, so that no direction is left without, and what is known to be whole keeps its own. With
more than three quarters, openings that no line found come back as bright dots.

The squares and the places stand in one row along which the draws go at even steps, for an event in
doubt about little of the sky sends four, and dealt out by kinds they would lose more by chance than
they win. A direction is weighed by the chance of its square and of its place, together. No line
more is sent but those that look, and the mean is that without them.

Where an opening is so small or so near that few lines find it, there is nothing to win.

*More draws where little came through* (considered, not built). Tiles whose looking lines mostly end
on walls keep the most grain. With 32 draws of the sky for every event in place of 16 the floor of
Sponza's gallery has a spread of .254 between two streams and not .400, for 180 s of the processors
a frame and not 131. Given to such tiles alone they would cost less; the number of draws may hang on
what the looking lines found, for those have numbers of their own.

## The edge of a shadow

A source that a group sees in part stands in deep shade for most of its events, or behind something
of which there is no proof; only on the edge of a shadow do its events see parts of it. One draw
there is all of the source or nothing: the edge is a band of black and white points, the shadow of a
wire a dotted line; and in a map of the source the bins that the edge clips are drawn as well.

**Each group tries.** 16 lines from its events, in golden steps through them, to points of the
source spread evenly, with numbers that nothing else uses. Where some see the source and some do
not, an edge passes. A tile beside one that found an edge counts as on it too, for a thin edge is
easily missed by few lines and goes on in the next tile.

**On an edge** every event takes `partdraws` connections (16) to the source, be it a sun with a disc
or a lamp; all others are asked as ever.

**A lamp that has a map** is asked by connections too by every event whose group speaks of it, on an
edge or not, and the map is read by the events in no group alone. A map is a computation of its own
beside the connections; were the one taken where a tile found an edge and the other where it found
none, any difference between the two would switch a tile's light as a whole. So what a tile finds
changes its grain, never its light.

A group whose events are so few that asking more costs no more than the trial does not try and asks
more. The lamps are tried only where an event takes each of them for itself.

**The mean stays.** The trial's lines are not the events', and so what an event draws says nothing
about how often it draws. the mean stays. (The draws of the event or of its neighbours in place of a
trial would weigh in it.) An edge that is missed costs grain and never the mean.

With 64 draws an event for the truth, 16 lines alone miss 9 to 16 % of the events with a soft light
in four scenes, 64 lines 2 to 4 %, and 16 with the tiles beside 0.1 to 0.5 %.

## A lobe that is most of the pixel

One line through the narrow lobes stands for all they see. Where the lobes are over half of what a
camera event answers to in any one channel (rough metal, a dielectric at a flat view, the grey gloss
of brown wood, which is little of its red and most of its blue), that one line is the pixel in that
channel: the bright bench or the dark wall beside it.

There 8 lines go on where `lobes` asks for one, at even steps along the weights of the lattice in
its order, a line that several steps fall on once with their sum; the lamps are asked through as
many slots, spread evenly.

The share is that of the weights of the event's own lines, the narrow lobes' beside the others' and
the broad part's, the last by 4 lines of the event's law: no ability is asked.

The lines that went on together share what one had at its next broad event: of the `g x g` continued
lines each sends its part, at least one, weighed by how many it sends. The shift of that lattice is
uniform, so any of its lines stands for the whole.

## The sky in the pixel's own gloss

Through a narrow lobe of a camera event a line or a few go on, and each meets the bright window or
the dark wall beside it: a row of white points along the edge of what the gloss shows.

So the event asks for the sky itself, along the lines of the lobe's lattice, whose directions and
weights it has. Few of the 16 weigh anything, so the lattice is laid twice, shifted the second time
(`Handle::shift`), with 8 draws at even steps along the weights, a line that several fall on asked
once. Of what lies in a whole square of its group the light is known, of what lies in a hidden one
that there is none, and only elsewhere a line of sight is sent.

The line that went on then leaves out the sky, where it came to it unturned, and stands for the
surfaces the lobe sees. So no light is brought twice and nothing has to be weighed: the lattice is
the lobe's own density, and the sky's would add draws where the lobe does not look.

An event asks only where that light would be seen: where the sky, if it stood open in all of the
lobe that no hidden square covers, would bring more through it than the event has straight from its
lamps and from the sky (`asks_sky`). On a floor in the sun a line that finds the sky or misses it is
no white point.

The choice is made once the event's straight light is whole, after its draws of the sky, along a
lattice laid the same for every event: no number of the lobe's own lines has a say in it, so the
mean stays exact whichever way it falls. Until then the record keeps a place for that sky and the
sky that the line has brought, and one of the two falls (`OpenSky::Brought`).

## What rests on more than place, geometry and operator

What a cell says of itself beyond these saves noise or lines and is never needed: without it the
same light is found, by more lines or with more noise.

Each such shortcut of the read has a key that leaves it out, and `shortcuts=0` leaves out all of
them that are not given: `lamptile` and `skyside` (what is proven of a lamp and of the sky:
`LENDS_TRIANGLES`, `PASSES_UNCHANGED`, `ANALYTIC_SOURCE`, `law`), `mirrorimages` (`FLAT_MIRRORS`),
`lobelamps` (a lamp through a narrow lobe by a connection beside the line, where every cell passes a
line unchanged or is empty) and the camera's raster (`cammap`).

The images hang on the tiles, so without `lamptile` there are none.

For the nodes of a world and the blocks (`gaze.md` 13) there are two: `privateblocks`
(`PrivateSet::places`: a cell's private unknowns are taken in blocks by where they lie, else each by
itself) and `passinpart` (`PASSES_IN_PART`: a pixel before a closed node is a bundle of lines, and
the node's lamps are drawn among the others; else a line meets it as any cell, and a lamp in it of a
few pixels is seen by one line a pixel).

Not among them is what the read `flight` itself is made of (`FLIGHT_PARTITION`, a cell's scattered
light apart from the rest): an event in a cell without it is served by the Ray rule, as ever.

## Calibration of the complement by the lines

At an eligible receiver, seen by the camera directly, one
continuation of the existing lattice (the first stratum, with weight `g^2`) also reads the broad row at its
next event: `V_i`, a second estimate of `F_i = C(x_i)`. Nodes are keyed by cell and chart with trilinear
weights `b_n` at the pitch of the cell's face grid, in the chart's own coordinates where a dark strip stretches
them (surface charts, above). With `a_i = m_i b_n(x_i)` and `d_i = V_i - F_i`,

    P = | sum a_i d_i |^2,   Q = sum |a_i d_i|^2,
    t = 1 - Q/P if P > Q and there is more than one sample, otherwise 0,
    c_n = t sum a_i d_i / sum a_i F_i     (a channel),
    C'(x) = C(x) (1 + sum_n b_n(x) c_n).

Independent scatter makes the expectations of P and Q equal; a common offset grows P with the square of the
number of samples. `D` and `T` are not touched. Each repetition is calibrated by itself before averaging. The
node-scale mean moves towards the answer of one more expansion, and the shape within a node stays the
field's. The work is one row read a receiver and the node sums; no line is added.

## Every kind of light, once on both sides

`C` and `V` must hold the same light: what stands on one side only is taken
for an error of `C` and taken away, or put in twice.

| light that arrives at `x` | in `C` | in `V` | |
|---|---|---|---|
| sent on by a broad surface, straight or by mirrors, glass and lobes | yes | yes | the continuation goes on through them to its next broad event |
| scattered by a medium on the way | yes | yes | the medium's row of each segment |
| scattered by a medium that gives no row | yes | no | whether a line collides is drawn (`Answer::drawn`). The nodes of a line that crossed it are left as they are, collided or not: the lines that passed would stand for the others |
| the glow of a lamp's shade | yes | yes | the shade's row |
| the emission of a lamp or a medium, the sky, a sun, a point, a spot | no | no | `D` and `T` |
| from a cell that answers no line and gives entries alone | yes | no | its entries do not tell reflected light from emission: the node is left as it is |
| from a cell the gaze did not solve | no | no | a look met it: 0 on both sides, .0 to .5 % of the lines' weight |
| from a piece of a solved cell that no look met | the look's mean stands for it | no | .001 to .02 % of the lines' weight; left so |

A line that is cut, by its weight, by a cap on its events (`me`) or by a cell's budget, leaves out
of `V` what it would have found.

## Not there yet

The calibration mends the mean of `C` over a node and not its shape within one. What an occluder
nearer than a few pitches of the face grid takes from the scattered light, in a corner, on the
ground under a thing, along the arches on the arcade's ceiling, is missing from `C`, so `C` fills in
what `D` and the truth have dark, and neither more lines nor more repetitions take that away. What
is seen in a mirror or through glass is not calibrated. The solve itself loses some light of the sun
after a rough surface, in every reader: on a receiver lit only that way .94 to .97 of the path
tracer's is left after a dielectric of roughness .1 to .3, .86 to .87 after a metal of .45.

## Repetitions of a Flight read

`reps = R` is the same estimator made R times, each with its own draws (each its own sample number,
so its own keys); the pictures are averaged and their spread is the error's measure. `g` is a
different count: it sets the `g x g` directions each group of continuations expands, in every
repetition.

**What is fixed.** Not all of an estimator is drawn. For a camera line the first event, the arrival
read at it from the solved field and, where nothing between the event and the sources depends on a
draw, the light the sources' maps give there are fixed by the solved field and the line's start
alone; R repetitions would compute the same numbers R times. A read with `R > 1` computes them in
the first repetition and keeps them for the line (`front::KeptEvent`, `front::KeptLight`), which is
read again by each later repetition from the line's own packet and key, never from those of the
first.

**When a first event is kept.** A first event is kept only where its cell says that the event, its
handle and its row do not depend on the key (`repeatable_event`: a surface event with a diffuse or a
directional row, no medium, no value, no line, no lattice of narrow lobes, whose lattice a key would
shift); an event the cell does not say so of is answered again each time, as before.

**When the light of the maps is kept.** The light of the maps is kept only where every cell's
transmittance between fixed ends is declared key-free (`FIXED_TRANSMISSION`, or the cell is empty)
and every mapped pencil is parallel (the points and the edge choices of an area lamp's bins are
keyed); it is decided from these declarations and never from what one draw happened to give.

**What each repetition still draws.** The connections to the sources that have no map and the broad
part of a source, the continuations and the turned light, the shifts of the directions, the samples
of the calibration, and everything after the first event.

Each repetition is still calibrated by itself and the calibrations are not combined: the calibration
is not linear (it holds a quotient), so the mean of the calibrated pictures is not the calibration
of their mean, and the spread of the repetitions is the spread of the whole estimator only if each
one is a whole estimate.

With `R = 1` nothing is kept and the numbers are those of a read that keeps nothing.
