# 8. The truth for the stages

Every stage is held against the same quantity made by another route: light particles counted on the
faces, dense lines, or a closed form. This section says how each truth is made.

- **Particles.** Light particles from the emitters are counted where they cross faces, flux by entry, by two
  walks. Those that follow the cells' own ray form (`particle_tally`, 6.5) are counted apart for "no line
  of a cell's row yet" and "at least one": the lamp end `S` (the particles' first exit after that line, by
  out-entry), `u` and `xu` are held against these counts entry by entry, with the counts' own standard
  errors. Those that are cell-free follow the control's own walk: the flux that the cells' ray form carries
  through every face is held against them (`ray_form_truth`).

  `S` must hold within the noise at every `n` and `K`: its lines blur nothing.

  `S` lies on the unknowns a cell's row names (the formula kind's rows name its private unknowns),
  the particles count a first exit on the out-entries: the model of that comparison is S on the
  out-entry plus the cell alone solved with S as its source (its blocks, the private -> out blocks
  of a chosen cell scaled by its exit share, no other cell), and a cell's operator alone is held
  with the relation applied on every unknown, the private ones included.

  The particles' sources are drawn in proportion to their power: an emitter's triangle by its area
  times the channels' sum of its emission (the tracer's own source table), a point uniform on it, so
  that every lamp particle is born carrying one constant flux, `pi P / count` in the channels' sum
  (`P` the sum over the emitters of area times that sum), in the colour of its emitter; the
  environment's particles are born with one constant flux likewise, `L pi R^2 4 pi / count`. A
  particle's weight at birth is therefore one constant, and the weights a count meets after it are
  the laws' alone.

  Drawn by area, a small bright lamp among large dim emitters would be a rare particle about a
  hundred times heavier than the rest: an entry it lights is a few rare heavy crossings, its mean
  right and its batch error far under-read.

  The particles are the cell-free ruler of every stage that works on the faces: they follow the
  Scene's own triangles, materials and media (the path tracer's laws, 13), never a cell, and count
  what crosses a region's face.

  A crossing is one record handed to a callback, in the order along each particle, all of one
  particle's crossings on one thread: the region and face, the point in the face's own two
  coordinates and in the world, the direction (unit, the way the line goes), the flux (linear, three
  channels), the particle's index (the number it is keyed by) and the crossing's ordinal among its
  own (0 for its first), whether the particle has had a smoothing surface event or a scattering in a
  medium since it started (`scattered`: a sharp surface or free passage is not one), the sharp
  surfaces since its last smoothing event, and what happened in the visit to the region. A
  particle's start is its ordinal 0, wherever its emitter lies (in a face, inside a region): nothing
  is inferred from the first crossing.

  Three identities hold the particles themselves.

  (1) On every scene of the list (the rooms, the kit's stages, the textured, rough and mirror
  scenes, the medium and the environment) the ledger closes (global, by region, and against the
  callback's own sum, to 1e-12 of the power).

  (2) law by law, the flux through a face of a region is an integral the path tracer's estimator can
  also take, the adjoint, `A pi mean(L)` over points uniform on the face and directions
  cosine-weighted about its normal with `L` the estimator's own estimate of the radiance that
  arrives there (its next-event estimation and its walk, the law of every surface and medium it
  meets), and the particles' count of it (batches give its error) agrees by face, into and out of
  the region, within 4.5 standard errors of the difference, on one small scene a law: Lambert,
  mirror, the metallic-roughness law at two roughnesses, a texture, smooth and frosted glass, the
  medium at g = 0 and g = 0.7.

  (3) a face a surface lies in is left out of (2) (the radiance at its plane is the surface's own).
- **The reference of a scene is made once and read.** The cell-free particles of a scene are traced
  once (`reference_store SCENE OUT`) and every crossing of a region's face is written to a file
  (`pathtracer/reference_store`): the point on the face in the face's own axes, the direction, the
  flux by channel, the ordinal among its particle's crossings, the region, the face and the flags
  (into, scattered, environment, born here), 40 bytes in 32-bit reals, a particle's crossings one
  after another; a header holds the scene's name and a digest of its regions, triangles and
  materials, so that another scene or another build is refused by a sentence, and a block a batch
  (its source, its particles, its crossings, its ledger). Nothing of `n`, `K` or a cutting is in it:
  any binning is made from it afterwards.

  A store is at most about 2 GB (a ruler reads it in seconds): the count of particles is the fewest
  of one million, what fits the bound at the crossings a particle a probe measures, and what fits
  twenty minutes of the cores, in 8 batches; the block header says it.

  The ruler that counts cell-free particles (`ray_form_truth`) reads the store and traces nothing; a
  ruler with no store says in one sentence how to make it. The rulers that follow the cells' own ray
  form (`particle_tally`) do not read it: their classes (line-carried, or past a line of a cell's
  row) are the cells'.
- **Lines for the table.** `G` is held against dense deterministic lines from each out-entry.
- **Analytic cases.** The furnace, a closed room with uniform emission and albedo: every pixel is
  `Le (1 - rho^N) / (1 - rho)` for walks cut after `N` events, to rounding, by the walk's own form
  of the direct light; every entry's radiance of `u` is `Le rho / (1 - rho)` (the reflected part),
  to the lattices' noise, its mean over the entries to rounding. Two parallel faces: the table's
  entries are the form factors' bin integrals.
