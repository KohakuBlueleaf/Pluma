# 11. Sharp events (the stage after the diffuse chain)

Formulation 6.4: a vertex is **sharp** when its response is a finite set of branches (free
passage, a mirror, a smooth dielectric) and **smoothing** otherwise (a diffuse surface). Free
passage is the first sharp event and the chain above already treats it by the rules below;
this stage adds the sharp surfaces. The first kind is the **mirror**: one branch, the
reflected direction, weight `k` in [0, 1) per channel.

**One principle.** Light that has met no smoothing event since its source (class 0, the sharp
carrier) is carried by lines, never by bins; the field carries only light that has met one.
Everything below is that sentence applied at each stage.

- **The mark.** A line carries its weight and a mark: the number of smoothing events so far
  and the number of sharp surface events since the last smoothing event (free passage does
  not count: next-event estimation sees through it).
- **A cell's ray form.** The contract's question is unchanged: a line enters, starts or leaves
  a surface, and the cell answers exit, surface or absorbed. A sharp surface inside the cell is
  the cell's own matter: the cell follows the branch itself, multiplies the weight, counts the
  sharp event, and goes on, so that the "surface" it answers is always a SMOOTHING vertex. The
  answer carries the weight and the count of sharp events passed. Nothing outside `frontend/`
  learns what a mirror is.
- **Emission met by a line** is counted when the line has met no smoothing event yet, or has
  passed at least one sharp surface since its last smoothing event; otherwise it was already
  counted by the next-event estimate of that smoothing event (the classical rule).
- **The control** is path tracing with that rule: at a mirror the path continues with weight
  `k` and draws no emitter point.
- **A cell's field form.** `F0` holds the exits that met no smoothing event inside the cell,
  free passage and mirror branches alike (the cell's sharp part in bins: it carries only light
  that is already smooth); `F1` the exits after at least one smoothing event.
- **The lamp end.** A source's lines are walked through free passage and through sharp
  surfaces to their first SMOOTHING event, and on through that cell to its out-entry: a
  caustic's light enters the field there. No change of form.
- **The read, camera end** (CAM): the camera's line follows sharp branches with its weight to
  the first smoothing vertex and reads there; a chain that ends on an emitter adds its
  weight times the emitted radiance.
- **The read, the gather.** A gather line that passes a sharp surface has light on it that no
  one else reads: the unreflected light of a lamp arriving through the mirror (the caustic
  seen at `p`). So after a sharp surface the line is followed as a line to its first
  smoothing event, emitter or the sink, and adds the emitted radiance (or `L_env`) it finds,
  with its weight; where it crosses a face and the rule of section 7 lets it read, it also adds the
  field there, once. Before any sharp surface the rule of section 7 stands (the lamps'
  straight light is `E_dir`'s).
- **Identities.** Traced = control path by path, mirrors in the scene. The mirror furnace:
  every surface, diffuse or mirror, emits `Le` and returns the share `rho`: by the walk's own
  form every pixel is `Le (1 - rho^N) / (1 - rho)` to rounding. A mirror flush in a wall: the
  picture seen in it equals, in the control, the picture of the reflected room through the
  reflected camera times `k` (within noise). The lamp end against particles within the noise
  (particles follow the branches). The ledger. The read's walk on the traced estimator's
  numbers equals it.
- **Cases settled.** A mirror lying in a face shared by two
  cells belongs to the cell its front looks out of (the ownership rule, unchanged); its back,
  if it is one-sided, absorbs, as any surface's back does. A chain of sharp events is cut at
  its `(N+1)`-th, `N` the walk's cut for the largest weight in the scene, mirrors' `k`
  included: the weight lost is at most `k^N <= 1e-9`; the cut holds across cells (the counts
  of the passages a line composes add). A mirror that emits emits as a diffuse emitter does,
  but no next-event estimate draws it (a shadow ray cannot pass a sharp surface): its light
  is counted where a line meets it, and the cells' emitter lists hold smoothing emitters
  only. The mirror furnace holds every pixel in `[Le (1 - rho^N) / (1 - rho), Le / (1 -
  rho)]`: a path may pass more than `N` events in all (smoothing and sharp are cut apart),
  so the series' own value is a bound, not an equality.
- **Scenes.** A mirror lying in a wall's face; a mirror box standing on the floor; a tilted
  mirror that throws the lamp's light onto the floor (a caustic with a hard outline, seen
  directly and in a second mirror).

Not in this stage: a smooth dielectric (two branches: the same rules, the branch drawn by its
Fresnel share; 13.2), and a lobe that is neither a finite set of branches nor wider than a
direction square (rough reflection; 13.1).
