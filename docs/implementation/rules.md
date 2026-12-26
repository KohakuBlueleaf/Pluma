# 0. Rules that hold everywhere

Seven rules hold in every stage. They make a result depend on the scene and on the counts the
user gives, and on nothing else: not on a hidden threshold, on the scene's size or placement, or
on the order of the work. The code cites them as 0.1 to 0.7.

1. **One real type and one list of numerical thresholds, both the user's choice.** Every
   real number is a `Real` (`core/real.hpp`); no other floating type is written anywhere.
   Colour is three independent channels.
   - *A threshold has a name.* Every number that exists because of rounding or truncation is a
     member of one structure (`core/numerics.hpp`), which says in one line what it guards and
     relative to what. No such literal stands in the code or in a check. Examples: a sliver's area
     against its grid cell, the distance below which two vertices are one, a tie at a plane or at a
     square's boundary, the weight at which a walk or a chain of sharp events is cut, the
     tolerance an identity is held to. Statistical bounds (a number of standard errors) and
     counts are not of this list.
   - *A threshold has a default under each type* (the table in `core/numerics.cpp`): a literal under
     double precision; under single precision the same literal where it is no rounding threshold
     (a weight, a share, a count), and otherwise a stated formula of the type's epsilon.
   - *Single precision is the type of use and the default.* Double precision is for research: it is
     built only with the CMake option `BOLT_RESEARCH_FP64` and run only when asked for.
   - *The user chooses at start-up*, in this order: `--dtype=fp32|fp64` (default `fp32`),
     `--numerics=FILE` (lines `name = value`), the positional arguments, the keys. An argument a
     program does not take is refused with one sentence, never ignored; nothing is rescaled for the
     user. A product's header records the type and the values that made it.
2. **No length is a parameter.** Bins are given as counts; tolerances are relative to the
   quantity they guard (a part's area against its bin's area, a distance against the cell's
   extent). A scene scaled by 10 or turned by any rigid motion gives the same result up to
   rounding and to the sampling pattern's own symmetry.
3. **No offset stands in for a decision.** A ray is never moved by an epsilon to get off a
   surface or across a face. Which cell owns a point, which bin holds it and whether a surface
   in a face's plane is met are decided by exact rules in the face's own two coordinates
   (sections 2 and 3).
4. **A point of a face belongs to exactly one bin and one part.** Intervals are half-open
   (`lo <= u < hi`; the last interval of an axis is closed), and both cells of a face use the
   same rule on the same coordinates.
5. **Every stage writes its product to a file** (numpy `.npy` arrays and one `.json` header
   of sizes and index maps) and can be run alone from the files of the stages before it.
6. **Determinism.** A sampling pattern is a function of what it samples (the cell's key, the
   entry's index, the pixel) and of nothing else; two runs give identical bytes.
7. **Nothing global reads a cell's content.** The stages outside `frontend/` see regions, faces,
   entries and the cell contract's answers. They test no triangle and read no material.
