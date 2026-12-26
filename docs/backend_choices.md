# Choosing a solver and a reader

Choose `solve=standard|compressed` and the reader independently; the default is `standard` with `reader=flight`. This page is
about the two solves. The readers read the same solution in other ways: the two integrations over the hemisphere (rank and
finite angular domains), Field, Ray, Hybrid, Flight and Quill ([`readers.md`](implementation/readers.md) 7.1, READ2).
`read=lookup|lines` selects the underlying read operation. The examples in `cpp/examples/four.sh` use separate tags so that
different settings never overwrite each other.

Use fp32 for rendering. To reproduce the single-precision settings on a build
without the updated built-in numerics, put `--dtype=fp32` followed by
`--numerics=cpp/configs/numerics_fp32.txt` before the scene name, from the repository root.

Changing only `solve` does not change the correction order (`order`, 2 by default). Readers are compared on one solve, by
`read_bench`:

```
read_bench two_lamps 480 270 ref=reader=rank list=reader=flight
```

## Compressed solve

- **Mathematics.** Write the fine iteration as `u' = b + F D u`, with `D u = u + H u`.
  Only combine inputs when their downstream responses agree, so `F R P = F`.
  The iteration for `x = P D u` is `x' = P D (b + F R x)`.
- **Framework.** Sparse transport, source terms, callbacks and accepted corrections
  are those of the fine problem. A changed right-hand side is solved anew.
- **Concept.** `P` sums equivalent inputs on a piece. `R` injects the sum at one
  representative; private and unproven inputs stay separate.
- **Logic.** Compare actual sparse response columns including the active relation.
  Recover the full field and certify its residual using the original operator before publishing.
- **Intuition.** The next interaction cannot tell those inputs apart. This reduces
  iterated coordinates, not necessarily runtime, storage or the number of fine outputs.
