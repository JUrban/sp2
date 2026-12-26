# An unconditional estimate for complete D7 layers in nine dimensions

**Theorem.** For complete parallel $D_7$ layers over the plane with arbitrary, independently rotated translation lattices and arbitrary shifts, minimum separation $\sqrt2$ implies upper number density at most $10000/9911<1.009$. This improves the [previous $25/24$ estimate](../general.md). The sharp goal of one remains open. [A six-layer example](motif.md) has full ordinary cell area below $0.49761$, so individual ordinary cells cannot reach the target. [A reflected pair](weak.md) also rules out redistributing these areas along edges of length up to $0.736$.

In fact every ordinary projected Voronoi cell in its disk of radius $9011/16384$ has area at least $9911/20000$. If the two nearest distances sum to at least $9011/8192$, [the far proof](far.md) gives at least $0.497$ already in a disk of radius $1/2$. Otherwise [the close-pair proof](near.md) uses the two nearly opposite half shifts, then [bounds the clipped caps](cells.md) between their bearings.

The ordinary cells are disjoint up to boundaries, so counting in enlarged squares bounds the planar upper density by $20000/9911$. Each layer has covolume two and a uniformly bounded fundamental tile, giving the theorem by [the cube and ball count](../../a01/README.md).

## Verification

Run the following from the repository root with python-flint, NumPy and a C++17 compiler supporting 128-bit integers.

```sh
venv/bin/python -B sprint/a07/general2/far.py 49700000 9011 2 8 3000000
venv/bin/python -B sprint/a07/general2/run.py 49555000 9011 200000 4096 4506
```

The [far log](far.log) and [close-pair log](near.log) record the checks. No proof assistant is used.
