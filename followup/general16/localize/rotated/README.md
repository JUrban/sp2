# Two translates after an arbitrary rotation

[Seven-page proof](rotated.pdf) · [LaTeX source](rotated.tex) · [Original plan](plan.md) · [Verification](verify.sh)

This settles the two-translate test in Section 10 of the second January 1 reader memo. The minimum site separation is two. Let $B$ be any Barnes–Wall lattice of covolume sixteen. Suppose that the squared norms in $B+\tau$ are integers at least two. This includes every pair of full translates in a common reciprocal Barnes–Wall grid, with arbitrary orientation of $B$.

* Whenever any cross squared distance is odd, the vectors of length below two in $B+\tau$ have differences generating all of $B$. The only periodic optima in this case are the two unmixed copies. In particular none of the proposed selections constant on cosets of the conflict subgroup can produce an odd squared distance.
* For every periodic packing in this union, let $\eta$ be the density deficit relative to $1/16$. For **any one** displacement from the first copy to the second of squared norm five the frequency per first-copy candidate is at most $\eta$. For squared norm seven it is at most $2\eta$, or just $\eta$ in the all-odd case. There is a linear cost in the displacement length for all shells. The proof gives local counting inequalities also valid in finite regions.
* An arbitrary nonperiodic displacement function can still give density $1/16$ and a pair at seven. The explicit example on pages 4–5 explains why a boundary allowance matters.
* Page 7 counts the four kinds of shifts in any one grid using two binary dimensions. There are actual embeddings for which 240 out of 255 nonzero shifts have order four.

The earlier [index-two classification](../../reflectcode/folded/README.md) includes the order-two part. The [wall paper](../walls/walls.pdf) gives a shorter proof of generation by the 512 neighbors and deals with several unrotated phases. The new proof handles order four as well and is independent of these two proofs. The case of an arbitrary packing on the entire grid remains open here.

## Checks

Run `bash verify.sh` here with Python 3.10+ and a C++20 compiler such as GCC. Rebuild the paper with two passes of `pdflatex rotated.tex`.

* [Enumeration of offsets](conflict.cpp) · [Counts](conflict.log). This independent check considers all 8192 normalized even-norm shifts, including the zero shift and shifts with an inadmissibly short neighbor. Its class key records the parity mask modulo affine words and the sum modulo four. It independently checks generation for every mixed and all-odd case. The analytic proof does not depend on these checks.
* [Orbit reduction](orbits.py) · [Fifteen representatives](orbits.log). This uses only moves preserving the model, with no assumption that they exhaust the automorphism group.
* [Short paths](paths.cpp) · [Counts](paths.log). This finite test is used in the quantitative path bound. Internal coordinates are doubled integers. Each log line headed by a squared norm uses the enumerating scale, twice the unit-ball squared norm. The field `bad` counts displacements missing from the threefold sum. The field `fail` counts those missing even after the indicated extra two edges. All those last counts vanish. The multiplicities of representations in the threefold sum are also given as a range.
