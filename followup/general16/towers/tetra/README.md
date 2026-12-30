# 4320 contacts with three free coordinates

**[Ten-page proof](tetra.pdf)** · [Source](tetra.tex) · [Initial plan](plan.md) · [Closing the estimate](closure.md) · **[Five-page strengthening](corners/corners.pdf)** · [Extension details](corners/README.md)

Use minimum distance two in dimension sixteen. At a single center suppose each contact vector projects either to integers or to half-odd integers along thirteen orthogonal unit directions. Its last three coordinates are free. The first part contributes at most 2272 contacts, the second at most 2048. These bounds are attained simultaneously. At 4319 or more contacts a single choice of the remaining axes makes the entire star integral in mutual inner products. It has at most one contact missing, and that position is uniquely determined even against arbitrary additions.

The strengthening allows just **2271 contact vectors** to have the integer projection property, with all other contacts initially unrestricted. It also recovers the upper bound from 1920 prescribed directions with an explicit tolerance, using three small polytopes. Each paper gives a consequence for arbitrary packings with a nonempty subset of sites satisfying a local hypothesis on 4319 near contacts in the subset. That consequence uses the [earlier missing-neighbor argument](../../round/missing/README.md). Nothing here establishes that a dense packing contains such a subset.

## Proof route

1. Average over choices of horizontal signs. In one cube the contact problem becomes a weighted count with five types. A triple has at most two free directions, and a fixed pair sees at most six pair and triple directions together. Account for all unoccupied slots.
2. A saturated pair gives a regular octahedron. If there are also singletons at one index, their free parts are corners of the dual cube. Three small cone estimates and the [classical kissing number in three dimensions](https://arxiv.org/abs/math/0410324) give the sharp weighted inequality. In fact for all $N\ge8$ the bound on $\mathbb Z^{N-3}\times\mathbb R^3$ is $2N+4\binom N3$.
3. At deficit one, a nonaxial triple would force a loss on too many choices of signs. See the matching argument on pages 7–8. Merely knowing one sign agreement can be insufficient because a second sign may disagree.
4. The half-odd count uses the tetrahedron bound in three dimensions at each unoccupied binary label. When the integer part is nearly full, its signed blocks force the half-odd part onto cube corners. The last reconstruction uses a punctured binary code and a moment argument.

## Checks

The main paper is analytic and uses no computed optimum. With assertions enabled on Python 3.10+ and the standard library, run the supplementary checks in Bash.

~~~sh
set -eo pipefail
for f in count examples; do python -ISB "$f.py" | diff -u "$f.log" -; done
cd corners
for f in vertices slice examples; do python -ISB "$f.py" | diff -u "$f.log" -; done
~~~

[The counting check](count.py) enumerates incident counts through a single bit in seven dimensions for a range of deficits, in addition to the caps and all four-cube boundary sizes. [The example check](examples.py) uses a linear and a nonlinear extended perfect code. It checks the block counts for every choice of three free coordinates at every distinct local block system, the tetrahedra on every unoccupied label for a selected triple of coordinates, every puncture and the uniqueness moments.

The mathematical proofs and programs are research drafts awaiting external review.
