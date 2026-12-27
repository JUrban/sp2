# Which parts of the four-dimensional argument help here?

Research notes of 27 December 2026. All numbers from the searches below are exploratory.

[Manvir Jaswal's 15 December preprint](https://manvirjaswal.github.io/papers/sphere-packing-dimension-4/)
splits its argument between a cell-volume inequality and a bound on a weighted sum.
A useful point for dimension 16 is the way Sections 3 and 4 isolate and mark an
exceptional direction. The proof gets more constraints from the relative positions
of the other neighbors about that direction. There is also a separate stability
argument at the extremizer. See also the [other 4D manuscript](https://hexagonmath.org/pdf/2612.02146v1).
I have not independently verified these proofs.

A nonnegative radial weight worth one per touching neighbor with a universal
local upper bound of 4320 would in particular prove the unrestricted kissing
bound of 4320. For a test with more flexibility, replace this weight by the
values of our modular function on the first two even shells, proportional to
(368/9 + .71, 1). The target on these shells is
(368/9 + .71) times 4320 plus 61440. Other distances also have to be
accounted for in any density proof.

## Numerical experiment

Each shell has a variable size. For each pair of shells use a distribution
of squared distances between points in the shells. Impose positive semidefinite
Gegenbauer moment matrices, with a vector of shell sizes in degree zero.
For an average over centers, triangle counts with three modeled side lengths
are symmetric between the three choices of root. Impose those linear equations.
Normalize by the square roots of reference shell sizes. Test the following with
one BLAS thread, CVXPY and Clarabel.

    for c in 4 8 10 12
    do
        for n in 2 3 4
        do
            python shellmix.py 27 "$c" "$n" "$n" 0 6 41.599
        done
    done

Here 27 is the largest degree, c is the squared cutoff below which only
even squares are included, n gives shells 4,6,...,2n+2 and the second n
requests triangle symmetries for all these shells. Change 0 to 1 to print
the larger masses. The grid frequency is roughly 6 per unit squared distance.
The last argument is the first-shell coefficient. The following ratios use the
rounded coefficient in both numerator and denominator.

| cutoff | 2 shells | 3 shells | 4 shells |
|---|---:|---:|---:|
| 4 | 1.5201 | 1.5201 | 1.5201 |
| 8 | 1.1385 | 1.1374 | 1.1374 |
| 10 | 1.1370 | 1.1368 | 1.1367 |
| 12 | 1.000044 | 1.000017 | 1.000004 |

These are floating point optima of a discretized relaxation. Several runs
report inaccurate termination, especially near 1. The grid omits admissible
distances and the relaxation omits geometric conditions, so the numbers
give neither proved bounds nor constructions. The independent script
kshort.py evaluates three modular basis functions near the short shells by
removing the principal terms of a convergent expansion before quadrature.
It is for exploring alternative weights.

## Priorities

* Keep the Fourier comparison, which already handles the global volume term.
* Use a marked pair of nearly opposite contacts. Their sum has a very short
  list of possible positive projections on the remaining contacts under the
  hypotheses of the cutoff 12 paper. The moments spent in that direction
  compete with the number of unpaired contacts one can have at the same root.
* Price the ends of finite contact progressions directly in the search for the
  angular coefficients. A good inequality for a complete progression can be
  unnecessarily expensive after truncation.
* The remaining gap just above squared distance 10 is visible in the table.
  To close it one needs more than a few extra unmarked shells. Test marked
  configurations or bounds on the cost of extending each offending triangle.
