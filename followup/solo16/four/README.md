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
## Four-center experiment

In [edge_moments.py](edge_moments.py) use up to the first three short shells. For a fixed edge take neighbors with prescribed distances to the two endpoints and project perpendicular to the edge. For each harmonic degree the moment matrix indexed by these distance pairs is positive semidefinite. Average over choices of the edge. Identify ordered tetrahedron counts related by all permutations of the vertices. In particular when a long edge is marked one must include tetrahedra with the opposite edge also long. Omitting these terms in an early experiment gave invalid results below 1. The script here includes them.

~~~sh
python edge_moments.py 2 2 21 9 41.599 1 1
python edge_moments.py 2 2 21 9 41.599 2 1
~~~

The first numerical ratio is 1.12712 at spacing 1/2 in squared distance above 10. The next run includes contacts at one endpoint of a marked contact edge regardless of the distance to the other endpoint. This reduces the ratio to 1.09961. The corresponding restriction to a single contact set permits around 4807 contacts at mesh 1/4 in inner product. The gap cannot be explained solely by omitting the four-center constraints in the first experiment.

## Sums of contact pairs

At a center take two contacts $v,b$ for which $v+b$ is another contact. Then $v\cdot b=-2$. For any other contact $w$, the three products against $v,b,v+b$ belong to the allowed set and the first two sum to the third. For example $-2<v\cdot w<-1$ implies $b\cdot w\le0$. Use [closures.py](closures.py) to impose this on a grid, with 4320 contacts.

The last two parameters are hypotheses for numerical testing. At an edge $(0,v)$ its common contacts $b$ project to $b-v/2$ of squared length 3. Distinct projected contacts have products in $[-3,-2]\cup\{-1,0,1\}$. Opposite projected contacts correspond to sums as above. The first parameter limits the mean number of products strictly between $-3$ and $-2$ at a projected contact. Five works by Cauchy–Schwarz since $4k^2<3(k^2+2k)$ for $k$ such partners at any vertex and $k>0$. The second parameter bounds the number of lines after deleting one endpoint for each such pair and counting opposite pairs just once. The parameter 204 is an extra hypothesis. The even polynomial $t^2(t^2-1)$ on the sphere of squared radius 3 in dimension 15 gives that bound when the remaining products between different lines are $0,\pm1$. Product $-2$ is also possible here, as discussed in [the correction](../annulus/marked/README.md).

~~~sh
python closures.py .25 9 -1 1 CLARABEL 5 204
python closures.py .25 9 -1 1 CLARABEL 0 204
python closures.py .25 9 -1 1 CLARABEL 0 140
~~~

Even with the first parameter set to zero, at 204 there are still about 475 nonintegral products per contact in the relaxation. With 140 the number appears to drop to zero. A general bound of 140 on the projected lines alone is **false**. The [Ericson–Zinoviev configuration](https://spherical-codes.org/code/15/320) in [Cohn's data](https://dspace.mit.edu/handle/1721.1/153543) has 320 points. In the [integer coordinates](https://spherical-codes.org/coordinates/15/320) divided by $\sqrt2$, the diagonal is three and the off-diagonal entries are $-3,-1,0,1$, giving 160 lines. Any use of 140 needs additional structure from the rest of the packing. All these optimization experiments use sampled variables, give no certificates and imply no constructions.
