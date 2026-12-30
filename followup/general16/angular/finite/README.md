# Finite packings through twice the dimension

[Main proof and induction (8 pages)](finite.pdf) · [LaTeX](finite.tex) · [Plan](plan.md)

For $3\le d\le16$ and $1\le m\le 2d$, the minimizing set of $m$ separated points for the sum of squared distances to their centroid is unique up to isometry. Theorem 2 gives an explicit stability estimate. For minimum distance two in dimension sixteen the answer is as follows.

| Number of centers | Minimum moment | Configuration |
|---|---|---|
| 1 through 17 | $2(m-1)$ | Simplex |
| 18 | $34+1/4$ | Simplex plus one reflection |
| 19 | $36+161/304$ | Simplex plus two reflections |
| 20 through 32 | $2m-2(32-m)/m$ | $m-16$ opposite pairs and $32-m$ singles on orthogonal axes |

For reflections, retain all simplex vertices and reflect each chosen vertex across its opposite facet. This is a finite packing problem. It leaves the optimal **density** of arbitrary packings open.

A separate [288-center theorem](../bases/README.md) goes beyond twice the dimension with an extra pairing hypothesis.

## Short review path

1. Read [the table and proof](finite.pdf). Section 3 propagates the answer once the matching wins. The proof uses deletion of a point followed by spectral rounding. Sections 4–6 give explicit stability, including for the positions in space.
2. [Two affine relations (7 pages)](../stress/three.pdf) handles $m=d+3$. Check the second order necessary condition on page 3 and the use of a stress that may depend on the velocity.
3. [Projection to matching](../cluster/matching.md), also on page 3 of [the original proof](../cluster/cluster.pdf), is the only input from the older matching argument. It uses Edmonds' matching polytope theorem.
4. [Three affine relations (6 pages)](../cluster/twenty/twenty.pdf) handles $m=d+4$ in dimensions 4 through 16. The [finite checks](../cluster/twenty/README.md) at this step suffice for the whole range of both theorems. All dimensions up to eight in the statement can omit step 4, using the propagation from $d+3$.

The older [21-point proof](../cluster/more/extra.pdf) and [more general result for sizes above $4d/3$](../cluster/cluster.pdf) provide separate evidence for some of the cases. Neither numerical calculation is needed here. All results are research drafts awaiting external verification. Historical priority is undetermined.
**Check the examples.** Run the standard-library program `python3 -ISB examples.py` to test all 266 constructions using rational coordinates in a Euclidean space and the specified subspace dimensions. The [test](examples.py) covers direct centering, separation, the moment table and the stress entries for two reflections. See [examples.log](examples.log). This does not verify the lower bounds.
