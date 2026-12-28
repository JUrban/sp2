# Quadratically many violations in each cone

December 28 at 05:52 UTC. Proposed extension of [the removal argument](removal.pdf). Fix an open cone of positive angular radius, a cube of side $R$ with an edge parallel to its axis, and any cutoff $D\ge0$. Count violations of the squared-distance intervals among displacements in the cone of length at least $D$. With $d=16$ the target bound is
\[
 16n+\kappa\int b
 \le R^d+C(1+D)R^{d-1}
         +C R^d (M/R^{2d})^{1/(d+1)} .
\]
This would give a positive fraction of violations in every prescribed cone at distances comparable to the radius in any high-density sequence.

* Remove vertices of violation degree above a small fixed fraction of $R^d$. Their number is bounded by the error term. Divide the cube into a fixed grid of small cubes. A vertical stack with few heavily occupied cells has a trivial bound by separation and its empty volume. In each other stack we can find, for every heavy cell $A$, two further heavy cells $B,C$ such that all cross differences between any two of the three meet the directional test in one orientation.
* On the finite rounded grid $A,B$ both have large Fourier sums on $C$. They are covered by boundedly many translates of a common set of almost constant characters. Their sumset is small and $A$ is covered by boundedly many translates of $B-B$. The pair of cells $A,B$ already has a bounded partition of the rows of $A$ on columns $B$. Subdivide according to row phases at the finitely many translation vectors. This bounds row variation on $A$ itself.
* Take a maximal matching of short bad pairs within $A$. With $k$ starts in the same class, partition into tubes of width $w=\alpha k/R^{d-1}$, $\alpha$ sufficiently small. If $w$ exceeds $D$ and the short cutoff, at least a constant times $k^2(w/R)^{d-1}$ pairs of starts share a tube but are far enough apart axially. This is Cauchy on tube occupancies minus the $O(kw^d)$ close pairs. Each yields a distinct violating pair by substituting the farther start for the nearer one in a short bad pair.
* Delete the matching endpoints and apply the modular stability theorem on each cell with a buffer. The boundary and deletion counts give the claim.
