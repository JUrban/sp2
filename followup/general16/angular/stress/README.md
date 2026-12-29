# Finite packings with two independent affine relations

[Proof (7 pages)](three.pdf) · [LaTeX](three.tex) · [Planning note](plan.md)

Consider $m=d+3$ points in dimension $d\ge3$, separated by at least $\sqrt2$. Their sum of squared distances to their centroid satisfies
$$
 M\ \ge\ m-1+\frac2m\min\left(3,2+\frac8d+\frac4{d^2}\right).
$$

* For $3\le d\le8$ take three opposite pairs in a cross-polytope and one point on each remaining axis.
* For $d\ge9$ take a regular simplex of edge length $\sqrt2$. Add two more points by reflecting two vertices in their respective opposite facets.

These are the only minimizers up to isometry. For unit balls in dimension sixteen the answer for nineteen centers is $36+161/304$. This is a finite packing theorem. The general density problem remains open.

The graph in the proof joins pairs at distance **greater** than $\sqrt2$. If the points span the space, the second order necessary condition forces maximum degree two at a minimum. The spectral and motion tests restrict the graph to three disjoint edges or a path on four vertices, together with isolated vertices. The tests do not assume rigidity or a unique set of contact multipliers.

**Points for review** include the sign in the strict alternative on page 3, dependence of the stress on the velocity throughout, the rank of the distance derivative on page 4 and the four-cycle on page 7. The proof is analytic and awaits independent review. Historical priority is undetermined. See also the cases [of one affine dependence](../cap/README.md) and [close to twice the dimension](../cluster/README.md).
