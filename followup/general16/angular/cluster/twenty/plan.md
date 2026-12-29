# The gap at twenty

29 December, 18:32 UTC. The [nineteen-point theorem](../../stress/README.md) provides the missing bound on an edge. Normalize as in [the matching proof](../README.md) and suppose $s\le4$. Deleting a vertex leaves total weight at least $161/64$, so every weighted degree is at most $95/64$. For a given edge of weight $b$ with $t$ other weight meeting it, evaluate $I-B$ on the centered indicator of its endpoints. This gives
$$
 80b\le90-s+10t,\qquad
 t\le2(s-161/64-b),\qquad b\le1.156875.
$$

Use a maximum weight matching of four pairs, and take as primary coordinates the four deficits $\delta_i=1-b_i$, of sum $D$, and upper bound one. Projection rounding gives $L\le D\le6/5$ for total residual weight $L$. Test vertices of small polytopes. At fixed deficits, residual vertices use at most two edges.

* For residual weights at most $3/5$, sort deficits in increasing order and use $-D/2\le\delta_i\le3D/2$ from the first block. Split at $D=3/5$. Add to the Schur trace half its value on the projection of the last coordinate. This fixes two failing vertices with a large deficit.
* When one residual edge has weight $x\ge3/5$, use $x$ as an extra variable. On any matched pair $i$ it touches, $x\le1/2+\delta_i$ by deletion. Also $x$ is bounded above by the total matched weight it displaces. A singleton-singleton edge can displace any pair. After these conditions the usual trace looks sufficient.

All sampled vertices pass by a positive margin. Need exact enumeration and an audit of the budget and convexity. Try small positive excess as in [21 points](../more/README.md). If this works, combine with the other ranges and return to what these estimates might buy for arbitrary packings.
