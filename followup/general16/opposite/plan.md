# A simultaneous test on opposite diagonals

January 1, 23:03 UTC. Return to the unrestricted problem. No grid hypothesis.

## Diagnostic

Counting centers in one ball about a Lebesgue probe, using the first three moments predicted by the [numerical multipliers](../tapered/profile.log), did not separate the population. Even a collection of nested radii through just below $\sqrt2$, with all mixed moments of total degree through three and a necessary rank and norm condition on the radial counts, gave a minimum volume near 10.46 per center (8 radii). The target to separate this fit is about 10.54. The computation was approximate. In particular it uses only the represented triples.

A different support test on the *same* numerical multipliers gave a much larger relative discrepancy. Keep the four almost equal sides of a quadrilateral and count its two diagonals. In a coarse model with exact sides, ten diagonal values and through degree sixteen in the transverse dimension, the common counts squared times 0.968 are individually possible. Requiring agreement for the two diagonals reduces that multiplier to 0.774. The radii have been binned and some small masses left out. This is a reason to do a real optimization, with no conclusion about its outcome yet.

Earlier inputs include [the opposite diagrams on links of a single star](../mean280/clique/README.md), [the overlap lemma](../diamond/README.md), and [the long-edge shares](../flat/criterion.md). Here the base can be an arbitrary pair in the full packing. We use both conditional transverse tests and require their off-diagonal terms to cancel across all four-sites.

## An inequality for finite packings

Use minimum separation one. All distances in this section are squared. Pick $0<e<1/8$ and any $h\in[0,1]$ supported in $[1,1+e]$. For base $(x,y)$ of length parameter $s$, each other point $i$ has weight $w_i=h(r_i)h(u_i)$ from its squared distances $r_i,u_i$ to $x,y$. Put $W=\sum w_i$. For every $1\le s\le3+4e$ take
$$
 F_s(z)=\sum_{j=0}^d c_j(s)P_j^{15}(z),\qquad c_j(s)\ge0,
$$
where $P_j^{15}(1)=1$ are zonal polynomials. Write $c=c_0$. Allow linear lower bounds
$$
                  c(s) W^2\ge A(s) W-B(s)
$$
valid for all $W\ge0$. For instance take $A=2cL,B=cL^2$. Outside the interval use zero. For $R_s=1-s/4$ put
$$
 J(s,t)=[-1,1]\cap[1-t/(2R_s),1-(t-e^2)/(2R_s+2e)].
$$
Assume that for $s,t\ge1$ with $s+t\le4+4e$,
$$
        F_s(z)+F_t(z')\le0
   \qquad(z\in J(s,t),\ z'\in J(t,s)).
$$
Then the following sum over ordered distinct pairs is nonnegative.
$$
  \sum_{x,y}\left[B(s)+\sum_i w_i\left(F_s(1)w_i-A(s)\right)\right].
$$

Indeed each point $i$ with positive weight has axial coordinate $(r_i-u_i)/(2\sqrt s)$ about the midpoint and squared transverse length $R_s+(r_i+u_i-2)/2-(r_i-u_i)^2/(4s)$ in $[R_s,R_s+e]$. The squared distance of two such projections is between $t-e^2$ and $t$, for $t$ their squared distance. Their normalized product belongs to $J(s,t)$ by the cosine law, increasing in both projected radii since $t-e^2>e$. The two diagonals satisfy $s+t\le4+4e$ by the parallelogram identity with midpoint error. The addition formula gives $\sum_{i,j}w_i w_j F_s(z_{ij})\ge c(s)W^2$. Each off-diagonal term has the same product of four weights on reversing the roles of the diagonals. Adding and dropping their nonpositive total proves the assertion. No assumption on the supports of the two diagonals is needed apart from the stated sign condition.

## Test in the density optimization

Add $B$ to the radial kernel in the [criterion](../../solo16/universal/criterion.md). On a triangle with opposite edge $s$ add $2 h(r)h(u)(F_s(1)h(r)h(u)-A(s))$ before dividing by the short weights in the corresponding chart. On a long edge the radial sign and the budget for negative contributions both use the changed radial kernel. Check the effect after refitting. First test on a coarse set of knots, including independent tests with and without the reversal condition, then handle the full continuous domains if the gain survives.
