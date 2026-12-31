# Counting by the distance to one real point

December 31, 21:41 UTC. Try to cut the denominator ladder on the dyadic side. Use the same hypothesis as in the [anchor theorem](../README.md) for a subset of one even unimodular lattice $L$. A real point $t$ qualifies when $\sin(\pi|x-t|^2/2)$ has one weak sign on all chosen sites $x$. To exclude any odd quarter anywhere between qualifying points it suffices to force all of them into $L/2$. Try first $8t\in L$, with no norm requirement. This order arises when three nested choices lead from $U/\sqrt8$ to an even unimodular lattice with steps rescaled by $\sqrt2$ at each choice.

## Checkerboard

Separate the two coordinate cosets of $D_{16}^+$. Record the phase $h(x)=|x-t|^2\bmod4$, restricted to an interval of length two. An opposite-parity vacancy counts at most two incident coordinate unit steps and two must be opposites. Record the residue $h(z)\bmod2$ of the vacancy. A positive step from $x$ in direction $i$ lands at residue $h(x)+1+2a_i$ where $a_i=x_i-t_i\bmod1$ is fixed on the coset. A second center through this vacancy would have phase $h(x)+4a_i$. Bound the capacity taken by this possible pair below by the maximum of the two occupation rates. The sum of maxima is a small LP. The first experiments give at most 0.757 of the unrestricted optimum on this lattice for orders four and eight.

## Product of two copies of E8

Freeze a factor and the sign rule becomes a test with an arbitrary additive constant on the other factor. Use the factor where the order is maximal. Record the position modulo twice E8 and the phase, averaging by the reflections that preserve the test point. For an ambient site use inequalities on its occupied root neighbors. These roots have pairwise nonpositive dot products.

1. For a real function $a$ on roots with $|a|\le3/5$, odd under negation and with sum at most one on every zero-sum triple, the total of $1+a(r)$ on such a root set is at most 16. For a component of size $j$ and rank $j-1$ with $j\le4$ the roots sum to zero. Merge an adjacent pair to its sum until two opposite roots remain, losing at most one at each merge. For $j\ge5$ use $8j/5\le2(j-1)$. Full rank components give the bound directly. The initial proposed use of $|a|\le1$ failed because a star of type affine $D_4$ has a dependence with unequal coefficients.
2. On the same root set $\sum\max(0,r\cdot v)^2\le2|v|^2$ for every vector $v$, by squaring the corresponding nonnegative combination of roots.

Average each inequality on every position and phase class. Preliminary programs using these two families get close to 0.8 of the occupancy maximum. Need explicit rational certificates, a proof covering every translate and an independent arithmetic check. This would test the capacity of an even part, without yet bounding the discarded sites.
