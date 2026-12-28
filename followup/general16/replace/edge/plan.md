# Replacing the size cutoff by a contact condition

For an arbitrary set of deletions $D$ from a reference packing $X$ of the [finite change theorem](../README.md), let $A(D)$ count its **ordered** pairs at distance two. Seek an absolute $k>0$ such that
$$
                  k\,|E|\le A(D)
$$
whenever the inserted points $E$ are admissible. Then a counterexample must have a dense contact graph on the deleted sites. For applications to infinite packings one can apply the inequality in a ball to the insertions there and all deletions in the ball enlarged by two.

## Local comparison

At each $x\in E$ let $S_x$ be its conflicts among $X$, necessarily contained in $D$. For each contact $d,d'$ in $D$ consider all $x$ conflicting with both. Write $\rho=|x-(d+d')/2|^2=(|x-d|^2+|x-d'|^2)/2-1$. Find a function $\psi$ on $[0,3]$ such that

1. The sum of $\psi(\rho)$ over such $x$ is at most one for each contact. This is a question about a separated set in a ball of radius $\sqrt3$.
2. The sum of $\psi(\rho)$ over the ordered contacts of $S_x$ is at least $k$ for every $x$. This can use integrality within $S_x$ and a lower bound for a one-point weight via the vacancy projection calculation.

The signs of $\psi$ are unrestricted if the first inequality works on every subset. A spherical positive semidefinite test on each side converts both inequalities to polynomial ones. Sharing $\psi$ makes this a single semidefinite program. Preliminary sampled results are encouraging. A scalar matrix test with a penalty only for contacts in the deleted set performed poorly.

## A limitation and a benchmark

Insert a shallow hole $x$ of Barnes–Wall. Its 32 conflicts form a cross polytope, with 960 ordered contacts and $\rho=1$ throughout. Two antipodes at radius one are allowed in the first test, so $k\le480$. In a full shell of 4320 deleted contacts about one reference point, each deletion has 280 contacts in that shell. Passing 280 would give a useful scale for this method. Reaching 4320 by this comparison alone is impossible.
