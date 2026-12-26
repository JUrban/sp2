# A cluster theorem from squared triangle sums

Consider a finite planar set with a partition into clusters. Use $X_{pq}=|p-q|^2$. The following three conditions suffice for
$$
 |F|\le2\,\mathrm{area}\!\left(\bigcup_{p\in F}B(p,1/\sqrt2)\right).
$$

1. Within each cluster $X_{pq}\ge1$, and the three squared gaps in any triangle sum to at least **four**.
2. On pairs from different clusters specify symmetric lower bounds $h_{pq}\in[1/4,1]$ for $X_{pq}$. For any triple from three different clusters the three lower bounds sum to at least **$5/2$**.
3. For $p,s$ in the same cluster with $X_{ps}<113/100$ and $q$ outside it, require
$$
 |h_{pq}-h_{sq}|\le\frac{1-\sqrt{1-7(X_{ps}-1)}}{2}.
$$

In particular the third condition is automatic if one chooses a single lower bound for each pair of clusters. The first need only hold on triples contained in some open radius-$1/\sqrt2$ disk, except for the universal within-cluster pair bound.

## Consequence for continuous D7 shifts

Take complete common-frame $D_7$ layers in nine dimensions separated by at least $\sqrt2$. Write $S_{pq}$ for the sum of absolute coordinate rounding errors of the shift difference. The upper number density is at most one if there is a partition of the projected sites such that

* within each cluster $S_{pq}\le1$,
* between three different clusters $\sum(S_{pq}-2)_+\le1$, summed over the three pairs.

Thus **all pair values in $[0,1)\cup[2,7/2]$ suffice**, with arbitrary parities. The relation $S<1$ is then transitive by the triangle inequality and the gap in the allowed range. Every three different clusters have the stated bound because each coordinate contributes at most one to a triangle sum of $S$. One can likewise use $[0,1]\cup(2,7/2]$. The bound is sharp with two complementary shift classes on two planar unit square grids in checkerboard parity, displaced horizontally by $1/2$.

To prove this application, use $h=1-(S-2)_+/2$ across clusters by [the rounding estimate](../README.md), which gives the second condition. Within a cluster let $m$ and $Q$ denote the maximum and sum of squares of the coordinate errors. Choosing nearest integers of odd sum gives $X\ge1+2m-Q\ge1+(2-S)m\ge1+m$. If the sum is even, $X\ge2-Q\ge3/2$. This gives the pair bound. On a short edge of square below $113/100$ the parity is odd and $7(X-1)\ge S(2-S)$. As $S\le1$ and the function defining $h$ is $1/2$-Lipschitz in $S$, the third condition follows.

For the first condition choose any nearest roundings cyclically on a triangle in a single cluster. With at least two even roundings the claim follows from $3/2+3/2+1=4$. With exactly one even rounding, let $m_1,m_2$ be the maxima on the two odd pairs. Their squares are at least $1+m_1,1+m_2$, while the even pair has $Q\le m\le m_1+m_2$ by the coordinate circle triangle inequalities. With all three roundings odd the three integer rounding vectors sum to a vector with odd coordinate sum. Thus the sum of the three maxima is at least one, proving the same result. Apply the planar estimate in growing windows and use [the window count](../../../a01/README.md).

## Proof of the planar theorem

Put $D=3/5$, $R=1/\sqrt2$, $d=D^2$, $T=113/100$, $C=4d$. At $p$ cut the $R$-disk by the perpendicular bisectors of all sites in the same cluster and keep the part closer to $p$. Each contributing side contains its perpendicular foot in the interior, since the incident squared gaps belong to $[1,2)$ and the mutual gap has square at least one. Within this cut disk make the following assignment off boundaries.

1. At radius at most $D$, remove points where two sites in different other clusters are both closer than $p$.
2. Above radius $D$, keep the sectors to straight sides of short edges $X<T$, each truncated at squared radius
$$
 r_X=\tfrac12-\tfrac9{10}(X-1).
$$

A sector to a straight side is the triangle with apex $p$ and that side as its base. The variable cutoff reduces overlap with distant clusters while keeping the full radius at unit edges. We prove [multiplicity at most two](multiplicity.md) and [total area at least the number of sites](area.md). Add these estimates to obtain the planar assertion.

Run `venv/bin/python -B sprint/a46/continuous/large/check.py` at repository root for the [directed arithmetic tests](check.py). See [the numerical log](check.log) and [the binary proof conventions](../../hybrid/binary/README.md#verification) for the angle $G$ and interval methods. These checks are independent of the earlier cluster constants.
