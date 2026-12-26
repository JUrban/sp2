# Continuous clusters of shifts with arbitrary parity

Consider complete $D_7$ layers over the plane in a common frame with separation $\sqrt2$. Write $S_{pq}$ for the sum of absolute coordinate rounding errors of the shift difference, in that frame.

**Theorem.** Partition the projected sites into clusters with
$$
 S_{pq}\le 1/2\qquad\text{within each cluster}.
$$
For each triple from three different clusters require
$$
 \sum_{\text{three pairs}} (S_{pq}-2)_+\le1.
$$
Then the upper number density is at most one. A simple sufficient condition is that every $S$ belongs to $[0,1/2]\cup[2,7/2]$. Indeed $S\le1/2$ then gives an equivalence relation by the triangle inequality. Between three different classes all three values are at least two, with sum at most seven by the coordinate circle inequalities.

There is no parity assumption on the shifts. For example the three classes $0,\mathbf1/3,2\mathbf1/3$ modulo the integer lattice have pairwise rounding sums $7/3$. Replace each by any set within rounding sum $1/6$ of it, assigning either integer parity at will where the packing condition permits. These clusters obey the sufficient condition. In applying the triple test one may instead use any weights satisfying the geometric conditions below. With only two clusters the bound is sharp, attained by two unit square grids in checkerboard parity with complementary shifts and relative planar displacement $(1/2,0)$.

### More flexible geometric conditions

Keep $S\le1/2$ within clusters. For pairs from different clusters use symmetric lower bounds $h_{pq}\in[1/4,1]$ on the squared projected gaps. Require
$$
 h_{pq}+h_{pr}+h_{qr}\ge5/2
$$
for every triple from three different clusters. For $p,s$ in the same cluster and $q$ outside, require
$$
 |h_{pq}-h_{sq}|\le S_{ps}/2.
$$
Only $1\le |p-s|^2<5/4$ needs this last comparison. The stated theorem follows with $h_{pq}=1-(S_{pq}-2)_+/2$, a lower bound by [the rounding estimate](../README.md). All checks can be made on any finite restriction.

### Assignment

Select within-cluster pairs. Put $D=29/50$, $R=1/\sqrt2$, $T=5/4$, $C=4D^2$. The set $V_p$ is the radius-$R$ disk cut by all selected bisectors keeping the side closer to $p$. All projected within-cluster squares are at least one by the rounding estimate. Thus every selected side coming from a gap of square less than two contains its perpendicular foot in the interior, since the difference in squared lengths of two selected neighbors is less than one and their mutual square is at least one.

Keep the following part of $V_p$, ignoring ties and boundaries.

* At distances at most $D$, remove points where two sites from different other clusters are both closer than $p$.
* Beyond $D$, keep the sectors to short sides, namely the triangles from $p$ to its straight sides with associated squared gap $X<T$.

This uses a smaller baseline disk than in [the binary allocation](../../hybrid/binary/README.md). There are no critical group sectors. We prove [multiplicity at most two](multiplicity.md) and [area at least one per site](area.md). Hence every finite set $F$ of projected sites satisfies
$$
 |F|\le2\,\mathrm{area}\!\left(\bigcup_{p\in F}B(p,R)\right).
$$
The [window count](../../../a01/README.md) finishes the proof.

### Verification

Run `venv/bin/python -B sprint/a46/continuous/clusters/check.py` from repository root with python-flint and assertions enabled. See [check.py](check.py) and [its log](check.log). The check uses the [same directed arithmetic and conventions](../../hybrid/binary/README.md#verification) for the angle $G(x,y,h)$ between vectors of squared lengths $x,y$ with lower bound $h$ on the squared gap. In particular $G$ is nonincreasing in the two radii when $|x-y|\le h$, and rectangle minima otherwise are obtained by checking the four corners.
