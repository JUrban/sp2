# The sharp bound for parallel D13 layers in dimension 14

**Theorem.** Use minimum separation $\sqrt2$. Take any disjoint packing union in $\mathbb R\times\mathbb R^{13}$ of sets
$$
 \{h_i\}\times(b_i+D_{13}).
$$
All shifts and heights are arbitrary, with repetitions of heights allowed. There are at most four occurrences in every interval of length strictly less than $1/2$. The sharp upper number density is **four**, equivalent to center density **$1/32$**. With periodic projected heights, equality forces four layers every half-unit (Section 6).

This solves the layer problem for a common internal orientation. It leaves independent rotations open. It excludes the known higher unrestricted densities even when shifts and the projected set can both vary continuously. For comparison see the [earlier arbitrary-orientation upper bound and moment obstruction](../../local/d13-arbitrary-layers.md).

The new step is to round five continuous phases on each coordinate to a balanced binary cut. The cuts need to satisfy several weighted inequalities simultaneously. Four successive bounds on a sum of rounding errors allow the phase estimates to become more precise if a cut fails. The finite density argument is in [check_line14.py](check_line14.py), using integer and rational arithmetic. The first loss inequality appears also in the shorter [bundle covering argument](cover13.md).

**A stronger local formulation.** In an otherwise arbitrary 14-dimensional packing, four full parallel copies with the same internal frame, at heights of span less than $1/2$, exclude every other center whose height together with theirs still has span less than $1/2$. Indeed an extra center could be repeated by the common translation lattice as far as comparisons with the four copies are concerned. Ignoring the rest of the packing would give a forbidden five-layer configuration. In particular the density result still holds for independently rotated layers if in every five consecutive occurrences of span less than $1/2$ at least four have the same internal translation lattice.

## 1. Five layers and one extra coordinate

Suppose five layers have span strictly below $1/2$. Double their heights and stretch these scaled heights by a common factor slightly greater than one, preserving span below one. Index the five layers by $0,1,2,3,4$ and let $e$ range over pairs. Use fourteen columns, the first thirteen from the doubled shifts modulo two and the last from these stretched heights. Each column consists of five phases on a circle of circumference two. Write $u_{eh}\in[0,1]$ for the circular pair distance in column $h$, and $v_e=u_{e,14}$, the actual absolute difference of stretched heights.

For a pair omit $e$ and set $Q=\sum_{h\le13}u_h^2$, $m=\max_{h\le13}u_h$. If $D$ is the squared distance between its two shifted checkerboards in the fiber space, then
$$
 7<8-v^2\le4D\le Q+4(1-m). \tag{1}
$$
The middle comparison is strict if the heights differ, by stretching. The upper bound follows by rounding to integers before the doubling and correcting parity on the coordinate of largest residual if necessary. Thus $Q>3+4m$. Put
$$
 w(t)=\frac{7t^2}{3+4t},\qquad
 \psi(t)=2(1-w(t)-w(1-t))=\frac{60t(1-t)}{21+16t(1-t)}.
$$
Since $\sum_{h\le13}(w(u_h)-u_h^2)\ge 4(1-m)Q/(3+4m)$, we have $\sum_{h\le13} w(u_h)\ge 4D$. Also $w(v)\ge v^2$.

For a single column define
$$
 L=6-\sum_e w(u_e),\qquad \eta=L-\max_e\psi(u_e).
$$
Then $\eta\ge0$ by [the circle loss inequality (1)](cover13.md). That inequality holds separately in each column, including the heights. Summing over the ten pairs shows
$$
 \sum_{h=1}^{14} L_h\le14\cdot6-10\cdot8=4. \tag{2}
$$
Consequently for every pair we have
$$
 \sum_{h\le13}\psi(u_h)\le C \tag{3}
$$
initially for $C=4$, and for $C=4-\gamma$ if any column has $\eta\ge\gamma$.

## 2. Four scalar bounds

Use the following four rows in order. In each row $f$ is piecewise linear at the knots $k/20$, with $f(t)=t^2$ **at** the knots through $12/20$. The table gives its remaining eight knot values multiplied by 10000.

| $C$ | $m_0$ | $10000 f(k/20)$ for $k=13,\ldots,20$ | $\gamma$ | weight list |
|---:|---:|---|---:|---|
| 4 | .797 | 4260, 5000, 6050, 7300, 8200, 8950, 9500, 10000 | .20 | I |
| 3.80 | .807 | 4260, 5000, 6000, 7210, 8200, 8900, 9500, 10000 | .33 | II |
| 3.67 | .813 | 4260, 4950, 5950, 7120, 8250, 8900, 9500, 10000 | .50 | II |
| 3.50 | .822 | 4260, 4950, 5890, 7000, 8250, 8900, 9500, 10000 | — | II |

**Scalar lemma.** If (3) holds with the indicated $C$, then $\sum_{h\le13} f(u_h)\ge4D$. Also $f(v)\ge v^2$.

Indeed $\psi(t)/t^2$ decreases on $(0,1]$ by differentiation, hence
$$
 C\ge Q\,\psi(m)/m^2>60(1-m)/(m(7-4m))
$$
for $m<1$. The last function decreases, and its value at $m_0$ exceeds $C$. Thus $m>m_0$ in all cases. To prove the lemma it suffices to find $\alpha,\beta\ge0$ with
$$
 \alpha(3+4m)-\beta C\ge4(1-m),\qquad
 f(t)-t^2\ge\alpha t^2-\beta\psi(t)\quad(0\le t\le m). \tag{4}
$$
Summing and applying (1) and (3) then proves the assertion. The height bound follows from convexity of $t^2$ and the knot data.

For $m_0\le m\le0.95$ split into slabs $[a,b]$ of width $1/1000$. Use $\beta=((3+4a)\alpha-4(1-a))/C$. Intersect the interval $[4(1-a)/(3+4a),100]$ with the linear inequalities in $\alpha$ from (4) at the knots through $b$ and at $b$ itself. The function $f(t)-(1+\alpha)t^2+\beta\psi(t)$ is concave between knots because $\psi$ is concave, so checking the endpoints suffices. The exact intersections are nonempty in every slab as verified by `scalar_check`.

For $m\ge0.95$, take $\alpha=1-m$ and $\beta=(1-m)(4m-1)/C$. On $[0,0.95]$ that same check verifies
$$
 f(t)-t^2\ge (t^2-(2.8/C)\psi(t))/20
$$
at the knots, hence throughout by concavity between knots. Since $f(t)\ge t^2$, this suffices for (4) whether the right side is positive or negative. On $0.95\le t\le m$, $f(t)=t$ and $t-t^2\ge(1-m)t^2$. This proves the scalar lemma.

## 3. Two finite statements

Let $c$ denote the ten separation indicators of a cut of the five indices into groups of two and three. There are ten such cuts. The weights $\lambda$ are nonnegative vectors in the pair order $01,02,03,04,12,13,14,23,24,34$. Take all relabelings of the rows below.

| List I | List II |
|---|---|
|0 0 0 0 1 1 1 1 1 1|0 0 0 0 1 1 1 1 1 1|
|0 1 1 1 1 1 1 1 1 4|2 2 8 4 10 5 9 5 9 18|
|1 1 0 1 0 1 1 1 1 1|1 1 0 2 0 1 2 1 2 2|
|1 1 1 0 1 1 3 1 2 2|2 3 3 0 3 3 8 8 5 5|
| |1 1 1 1 1 1 1 1 1 3|
| |1 1 1 1 0 2 1 1 2 2|

**Count lemma.** For either list, $\lambda\cdot c>0$ for every weight and cut. For any multiset of fourteen such cuts, there exists a weight on the list satisfying
$$
 \lambda\cdot\sum_{h=1}^{14} c_h \le 8\sum_e\lambda_e. \tag{5}
$$
The checker expands 110 and 210 weights respectively, verifying the first assertion by dot products and the second on all $\binom{23}{9}=817190$ multisets for each list.

**Rounding lemma.** For a row of the scalar table and any column of five circle phases, set $q_e=f(u_e)$. There exists a cut satisfying
$$
 \lambda\cdot q\le \lambda\cdot c\qquad\text{for all weights on this row's list} \tag{6}
$$
unless $\eta\ge\gamma$. The last row has no exception.

We give the finite argument for this lemma in Section 5.

## 4. Conclusion

Use the first row with (3), testing (6) on each column. If no suitable cut exists for some column, the rounding lemma gives $\eta\ge\gamma$. By (2)–(3) the next row is then valid, since its $C$ is $4-\gamma$. Iterate until all fourteen columns can be rounded, which happens at latest in the last row.

Apply (5) to these cuts. By (6), the scalar lemma and (1) we have
$$
 8\sum_e\lambda_e
 \ge\sum_{h=1}^{14}\lambda\cdot c_h
 \ge\sum_e\lambda_e\left(\sum_{h\le13} f(u_{eh})+f(v_e)\right)
 \ge\sum_e\lambda_e(4D_e+v_e^2)
 \ge8\sum_e\lambda_e.
$$
If any positively weighted pair has different heights the last inequality is strict. Otherwise the weighted $f$ cost in the height column vanishes, but its rounded cut has strictly positive cost by the count lemma. Either way there is a contradiction.

Thus four is the maximum count in a height interval shorter than $1/2$. Uniformly over intervals of length $L$ the count is at most $8L+O(1)$. Each layer has covolume two and bounded tile diameter, so aligned cube counts and then growing-ball counts give upper number density four. The [four-coset construction](../../geometry/unions.md) realizes it. This check is for number density at separation $\sqrt2$.

## 5. Verification of the rounding lemma

Run `venv/bin/python sprint/a17/check_line14.py` from the workspace. It uses NumPy for exact integer arrays and Python fractions for the scalar checks. All tables are embedded, with no numerical optimization in the proof.

Normalize each column by rotation and relabeling to $0,x_1,\ldots,x_4$ in sorted order, and scale by 20. Triangulate $0\le x_1\le\cdots\le x_4\le40$ by unit cubes and ordering fractional parts within each. The vertices of a simplex are a sorted integral lower corner and four successive unit steps in different coordinates preserving sortedness. This covers the region by increasing coordinates in decreasing order of fractional parts, resolving ties to preserve sortedness. Pair differences lie between consecutive integers on each simplex. Thus $u_e$ and $q_e$ are affine there.

The following tests together cover the 2,560,000 simplices in each row.

1. Compute ten-bit masks of cuts satisfying (6) at each of the 135,751 vertices, with $q$ multiplied by 10000. When a simplex has a common cut at all vertices, it works throughout.
2. **Loss test.** On the first three rows one may instead establish $\eta\ge\gamma$. Check every vertex for $6-\sum w-\max\psi\ge\gamma+1/250$, rounding the individual $w,\psi$ values upward to multiples of $10^{-8}$. Convexity of $w$ bounds the sum at an interior point by interpolation. The concave function $\psi$ has $|\psi''|\le 120/21+1920/21^2<11$ by differentiation. Since each $u_e$ varies over an interval of length at most $1/20$, its interpolation error for $\psi$ is at most $11/(8\cdot20^2)<1/250$. This follows also by convexity after adding $11t^2/2$ and the variance bound by a quarter of the squared interval length. Thus for every edge the loss minus its $\psi$ is at least $\gamma$ throughout.
3. **Two cuts.** For a cut $c$ and weight $\lambda$, let $a$ be the five vertex values of $\lambda\cdot(q-c)$ on a simplex. For another cut use $b$ for its test with any other weight (including the same one). Discard inequalities that hold everywhere. If $a_j>0$, $b_j\le0$ and $a_j b\le b_j a$ coordinatewise for some vertex $j$, the two affine forms cannot both be positive anywhere. Indeed if the first is positive, the second is at most $b_j/a_j$ times it. If this certificate works for every pair of remaining inequalities from the two cuts, at least one cut works for all weights at each point. Testing a pair of cuts is unnecessary when one cut fails on the entire simplex by a single inequality.
4. **Splitting.** If needed, split along one edge at its midpoint, replacing a different endpoint by the midpoint in each of two new simplices. Verify the one-cut or two-cut test separately on both halves. Clear factors of two.

| Row | One cut | Loss | Two cuts | Split |
|---:|---:|---:|---:|---:|
|1|2438640|121360|0|0|
|2|2558525|1305|170|0|
|3|2559030|735|235|0|
|4|2559295|0|700|5|

For integer ranges, the largest coefficient is 18 and all costs lie between 0 and 10000, so the pairwise products in the two-cut test, even after doubling, are bounded by $(2\cdot10\cdot18\cdot10000)^2<2^{44}$. Loss numerators, interpolation scales, vertex indices and multiset sums also fit signed 64-bit arithmetic. The array of simplex vertex indices uses signed 32-bit entries with maximum 135750.

## 6. Equality for periodic projected heights

**Further conclusion.** If the multiset of heights is periodic and the density attains four, then, after translation, it consists of four layers at each point of $(1/2)\mathbb Z$.

We first show that five layers of span **exactly** $1/2$ must have at least four of their occurrences on the two endpoints together. In (1) use the doubled heights without stretching. The bound $4D\ge7$ still suffices since the sums in the scalar proof can be weak, and the knot $m_0$ is chosen with a strict margin. The rest of the proof through the chain of inequalities in Section 4 remains valid, now requiring equality throughout.

Suppose at most three of the five occurrences are at the endpoints. Position the doubled heights in $[0,1]$. For the weight in (5), equality requires $f(v_e)=v_e^2$ on all pairs with positive weight. These distances are therefore among $k/20$ for $0\le k\le12$ and the single value one, by strict convexity of the square and the knot data. In addition $\sum_e\lambda_e v_e^2=\lambda\cdot c$ for the chosen height cut.

For the first weight type in either list, the support is a complete graph on four indices with unit weights. Its cut cost is at least three. If the four heights have span less than one their squared pair distances sum to at most $6\cdot0.6^2<3$. Otherwise they include both endpoints. Each of their interior heights belongs to $[0.4,0.6]$ by its distances to the endpoints. With one interior height $t$ the sum is at most $2+2t^2+(1-t)^2\le2.88$ after possible reversal. With two such heights it is at most $1+2\cdot0.52+0.04<3$. Thus this weight cannot give equality.

Every remaining weight has connected support, so all five heights belong to the grid of step $1/20$ by following paths from zero. The [small equality check](check_equality.py) verifies connectivity and enumerates all 1,710 sorted height lists with the stated endpoint counts. For each of the two weight lists, the only possibilities for the required distance and cut-cost equalities are
$$
 (0,0,1/2,1/2,1),\qquad (0,1/2,1/2,1,1).
$$
In each case cut off the repeated endpoint as a pair. The check verifies that this cut's cost is **strictly greater** than the squared height cost for every weight on the list. All pair distances here give $f(v)=v^2$. Therefore replacing just the height cut and reapplying (5) gives a strict inequality in the chain, a contradiction. This proves the five-layer assertion.

Finally, at periodic equality the projected number per unit length is eight. In order of occurrences the four-step spans have mean $1/2$ and are at least $1/2$ by the theorem. Thus every such span equals $1/2$, and the multiset repeats every $1/2$ with four occurrences per repeat. If there are multiple distinct residues in a repeat, one has multiplicity at most two. Start a consecutive five-layer window there. Its endpoints together have just one more occurrence than that multiplicity, at most three, which was excluded above.
