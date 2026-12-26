# Using the available three-point matrices in dimension five

**Result.** For any finite set of centers $X\subset\mathbb R^5$ with mutual distances at least two,
$$
 \left|\bigcup_{x\in X}B(x,1.3)\right|
 \ge |X|\left(1.3^5 V-t/2+0.005\right),\qquad V=8\pi^2/15 .
$$
Here $t$ is the bottom right entry of $M_0$ in [Li's data](../core.py). The parenthesis exceeds $10.43997184706035$. Thus the packing density is strictly below **0.504195709626984** from the crop alone, or **0.504191676061307** with the independent [a19 exterior bound](../../a19/README.md).

The important case is a center with 45 neighbors at radii up to 2.01 and no neighbors at radii in $(2.01,2.28]$. At this count the radial certificate returns only about 190 millionths. The two smallest Li shells then contain exactly the same 45 directions. We add their positive three-point matrices to an auxiliary angular test before checking positivity. This allows signed auxiliary matrices and gives over 3963 millionths from the angular part. The four-cap correction contributes another 862. Similar tests include one or two slightly more distant neighbors when they complete a shell of 45.

## Verification

Run the following from the repository root with assertions enabled.

~~~sh
venv/bin/python sprint/a44/audit.py
venv/bin/python sprint/a44/d5/proof.py
venv/bin/python -c 'from sprint.a19.certify import verify; verify(5)'
~~~

The [first command](../README.md) independently checks the signs (D), (P), (T) and the four- and five-cap estimates used here. The [second](proof.py) verifies the new bounds using rational, integer and Arb arithmetic. [Its log](proof.log) records all witness comparisons. The third is needed only for the exterior factor. The numeric witnesses are inputs to these finite calculations. This is a computer-assisted proof, with the geometric and summation arguments below. [Optional search code](SEARCH.md) describes how to generate and refine the witnesses.

## Accounting

Use the [finite cap-union identity](../../a31/README.md#accounting) and retain all the triple slacks $-T$. In the rest of the proof all gains, charges and slacks are measured in millionths. At each center let $N,M,F$ be the neighbors at radii $[2,2.01],(2.01,2.28],(2.28,2.6)$ and write $n=|N|,m=|M|$. The available terms are
$$
 10^6\left[Q_2-\sum_i D_i+\sum_j Q_3(Y_j)-\sum_{i<k}P_{ik}-\sum_{i<k<l}T_{ikl}+J\right] .
$$
Here $Y_j$ are the shells of radii less than $2.14,2.25,2.50$, and $J$ is the third-order Bonferroni excess. We redistribute pair terms among the three corners of triangles of centers. Thus the lower bound per center below applies to the redistributed sum. Summing over all centers proves the displayed finite inequality.

## Cliques and pair prices

Choose a set of $k$ near directions, taken to be the entire near set when $43\le n\le46$, and any 46 when $n>46$. Write $u$ for a pair cosine. Use edges $u\ge0.46$, $G$ for the sum of $(1/2-u)_+$ over unordered edges, $E$ for the sum of $(u-1/2)_+$ over unordered pairs, and $\mathcal E=\sum_{i\in N}(d_i-2)$. In the notation of [the projected clique calculation](../../a31/CLIQUES.md), take the three rows in [graph.py](graph.py) for the spherical polynomials $f_j$ and let
$$
 y_j(u)=f_j((2(j+1)u-j)/(j+2)),\quad
 h_j=f_j(1),\quad c_j=\text{constant harmonic coefficient of }f_j .
$$

Use the lower threshold $s=0.12$, with ideal projected values $s,(4s-1)/3,(3s-1)/2$. The new polynomials are nonpositive from $-1$ up to these values. They are at most one from there to the respective ideal edge values at $u=1/2$, and their derivatives lie in $[0,9],[0,5],[0,3]$ from the lower values up to the three projected upper bounds. The projected derivative estimates of a31 still apply. In the one-anchor formula $0.46^2+(4s-1)/3>0$. In the two-anchor formula the clipped cosine has absolute value at most $0.32$, the incident derivative is bounded by $(0.395+0.32\cdot0.395/0.8)/0.648<1$, and the derivative in the anchor cosine by $2(1+0.32)0.395^2/0.648<1$.

Write $H_j$ for the sum of $y_j(u)-y_j(s)$ over unordered nonedges with $u\ge s$. This covers the positive part needed in a31 on that interval. Below $s$ the ideal projected value is below the clipped threshold, so only the anchoring errors are needed. There are at most 17 neighbors of a vertex and at most nine common neighbors of a pair, by the same projected size tests. If $K_j$ counts ordered cliques, the three comparisons become
$$
\begin{aligned}
 K_2&\ge k(kc_0-h_0)-2(H_0+9E),\\
 K_3&\ge b_1K_2-210kc_1-18(H_1+7E)-320G,\\
 K_4&\ge b_2K_3-42c_2K_2-144(H_2+8E)-2160G .
\end{aligned}
$$
Here $b_1=29c_1-h_1$ and $b_2=13c_2-h_2$ use $r^2\ge29r-210$ and $r^2\ge13r-42$ for integer common-neighbor counts $r$. The incident errors have multiplicities $4\cdot16$ and $5\cdot144$, with slopes $5,3$ respectively. The second projection costs at most $4.5$ times the excess of the tested cosine and $3$ times that of the anchor cosine, rounded up together to $8$.

Define $a=2.383/24$, $v=2.399$, $B=b_1 b_2-42c_2$, and
$$
 d_0=2aB,\quad d_1=18ab_2,\quad d_2=144a .
$$
Use the graph payment $W$ equal to $0$ for $u<s$, to $\sum d_j(y_j(u)-y_j(s))$ for $s\le u<0.46$ and to $3000(1/2-u)_+$ on edges. From [the four-cap estimate](../SHARP.md) and its five-cap deduction, the selected cliques contribute at least
$$
 aK_4-28v(36G+204\mathcal E).
$$
Indeed each edge is in at most $\binom92$ four-cliques and each vertex in at most $17\cdot9\cdot8/6$. The Bonferroni excess is nondecreasing with multiplicity, so selecting only the indicated caps is valid. Now $E\le(17/4)\mathcal E$. The gap coefficient $320ab_2+15d_2+28v\cdot36$ is below $3000$. The radial coefficient $(17/4)(9d_0+7d_1+8d_2)+28v\cdot204$ is below $20000$. Therefore
$$
 10^6J+\sum W(u)+20000\mathcal E
 \ge ak[B(kc_0-h_0)-210 b_2c_1] .
$$
The right side exceeds $123,484,862,1256$ respectively for $k=43,44,45,46$.

## Triangle transfers

The [angular price](charges.py) is $q(u)$, taken at the smaller adjoining value on a cut. Charge $q(u)+W(u)$ at each $NN$ corner. The sum is nonnegative, including on $[0.12,0.245]$ where $q$ can be negative. At an $MM$ corner charge 120 for $u\ge0.30$ and zero otherwise.

At an $NM$ corner use [the following rows](priced.py). Each row extends from the displayed left endpoint to the next one and the final row ends at 2.28. A tie goes to the row starting at that value, subject to the definition of $M$.

| Row | Middle length | Positive-angle payment $p$ | Transferred part $r$ |
|---:|---:|---:|---:|
|0|2.01|89|70|
|1|2.02|112|90|
|2|2.03|165|145|
|3|2.06|120|120|
|4|2.14|190|190|
|5|2.18|160|160|
|6|2.22|145|145|
|7|2.25|120|120|

For rows 0 through 2 the positive-angle payment begins at $0.10$. Below it use $80,30,55,25,5,20$ on the intervals separated by $-0.82,-0.58,-0.30,-0.20,0$ in increasing order. For the other rows pay $80$ below $-0.82$, $p$ above $0.05$, and zero in between. Use the smaller value at ties. For rows 0 and 1 we additionally have $5,35,110$ available on $[0.255,0.28],[0.28,0.38],[0.38,0.495]$ respectively. At common endpoints either choice that covers $q$ suffices.

Here are the comparisons verified by [priced.py](priced.py) using [the independent pair enclosures](../paircheck.py).

* At $NN$ we check $q+W$ on the entire legal range, and $q+W+2r$ when the opposite length is middle. At either $NM$ corner of this $NNM$ triangle the cosine exceeds $0.49$, and we check the additional $p-r$ directly.
* At $NM$ opposite a side longer than 2.01 we check the full payment directly. The negative and small-angle bands of positive cost are also checked directly. Each $NM$ corner opposite a middle side has cosine above $0.34$.
* In an $NMM$ triangle we also require 60 at each $NM$ corner, except when one middle side is below 2.06 and the other at least 2.14. In that case the corner incident to the shorter one pays all 120. This covers the $MM$ corner. In the three extra bands for rows 0 and 1 we have directly checked $p$ plus the extra amount plus 120.
* At $MM$ opposite a side longer than 2.01 the 120 is checked directly when applicable. Other uncharged corners use Li's sign.

All transfers involving three near or middle sides have every relevant neighbor inside the star cutoff. Larger opposite sides require no transfers.

## Radial and marked comparisons

[Rational witnesses](marked.json) use [the completed squares](../../a31/COUNTS.md). The first three rows have only a degree-zero test, giving the bounds at $n=44,45,46$ when $m=0$. Each includes the additional $20000\mathcal E$. The slope in $n$ is negative at 44 and positive at 46. The bound for $n\le43$ exceeds 6400.

For $m>0$ choose $b=\min(m,4)$ distinct middle neighbors and average one comparison per chosen mark. In a single comparison the cosine is taken against the marked direction. Use its radial interval from the table and let $A(u)$ denote the full $NM$ or $MM$ payment at the marked pair, omitting the extra bands. The two special cases described below reserve some of that payment. The multiplier on each remaining payment incident to the mark is $b$. The average therefore uses each paid pair at most once except for pairs between chosen marks, so we subtract $120\binom b2$.

More precisely, [radial.py](radial.py) reads $c_0,\ldots,c_d,s,r,t$ in units of $10^{-15}$. In the original volume units put
$$
 U(d_i,u)=\sum_l(c_l\cdot\phi(d_i))G_l^5(u)-D(d_i).
$$
The checker verifies $U(d_i,1)\ge s$ for the mark itself. For every other neighbor it adds $10^{-6} bA(u)$ to $U$ (zero for a far neighbor), then requires $r+0.02(d_i-2)$ on near radii, $t$ on middle radii and zero on far radii. Middle radii may be omitted here only when there is exactly one middle site. The bound after completing squares and removing the radial charge, in millionths, is
$$
 10^6\left[ C(c_0)-\tfrac12\sum_{l>0} c_l^\top A_l^{-1}c_l+s+nr+(m-1)t\right].
$$
Here $C(c_0)=t_{\rm Li}/2-(z-c_0)^\top A_0^{-1}(z-c_0)/2$ uses Li's scalar $t_{\rm Li}$ and linear vector $z$. The bivariate tests cover the full cosine interval ending at the cosine-law upper bound computed at both upper radii of the box.

## Angular selection and counts

The [angular proof](METHOD.md) establishes the following lower bounds for the sum of near prices $q$, distinct triple slacks and the indicated Li quadratics. The first three trials require no Li quadratics.

| Directions | Whole shells used | Maximum cosine | Tolerance | Lower bound |
|---:|---|---:|---:|---:|
|43|none|0.505|0.009|251|
|44|none|0.505|0.004|357|
|46|none|0.505|0.25|1241|
|44|first|0.505|0.040|1613|
|45|first|0.505|0.022|1123|
|45|first and second|0.505|0.015|3963|
|45|first and second|0.510|0.015|2690|

When no middle neighbor occurs use the first shell at $n=44$, both smallest shells at 45, and the 46-direction trial on any 46 near directions for $n\ge46$. With middle neighbors the ordinary choice uses no shells. At 45 near directions it uses the 44-direction trial averaged over subsets, giving a factor $45/43$. If $m\le3$, all middle radii are at least 2.14, and $n=44$ or $45$, the first shell is the entire near set and we use it. The graph calculation always uses only the chosen near directions.

Two exceptions apply the last angular trial on a larger set which equals both smallest shells.

* For $n=44,m=1$ in middle row 0 or 1 include the marked direction.
* For $n=43,m=2$ with both marks in row 0 include both. Subtract another 110 to cover the angular price of the pair of marks. Indeed $q\le110$ up through cosine 0.51.

For each included mark the radial test on the $NM$ pairs now uses 60 in place of 80 below $-0.82$. It uses 40 for row 0 and 30 for row 1 above $0.495$. The unused part together with the three extra bands covers $q$. In particular the row-0 cosine with a near direction is below $0.5075$, the row-1 cosine below $0.51$, and $q$ above $1/2$ is $6000(u-1/2)$. Two row-0 directions have mutual cosine below $0.51$. The graph payments on $NN$ pairs are unchanged.

[The count check](cases.py) enumerates all unordered lists of the $b$ mark rows. It takes $n=42$ for $n\le42$ and $n=46$ for $n\ge46$ using the checked signs of radial slopes and dropping unused nonnegative payments. It uses no angular or clique gain below 43 or when $m\ge4$. For $m\ge4$ the four selected marks have tests with both slopes nonnegative so the radial calculation may use $n=0,m=4$. For exactly three marks and $n\ge44$ the tests centered at $n=0,m=3$ also have nonnegative slopes. Every case exceeds 5000 after the indicated deductions.

After summing, the cropped Voronoi cells partition the union up to null sets. The density passage by expanding windows is the one in [a31](../../a31/README.md). For saturated periodic packings the exterior theorem bounds the crop fraction by $124999/125000$, multiplying the density ceiling by that factor. Use the [periodic reduction](../../../flags/README.md#1-geometric-setup) to extend this bound to arbitrary packings.
