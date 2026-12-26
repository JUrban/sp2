# Independent approximate grids below squared projected distance 1.2499

**Theorem.** Take complete layers $\{p\}\times(x_p+U_pD_7)$ in nine dimensions with minimum separation $\sqrt2$ and arbitrary orthogonal orientations $U_p$. Test only pairs of sites satisfying both conditions.

1. Their square of projected distance is **strictly below $1.2499$**.
2. They occur in some triple of distinct sites in a common open $1/\sqrt2$-disk.

On each tested pair require all differences between the internal centers of its two layers to be within Euclidean distance $e$ of some half-grid through zero, in orthonormal coordinates chosen separately for that pair. An absolute $e>0$ suffices for upper number density at most one. More precisely for any finite set $F$ of projected sites and $R=1/\sqrt2$,
$$
 |F|\le2\,\operatorname{area}\left(\bigcup_{p\in F}B(p,R)\right).
$$
The [four-class construction](../../local/d7-four-shift-fibers.md) attains density one. The proof gives the very conservative choice $e=4^{-2M}$ with $M=10^{86}$. For a substantially larger tolerance on a somewhat larger set of pairs see [the length-$1.15$ theorem](narrow.md).

This extends [the exact short-pair condition](../a53/rotation/sharp.md) and its [local version](../a53/rotation/relevant.md) to perturbations. The basic issue is that compatible rounding of the tested edges can fail around arbitrarily long cycles. We round only within bounded windows. In a sufficiently tight neighborhood the local labels needed for the estimate are independent of the window, by [the two-link lemma](paths.md). This fact pays for the boundary terms when summing over the windows.

## Local charts

Fix a finite family $F$. It has projected separation at least $1/2$ by rounding against one layer in its own frame. Call pairs in condition 2 relevant, and tested pairs links. On each directed link $ij$ choose the rounded difference $v_{ij}$ within $e$ of $x_j-x_i$ on its half-grid through zero. As proved in [the independent-grid argument](independent.md#1-charts-and-graph-decisions), both $U_i^\top U_j$ and $U_i^\top v_{ij}$ are quarter-integral. Indeed multiples of each internal lattice translation force it into the link grid, the row norm argument makes both frames half-integral in that grid, and the displacement in the first frame is then a quarter vector. This gives uniqueness of $v_{ij}$ independent of any choice of witnessing grid. In particular $v_{ji}=-v_{ij}$.

Let $Q_y$ range over translates by $y\in\mathbb R^2$ of the centered square of side $L=10^{42}$. For each translate take the chart consisting of the sites within its concentric padding by 40 on all sides. Their number is below $6(L+81)^2<M$ by disjoint open radius-$1/4$ disks. Round on each connected component of the link graph in that chart, taking a spanning tree and summing $v_{ij}$ from a root whose shift is unchanged. Every rounded shift differs by at most $Me<\rho=10^{-32}$ from its actual position. Each nontree link has precisely the stipulated displacement too. Indeed a simple cycle of $n\le M$ links gives a sum of norm at most $ne<4^{-n}$ lying in $4^{-n}\mathbb Z^7$ in the starting frame, by multiplying the successive quarter matrices. Thus the sum vanishes. The two rounded cube classes of each link are compatible, since their integer column lattices and their relative shift fit its grid. This argument uses only the algebraic inequality $M<4^M$ and does not require representing the very small value of $e$ numerically.

Take all link edges induced from $F$ when rounding. The local estimate itself can use relevance computed within the chart, since every such pair is globally relevant. Every relevant weak pair of rounded classes has squared separation at least $1.2499$ by construction. Thus the [local signed estimate](ledger.md) applies, giving
$$
 |V_{p,y}|-1\ge g_{p,y}-b_{p,y}+\sum_q f_{pq,y},
 \qquad f_{pq,y}=-f_{qp,y}.
$$
Write $m_y$ for the chart multiplicity and $\mu_y$ for its defect measure. It satisfies
$$
 \sum_{p\in Q_y^-} b_{p,y}\le .55\,\mu_y(Q_y),
 \tag{1}
$$
where $Q_y^-$ is inset by ten. The bounds $b_{p,y}\le10^4$, $|f_{pq,y}|\le10^5$ and interaction distance at most four hold. Every chart quantity may be set to zero for absent sites. Take fixed choices for each possible finite chart subset, of which there are finitely many, so all quantities integrated below are measurable.

## The sites at which charts can differ

A relevant pair $pq$ is **determined** if there is a path of at most two links joining it and the resulting rounded classes are compatible. This is a global pair test. Any two such paths agree, by the cycle argument of length at most four. The classes in this test are defined up to common translation, which does not affect compatibility, class distance, or in the equal case relative parity.

Let $B$ be the set of sites incident to any undetermined relevant pair, $n=|B|$. Whenever $p\in B\cap Q_y$, the [two-link lemma](paths.md) yields
$$
 \mu_y(B(p,20))\ge10^{-18}.
$$
Indeed the whole local patch and its witnesses of relevance are inside the chart. The paths in the lemma use actual links of $F$, and their displacements must give the rounded class difference of the chart. Each point is in at most $81^2$ of these disks by planar separation. Hence, writing $Q_y^{--}$ for the inset by 20 and integrating the count of $p\in B\cap Q_y^{--}$,
$$
 I=\int_{\mathbb R^2}\mu_y(Q_y)\,dy
 \ \ge\ \frac{10^{-18}(L-40)^2}{81^2}\,n .
 \tag{2}
$$

Call sites within distance ten of $B$ exceptional. Their number is at most $41^2 n<10^4n$ for $n>0$. For a nonexceptional site $p$ within distance four of $Q_y$, its assigned piece $V_{p,y}$, negative charge $b_{p,y}$ and all the $f_{pq,y}$ are independent of $y$ in this range. Here are the details on locality.

* Each graph decision at a site uses relevant pairs within $\sqrt2$ and their selection from the rounded classes. The relevance witnesses are within a further $\sqrt2$. All such pairs at or near $p$ are determined. Their classes are compatible, so the [intrinsic choice of $K$](../a53/rotation/README.md#completion-on-all-cube-classes) is fixed in every chart. No discretionary choice on incompatible classes enters. The chart contains their link paths.
* A grouped triangle or an ordinary transfer involves only the three corners from the real cuts, all within $\sqrt2$ of one another. Every candidate match has six sites of diameter below two. Their local corner data require only their own neighbors as above. The two bases, the two connections from each midpoint site to its base ends and the aligned vertical pairs have length below $1.05$ and are relevant in the candidate configuration. For instance the aligned vertical pairs each lie in a triangle with a horizontal half-step, whose sides are below $1.13$. Thus the six-site classes and relative errors are fixed by paths of links in this union, and the six-site comparison is intrinsic. Even a search for a match may first restrict to these planar candidates.
* Consequently all the data used in the transfers and negative charges of [the local estimate](ledger.md) involve only sites within distance ten of $p$. This includes the case where a possible other endpoint $q$ of an interaction is not in $Q_y$. No choice on weak pairs outside this neighborhood affects the geometric areas or decisions at $p$.

## Averaging the boundary terms

Put $U=\bigcup_{p\in F} B(p,R)$, write $w_y$ for the indicator of $Q_y$ and $dx$ for planar area. Applying the signed estimate in each chart gives
$$
\begin{aligned}
 2|U\cap Q_y|-|F\cap Q_y|
 \ \ge\ &\mu_y(Q_y)-\sum_p w_y(p)b_{p,y}\\
 &+\sum_{p<q}(w_y(p)-w_y(q)) f_{pq,y}\\
 &+\sum_p\int_{V_{p,y}}(w_y(x)-w_y(p))\,dx .
\end{aligned}
\tag{3}
$$
Indeed the chart union agrees with $U$ on $Q_y$, and integrating $m_y$ there gives the last correction to the whole-piece areas. Take any fixed order of the finite set for the antisymmetric sum.

For any two points the integral of $w_y(x)-w_y(p)$ over all translates is zero. When their distance is at most four, the integral of its absolute value is at most $16L$ by comparing two translated squares. In the last two lines of (3) the contributions of a fixed interaction or a fixed piece therefore integrate to zero whenever their local data are independent of $y$ on the contributing set. A varying interaction must have an exceptional endpoint. There are fewer than $10^3$ possible partners per site within distance four and each piece has area below two. The absolute integrated error from these two lines is thus at most
$$
 10^4n\cdot16L\,(10^3\cdot10^5+2).
$$

For the negative charges let $s=L^2/(L-20)^2$. Contributions from nonexceptional sites integrate exactly the same over $Q_y$ as over $Q_y^-$ times $s$. For exceptional sites, the inequality in this direction costs at most the boundary strip of area $L^2-(L-20)^2\le40L$ per site times $10^4$, by nonnegativity. By (1),
$$
 \int\sum_p w_y(p)b_{p,y}\,dy\le .55s I+10^4n\cdot40L\cdot10^4 .
$$
Here $.55s<.60$. Summing the error bounds and integrating (3), we obtain
$$
 L^2(2|U|-|F|)\ge .4 I-10^{16}Ln\ge0
$$
by (2) and the chosen $L$. This proves the finite estimate. Restriction to a finite family can only remove relevance tests. The [bounded-tile count](../a01/README.md) concludes the proof of the density statement.

## Verification

Run the following scripts from the repository root with assertions and python-flint. They use 128-bit directed Arb computations and exact rational rectangle subdivision. The first is for the $10^{-4}$ weak lower-bound loss and the window estimates. The second includes the companion angles using the sharper bounds in a tight neighborhood. See [windows.log](windows.log) and [robust.log](robust.log).

```sh
venv/bin/python -B sprint/a60/windows.py
venv/bin/python -B sprint/a60/robust.py
```
