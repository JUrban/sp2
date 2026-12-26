# Independent frames with a pair test only when four or more axes change

**Theorem.** Take complete $D_{13}$ layers at separation $\sqrt2$ over a line, allowing arbitrary orientations, shifts and repeated heights. For a pair remove all common coordinate lines and consider the remaining space of dimension $r$. In this space let $L,L'$ be the two cubic integer translation grids, and $x$ the projection of the shift difference. A sufficient condition for the sharp upper number density four is
$$
 \boxed{\operatorname{dist}(x,L+L')^2\le r/12 \quad\text{whenever }r\ge4.} \tag{1}
$$
This uses the original, undoubled internal shifts. The distance is an infimum, including for nondiscrete sums. Choices of shift representatives do not affect it. No common decomposition is needed. The test only needs to hold within each five occurrences of span strictly below $1/2$ that are not already excluded by [the block theorem](../../lead/line/blocks.md). Under this hypothesis there are at most four occurrences in every such interval.

Two sufficient conditions on a pair with $r\ge4$, allowing **all shifts**, follow from [the projected rounding bounds](projection.md). Either $\operatorname{rank}(L\cap L')\le\lfloor 2r/3\rfloor$, or in one of the residual frames every unit coordinate vector has some irrational entry in the other frame. These alternatives are independent from pair to pair. For example arbitrary changes with rationally independent moving coordinates on one pair can coexist with rational exceptional three-axis changes on others.

This improves the [first residual test](residual.md) by permitting all three-axis changes, including the exceptional cost $11/9$ above the nominal budget one. The new step is an exact replacement on an exceptional pair, followed by a small incidence count. The four-axis end of the argument uses [a53's common-column method](../../a53/four/README.md#converting-and-rounding-the-ten-common-columns).

## A replacement using one of three axes

Let $A,B$ be frames differing on an exceptional three-space, and use coordinates of $A$. Their checkerboard translation lattices are $D=D_{13}$ and $Q D$, where $Q=I-2uu^\top/3$ and $u$ has three nonzero entries $\pm1$. This representation follows by [the exceptional classification](../../lead/line/three.md#the-exceptional-change-of-frame), absorbing right signed permutations into $D$.

Suppose **each** layer other than $B$ has at least one of $A$'s three changed axes, potentially different axes for different layers. Replace $B$'s frame by $A$, keeping its shift fixed. This preserves separation. Indeed the intersection $D\cap QD$ is the kernel on $D$ of the map $n\mapsto u^\top n\bmod3$. Divisibility is necessary for $Qn$ to be integral, and sufficient since the correction vector is then even. For any partner with translation lattice $D'$, one of the indicated axes gives $2e_i\in D\cap D'$ with $u^\top 2e_i\ne0\bmod3$. Consequently every $n\in D$ can be written as $2j e_i$ plus a member of $D\cap QD$. This proves $D+D'\subseteq QD+D'$ on each affected pair, including the original partner $A$.

We use this operation only when the four other frames already agree except on at most three dimensions. After replacement the five then obey the block theorem regardless of their shifts. There is no need to assume (1) on new pairs.

## Incidences and prices

Assume a forbidden set of five. Use [the pair calculation](residual.md#pair-charge) with twice the heights slightly stretched, keeping span below one. The residual prices before shared-axis charges are
$$
 \begin{array}{c|ccccc}
 r &0&2&3\text{ ordinary}&3\text{ exceptional}&r\ge4\\ \hline
 c &0&2/5&5/6&11/9&r/3 .
 \end{array}
$$
Residual dimension one is impossible. The case $r\ge10$ is excluded by the same calculation, and on every remaining pair $c\le3$. Thus $4D\le c+\sum t$ where $D$ is the squared internal minimum and the sum uses doubled circle distances on shared axes. The ten stretched pair demands sum to strictly above 80 if some heights differ, and if all coincide the height cost is zero.

Remove all axes of multiplicity five, leaving dimension $k$. Use the [incidence notation](residual.md#counting-multiplicities). There are $h$ lines of multiplicity four. Of these $h_i$ are missing from frame $i$. Singleton lines at $i$ number $h_i+\ell_i$, with $\ell_i\ge0$ and $\ell_i>0$ whenever $h_i=1$. Put $\ell=\sum\ell_i$. For a line with support $S$ among the five layers, use $g(|S|)=\lfloor |S|^2/4\rfloor$ for the sum of its shared-axis charges. Thus a counterexample needs
$$
 B=\sum_S g(|S|)+\sum_e c_e-(6k-4)>0, \tag{2}
$$
where the first sum counts multiplicity of the support in the line list.

Exceptional edges form a triangle-free graph. For two incident exceptional changes on the same three axes this follows from [the denominator-nine comparison](rank.md#exceptional-changes-and-rational-classes). For distinct triples of axes in their common frame, the outer pair differs on their union, since every changed vector has support exactly its triple in that frame. The union has dimension at least four. Thus there are at most six exceptional edges. From (3) in [the residual estimate](residual.md#counting-multiplicities) we get
$$
 B\le5k+(h-\ell)/3+6(2/9)-(6k-4).
$$
Hence $3k-h+\ell<16$. We may take $k\ge4$ by the block theorem and $h<k$ by [the outlier alignment](residual.md#the-remaining-dimensions). This leaves $4\le k\le7$.

The [enumerator](incidence.cpp) does the following.

1. Choose $k,h,\ell$ in these ranges, then the five $h_i$ of sum $h$ in decreasing order up to equalities, by relabeling. Enumerate all compositions of $\ell$ into the $\ell_i$ with the necessary singleton constraint. These data prescribe the four-element supports and all singleton supports.
2. There are at most $k-h$ supports of size three because lines of multiplicities at least three are pairwise orthogonal. Enumerate this multiset in nondecreasing bitmask order. The remaining degrees at each index are filled by two-element supports. In order of increasing index, fill its remaining degree with larger partners in nondecreasing order. This visits every multiset whose support degrees are $k$ at all five indices.
3. If $\ell_i=0$, the singleton space at $i$ is exactly the span of the $h_i$ missing lines. Thus when $h_i$ and $k-h_i$ are both at most three the block theorem applies. Also, for each listed line outside a particular frame, at most $k-2$ lines of that frame can have support intersecting its support. Otherwise orthogonality would force the outside line to be the remaining line of that frame.
4. For a pair $i,j$ take the unions of the supports of the lines belonging to $i$ but not $j$, and conversely. Intersecting unions force a zero entry on the residual matrix. This is impossible for $r=2$, and rules out the exceptional case at $r=3$. At $r=3$ also use the ordinary price if the first union contains all indices except $j$ and $k-h_j\le3$, or conversely. Indeed the preceding replacement then rules out an exceptional pair, since omitting $j$ leaves at least $h_j$ common axes in the $k$-space.
5. Compute (2) in integer units of $1/90$. All lists left with $B>0$ have $k=4$ and $B\le1$.

| $k$ | Lists enumerated | After the necessary conditions and block exclusions | Positive $B$ |
|---:|---:|---:|---:|
|4|91,411|2,052|34|
|5|37,156|385|0|
|6|1,601|42|0|
|7|40|0|0|

## Four varying axes

There are ten common columns including stretched height. Each pair has $b=4-r$ additional shared axes in the four-space. Let $Q,m$ now be the sum of squares and maximum over the $9+b$ shared internal axes. With $a=5/3$, define $w(t)=(a+4)t^2/(a+4t)$ and $p(t)=2(1-w(t)-w(1-t))$. Since $a\le3-c$, the [usual parity estimate](../../lead/line/README.md#projected-gaps-and-rotation-cost) applies with $w$ on every shared axis. Each common column's loss from six is at least $p(t)$ for each edge. Each additional shared column's loss from $g(|S|)$ is at least $p(t)/2$ on any of its edges. Indeed in [the two-class interpolation](../../a17/cover13.md#circle-costs-and-their-loss) the maximum within-class costs at $(0,0)$ for two through five indices are $0,1,2,4$, leaving losses $1,1,2,2$.

Since $B\le1$, we have for each pair
$$
 1\ge\sum_{\rm common\ internal}p(t)+\tfrac12\sum_{\rm additional}p(t)
 \ge (Q-bm^2/2)p(m)/m^2,\qquad Q>3-c+4m.
$$
Thus $m>.9$. Indeed $m>.5$ by $Q\le13m^2$, and on $[.5,.9]$ the expression $((3-c)/m^2+4/m-b/2)p(m)$ decreases and at $.9$ exceeds one for every pair type. The check is in [scalar.py](scalar.py).

Now use the [piecewise-linear cost](../../a17/cover13.md#rounding-a-column) $f$ with knot values $(0,1,4,9,16,25,36,49,69,91,100)/100$ at the tenths. For $\alpha=(1-m)/m$,
$$
 f(t)-t^2\ge\alpha(t^2-3p(t)/2)\qquad(0\le t\le m).
$$
Through $.7$ the bracket is nonpositive by monotonicity of $p(t)/t^2$. From $.7$ through $.9$ use $\alpha\le1/9$ for a positive bracket, testing the difference at the knots by concavity between them. Above $.9$ use $f(t)\ge t$. On additional shared axes use $t$, gaining at least $\alpha t^2$ over the square. The total gain at least $\alpha(Q-3/2)$ pays $4(1-m)$, since $3-c\ge5/3$. Thus the ten common columns including height can all use $f$.

By [the cut check](../../a17/check_cover13.py), the common cost on an edge is at most its count $N_e$ over ten balanced cuts plus $1/2$, using total loss at most one. On any four vertices the sum of common costs is at most the sum of their six counts. Therefore
$$
 N_e\ge\lceil8-(4-r)-c_e-1/2\rceil,
 \quad
 \sum_{e\subseteq U} N_e\ge48-\sum_Sg(|S\cap U|)-\sum_{e\subseteq U}c_e\qquad(|U|=4).
$$
On any triangle of equal frames, total count is at least $24-8-3/2$, hence at least sixteen by triangle parity. A count lower bound of four in the first test identifies exactly the equal-frame pairs. For each of the 34 lists the enumerator checks all $\binom{19}9=92378$ multisets of ten balanced cuts. None satisfies these necessary inequalities. This completes the theorem by four-step spacing and the usual tile count. The aligned construction attains the bound.

## Heights and replay

The [height extension](height.md) continues to hold if (1) is required up to the corresponding span. Indeed its error $\eta\le10^{-6}$ raises the linear demand tolerance to $20\eta$ in aggregate as in [rank.md](rank.md#heights). If $B\le0$ then the height loss itself is at most $20\eta$. Every replacement here reduces directly to the aligned or small-block theorem without changing heights. In the four-axis conversion the allowance one becomes $1+20\eta$ initially, and $Q\ge3-c+4m-\eta$. The check for $m>.9$ still holds, and $Q-(3/2)(1+20\eta)\ge4m$. Even allowing final demands $8-42\eta$ and total losses $1+420\eta$ as in the height argument does not change any count tests. The single-edge ceiling arguments have fractional parts at least $1/6$, the four-vertex bounds are in multiples of $1/90$, and $24-8-3/2$ remains above fourteen with these losses.

The integer enumerator uses at most 35 support entries and ten pairs at any step. The largest counters are below four million. Run from the repository root with assertions enabled. Logs are [incidence.log](incidence.log), [scalar.log](scalar.log), and [replay.log](replay.log).

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 0 g++ -std=c++17 -O3 -Wall -Wextra -ftrapv sprint/a60/line/incidence.cpp -o sprint/a60/line/incidence
taskset -c 0 sprint/a60/line/incidence
taskset -c 0 venv/bin/python -B sprint/a60/line/scalar.py
taskset -c 0 venv/bin/python -B sprint/a17/check_cover13.py
```
