# An explicit tolerance and finite stability inequality

**Result.** In [the local theorem](local.md) one may take $e=10^{-14}$ in the Euclidean metric. In particular $5\cdot10^{-15}$ suffices in the [common-translate theorem](../lead/layers/tolerance.md). We give a proof with explicit bounds, using its notation and the [binary assignment](../a46/hybrid/binary/README.md). These constants are conservative.

Let $F$ be any finite family satisfying the local theorem, $U$ its union of radius-$R$ disks, $m$ the final multiplicity, $\mathcal L$ the sum of short-edge squared excesses above one, $\mathcal T$ the critical triangles. Use the two graphs in [local.md](local.md) and its local labels. Match critical triangles as in §5 of the common-translate proof, with tolerance $10^{-4}$ in **both** orders in [the six-site normalization](six.md), requiring the six sites connected by links. Write $t$ for the larger of the two normalization errors of a matched pair and $n_0$ for the number of unmatched triangles. For each ordering either choice of the initial base end is allowed, with the other base ordered to fit the six positions. One can fix an ordering of each initial base once for all. The matching is unambiguous since after fixing the first triangle the three partner slots have radius $10^{-4}$ and projected separation is at least $1/2$.

Let $e_p^0$ be the [angular slack](../a46/hybrid/binary/slack.md) **excluding** all critical group surpluses. It includes the noncritical grouped surpluses split equally among their three sites, the residual angular width after subtracting the negative-block integrals, and any gains restored from clamping. The exact choices below ensure $e_p^0\ge0$. Then
$$
 2|U|-|F|\ \ge\ 
 5\cdot10^{-15}\mathcal L+
 \frac1{200}\sum_p e_p^0+
 \frac1{8000}\sum_{\rm pairs} t+
 10^{-27} n_0 + \frac14\int_U(2-m).
 \tag{E}
$$
In particular all five defects have vanishing mean along families approaching the finite bound. When counting a large square the integral can be enlarged to its $R$-padded square, counting $m=0$ outside $U$ and replacing $|U|$ on the left by the area of that square.

## 1. Angular checks

Use
$$
 z_0=10^{-10},\qquad s_0=10^{-8},\qquad Y_0=T-z_0,\qquad K_0=1/2-z_0.
$$
Every local Hamming squared lower bound holds with a loss of at most $z_0$, since two local errors differ by at most $1600e$ and the [rounding bound](../lead/layers/pair.md) loses at most that norm plus its square. A link has difference error at most $e$. Equal words with opposite parity give an excess at least the sup norm of their shift-error difference. On a critical triangle every edge is a link, every leg has Hamming distance three, and each squared leg is at least $T-e^2$.

The independent program [robust.py](robust.py) checks the finite comparisons with these enlarged bounds. At the repository root run

```sh
venv/bin/python -B sprint/a60/robust.py
```

See [robust.log](robust.log). It uses exact rational subdivision and directed Arb balls at 128 bits. The recursive test bisects a longest side of any unresolved closed rectangle and requires success before depth 37. Here is the specification of the checks, in the notation of the [multiplicity](../a46/hybrid/binary/multiplicity.md) and [area](../a46/hybrid/binary/area.md) proofs.

* In `angular` use the unchanged radii of the support tests. The critical projections are checked on both closed boxes, with leg lower endpoint $Y_0$. Every Hamming comparison in the cyclic tests uses its lower square diminished by $z_0$. The one-companion split keeps the true upper bound $T$ on its own edge. Replacing radii by upper endpoints is valid by the two checked radial-difference inequalities, the lower bounds $.15,.29$ and the unchanged companion radius bounds. In the first-kind tests a comparison outside the weak pair has lower square at least $3/4-z_0$. In the second-kind tests all used radii are at most $.715$ and the comparison of square $1/4$ is omitted as before. Ordered signatures are enumerated via all integer distances from zero to seven satisfying triangle inequalities and perimeters at most fourteen, including the additional odd-perimeter cases of [the metric extension](../a53/rotation/metric.md). The program checks 10 ordered negative triples, 928 possible fourth-distance tuples before identifying equal charges, and both orientations of cyclic orders. The extra angular bounds for connecting the supports of a triple in [local.md](local.md) are verified here too. This proves $m\le2$ almost everywhere after diagonal deletions.
* Compact feet are strictly active since $C-1<K_0$. A short cut meeting one of a different word gives an acute triangle with $X\in[1,T]$, $Y,c\in[Y_0,2)$ and squared circumradius at least $L(1,Y_0,Y_0)>D^2$. When grouping or transferring, the squared radius is at most $M=L(T,C,1.6)<K_0$. A fourth competitor in its closed disk would have squared gaps at least $K_0$ to all three vertices, with at least one of the gaps on each base-apex pair at least $Y_0$. Indeed a competitor selected from a base end cannot have the base word, since one of its parity comparisons would require at least $2-z_0>4M$. Here selection for this geometric test means Hamming distance at most three in the local chart. If selected from the apex alone the competitor must differ from the apex word. The other comparisons follow from the Hamming triangle inequality. These arguments use the local labels even if a redundant long cut is absent. Thus the original half-angle corresponding to the base would, if split, be at least $G(M,M,K_0)$, strictly above its upper bound $G(Y_0,Y_0,T)$. Either other half-angle, if split, would be at least $(G(M,M,K_0)+G(M,M,Y_0))/2$, strictly above its upper bound $G(1,Y_0,1.6)$. Here $G$ is the clipped cosine-rule angle. Both assertions are checked in `corners`. Increasing both radii is valid for each new gap since $M<K_0$. The upper angles come from the acute original triangle, by decreasing adjacent squares to their lower endpoints. This proves grouping and transfer even at ties.
* The remaining checks in `corners` and the mixed-corner subdivisions use the same monotonicities as the binary proof, now with $Y_0$ as leg lower endpoint. Negative or clamped short charges leave enough room because the mixed angle exceeds $.88$, against ordinary charge below $.288$. Each noncritical group has surplus at least $s_0$ in angular units. Each ungrouped interior gap involving different words has at least $s_0$ spare, and the same is true without a short side for any labels. This includes incoming transfers, and long-long gaps by the positive lower bound on $[C,2]^2$. At a circle endpoint a compact ordinary direction leaves at least $.5-.288$. These surplus statements concern the widths before paying for negative blocks.
* In `blocks` use lower squared bounds $a-z_0,b-z_0,c-z_0$ for the three negative signature entries. The chord comparison on radial rectangles uses the largest cosine over their four corners, valid since holding one radius fixed gives $Au+B/u$ with $A>0$ in the other radius. The exception of square above $1.38$ and the fixed clearances $.399,.55,.59$ are checked with the diminished lower bounds. The endpoint noncoincidence test uses $(1.2-\sqrt{K_0})^2<K_0$. Distinct endpoints have labels of weights $4,5,6$ relative to the center and cannot be complementary. These tests give disjoint block interiors, no penetration by ordinary charges from outside, and the same exclusions of grouped sectors as in the binary proof. For the incursion bound use $a-z_0$ or $b-z_0$ in the angular lower bound. The cost integral starts at $5/18-z_0/3$ by the centroid argument. Its upper sum uses 64 right endpoints because $f(x,t)$ increases with $t$. Every terminal rectangle either excludes the block or proves the charge in radians is below the available width by at least $s_0$. A single block therefore leaves $e_p^0\ge s_0$, regardless of all other payments.

## 2. Short sides, diagonal deletions and the total estimate

At an interior meeting of two same-word cuts write $p=0$, $o$ for the meeting point, $r=|o|^2$, and $s,t'$ for the two cut neighbors. Both have parity opposite to $p$, since we omitted diagonals. Write $X=|s|^2,Y=|t'|^2$, and $d$ for the norm of the shift-error difference between $s,t'$. Then $d\le16e$ and
$$
 2-d^2\le |s-t'|^2\le4r,\qquad
 |s+t'-2o|^2=4r-|s-t'|^2\le d^2,
 \qquad X+Y=2o\cdot(s+t')\le2+2d .
$$
Thus both are short. Moreover $d\le\sqrt7(X+Y-2)$. At a circle endpoint the derivative in $X$ of $f(X,1/2)-A(X,1/2)$ equals
$$
 \frac{1/\pi-(X-1)/2}{2\beta\sqrt{X(2-X)}}>2\qquad (1\le X\le T).
$$
Hence a circular short half-side leaves at least $X-1$ unreserved even after clamping, since $f(T,1/2)>.6$. For an interior same-word meeting use that $|\partial_r(f-A)|<10$ on $1\le X\le1.001,\ .499\le r\le.5$, immediate from $f_r=\sqrt X/(2r\sqrt{4r-X})$ and $A_r=(D^2-r)f_r/\beta$. Thus the combined difference is at least $2(X+Y-2)-5d^2\ge X+Y-2$. Reserve $f(X,r)-(X-1)$ and its counterpart. These positive widths below $1.06$ fit and suffice jointly. Any extra surplus can be discarded. A meeting on the circle counts as two circle endpoints.

For a deleted lens between diagonal partners $p=0,p'$ let $d\le8e$ be the norm of the shift-error difference. The lens of the two disks has width $2R-|p'|\le d^2$ and transverse extent at most $d$. It costs at most $2d^3$ counting both deletions. Every point $v$ of it satisfies $|2v-p'|\le d$, $|v|\ge R-d$. If both participants retained it provisionally, the support at $p$ must be a short-side sector with neighbor $s$ and $X=|s|^2$. Hence
$$
 s\cdot p'\ge\sqrt2|v|X-\sqrt X d\ge X-3d,
 \qquad X'=|s-p'|^2\le2-X+6d.
$$
The second edge is also a link, of identical word and opposite parity, and $X'<T$. Thus $d\le\sqrt7(X+X'-2)$. A fixed short edge is used by at most 68 such diagonals. Indeed one chooses its endpoint on the diagonal, and the other short neighbor within $1.2$ of the common corner, with at most $(1+4\cdot1.2)^2<34$ choices by separation. The total deletion cost is at most $25000e^2\mathcal L$.

Set $\lambda=10^{-14}$ and $h_p=\beta e_p^0/4$. The noncritical payments have enough room to reserve $\lambda(X-1)$ on each short edge that is not the base of a critical triangle while keeping $h_p$. At its chosen endpoint, a block, a noncritical group or an ungrouped mixed gap would supply at least $s_0/3$ in angular units, enough even for all 34 potential incidences since $\beta>.04$ and $X-1\le1/4$. In their absence the spare widths on circular and interior short halves suffice separately. In the grouped case of a critical triangle subtract $\lambda(X-1)$ from its surplus, allowing a double subtraction if the same base has two groups. Thus with $d_K=[K]-1/2-\lambda(X_K-1)$ the total estimate of §4 in the near-half-grid proof gives
$$
 \sum_p |V_p^*|-|F|\ge
 (\lambda-25000e^2)\mathcal L+\sum_p h_p+\sum_{K\in\mathcal T}d_K.
$$

By [six.md](six.md) a matched pair satisfies $d_K+d_{K'}\ge t/2000$. On any group with sides $X,Y,c$ the area derivative bounds in that proof give
$$
 d_K\ge .09\max(X-1,Y-T,c-T)-.42e^2.
 \tag{1}
$$
Form $g_p$ by adding to $h_p$ the matched sums split equally among their six sites, and the positive parts of unmatched terms split among their three sites. Write
$$
 \mu=\sum_p g_p\delta_p+(2\mathbf1_U-m)\,dA.
$$
It is nonnegative. It follows that
$$
 2|U|-|F|\ge 5\cdot10^{-15}\mathcal L+\mu(\mathbb R^2)-e^2 n_0 .
 \tag{2}
$$

## 3. Paying for all unmatched triangles

The [quantitative companion argument](companion.md) proves that for every unmatched triangle with base midpoint $o$,
$$
 \mu(B(o,2))\ge10^{-18}.
$$
Each point belongs to fewer than $14^6$ such disks, since the three sites are within $3.2$ and the number of sites there is bounded by $(1+4\cdot3.2)^2<14^2$. Thus $10^{-18}n_0\le14^6\mu(\mathbb R^2)$. In (2) keep one quarter of $\mu$ to pay $10^{-27} n_0+e^2 n_0$. This suffices since $14^6(10^{-27}+10^{-28})<10^{-18}/4$. The remaining mass gives (E) with room to spare. The upper number density and sharpness follow as in the common-translate theorem.
