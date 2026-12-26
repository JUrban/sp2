# Exact density under continuous perturbations of half-grid shifts

Use minimum separation $\sqrt2$ and full translates of $D_j$ above a line, with common internal orientation. Heights and multiplicities are unrestricted. Suppose that in each height interval of length strictly less than $1/2$ there is an origin relative to which each shift is within coordinate sup norm $\epsilon$ of a half-integer shift. The origin may change between intervals.

**Theorem.** In each row the sharp number density is as shown. In particular these improve the [previous perturbation estimate](../../local/checkerboard-half-grid-perturbations.md) by removing its density loss in the indicated neighborhoods. For $j=13$ we also have an [independent proof for arbitrary shifts](line14.md).

| Internal $j$ | Dimension | $\epsilon$ allowed | Sharp number density |
|---:|---:|---:|---:|
|13|14|$1/(8\sqrt2)$|4|
|14|15|$5/112$|8|
|15|16|$5/224$|16|

The [half-grid examples](../../geometry/unions.md) attain these bounds. The 15D and 16D values match the [unrestricted lower benchmarks](../../external/alexlegeartis_SpherePackings/LOWER_BOUNDS_1_96.md).

## Local constraints

Take $r=2,4,8$ in order. Suppose $2r+1$ occurrences have span less than $1/2$. Relative to the local origin write their shifts as half-integer vectors plus perturbations $z_i\in[-\epsilon,\epsilon]^j$. Double the half-integer vectors and reduce modulo two, giving binary words with pairwise Hamming distances $H$. Put $\delta=2\epsilon$. Each coordinate's absolute perturbation difference $u=|z_{i,h}-z_{k,h}|$ is at most $\delta$. Its rounding residual has magnitude $u$ on agreeing bits and $1/2-u$ on differing bits. Write $g$ for a pair's absolute height difference and $D$ for its squared internal distance. Then $D\ge2-g^2>7/4$.

If $H\le2$, with $m$ the maximum rounding residual, correcting parity gives $D\le1-2m+2m^2+(j-2)\delta^2<7/4$. For $H\ge3$ parity can be corrected on a differing bit at cost at most twice the minimum $u$ there. Thus
$$
 D\le H/4-(1-\delta-2/H)\sum_{\rm diff}u
          +\delta\sum_{\rm agree}u. \tag{1}
$$
In particular $D\le H/4+(j-H)\delta^2$, which for $H\le6$ is strictly less than $7/4$ in all rows. Thus $H\ge7$. Append the word parity as one more bit. The resulting length $l=j+1$ words have distances that are even and at least eight.

## A cut lemma for large binary codes

For $(r,l)=(2,14),(4,15),(8,16)$ consider any $N=2r+1$ binary words of length $l$ with all distances even and at least eight. Join a pair of distance eight by an edge. Then there exists an induced subgraph $T$ on at least $r+1$ vertices with these properties:

* For each bit, every remaining vertex has a neighbor differing in that bit.
* For every cut of the remaining vertices and every bit, among the edges of $T$ across the cut, the number agreeing in that bit is at most $R=2r-1$ times the number differing in it.

**Proof.** Write $B=(l r(r+1)-8\binom N2)/2$, equal to $2,6,32$ respectively. A missing edge costs at least two in the excess Hamming sum. A bit splitting the original vertices into sizes $m,N-m$ incurs a loss of $r(r+1)-m(N-m)=2\binom{r+1-m}2$ from the largest possible contribution. Thus
$$
 \#\{\text{missing edges}\}+\sum_{\rm bits}\binom{r+1-m}2\le B. \tag{2}
$$
For possibly negative arguments use $\binom x2=x(x-1)/2$. Either side can be designated the side of size $m$.

Use the following removal rule, recording the bit that prompted each removal.

1. If any vertex has no neighbor differing in some bit, remove it for that bit.
2. Otherwise, if some bit and cut violate the ratio bound, remove the smaller side of that cut for that bit, breaking a tie arbitrarily. In this case both sides contain both bit values. Indeed if one side is monochromatic of size $s$, each of its vertices has a differing neighbor across the cut, so there are at least $s$ differing edges and at most $s(N-2)$ agreeing edges there.

When removing a set, let $d$ denote the number of differing pairs between that set and the still surviving vertices in the recorded bit. Let $D'$ be the number of those pairs that are edges. Thus $d-D'$ counts missing pairs that disappear, and $D'=0$ in rule 1. After $k$ vertices have been removed let $U$ be the sum of all the $D'$ and let $M$ count surviving missing edges.

**Budget after removals.** For each bit choose either value as first. Write $m$ for its original count and $a,b$ for the numbers of second-value and first-value vertices, respectively, removed *for this bit*. Then
$$
 M+rk-\binom k2+\sum_{\rm bits}\binom{r+1-m-a+b}2\le B+U. \tag{3}
$$
To check this, start the count of $\sum d$ by giving each removed vertex all its original opposite-bit partners, using its recorded bit, for a total of $\sum(am+b(N-m))$. For each pair of removed vertices subtract at most one if their recorded bits differ since the removals occurred at different times. With the same recorded bit, subtract zero for equal values and at most two for opposite values, allowing simultaneous removal. Therefore
$$
 \sum d\ge\sum_{\rm bits}\left(am+b(N-m)+\binom a2+\binom b2-ab\right)-\binom k2.
$$
Now $M+\sum d-U$ is at most the initial number of missing edges. Insert this in (2) and complete the binomial in each bit to obtain (3).

If the first value has current count $t$, then $a\le k-(m-t)$, so $r+1-m-a+b\ge r+1-k-t$. In particular, as long as $k\le r$ and $U<\binom{r+1}2-B$, no bit becomes constant. Otherwise taking the absent value first would give
$$
 B+U\ge rk-\binom k2+\binom{r+1-k}2=\binom{r+1}2.
$$

**Finite induction.** The [integer check](check_local.py) proves these two bounds on $k,U$ for the entire removal process. It starts at $(k,u)=(0,0)$ and tracks an upper bound $u\ge U$. On $n=N-k$ remaining vertices, take the bit's smaller class of size $t\ge1$. By (3)
$$
 M\le B-rk+\binom k2+u-\binom{\max(0,r+1-k-t)}2.
$$
For a proposed removal of $p,q$ vertices of the two bit values, $1\le p+q\le n/2$, the counts of differing and agreeing pairs across the cut are
$$
 d=p(n-t-q)+q(t-p),\qquad A=p(t-p)+q(n-t-q).
$$
For a singleton use $D'=0$. Otherwise both values occur on both sides and $D'\le\min(d,\lfloor(A-1)/R\rfloor)$ by the violation. If the upper bound $u'$ on $D'$ permits $D'\ge\max(0,d-M)$, visit $(k+p+q,u+u')$. The checker enumerates all these transitions. The numbers of distinct states, including the initial one, are 2, 2 and 15. All obey the required bounds. Since every removal increases $k$, the process must stop with at least $r+1$ vertices and both stated properties. This proves the lemma.

## Continuous conclusion

Apply the lemma to the parity-extended words. In each original coordinate apply the cut bound to the cuts defined by thresholding that coordinate of the perturbations. Integrating over the threshold weights each crossing by the absolute difference $u$. Summing gives
$$
 \sum_{e\in T}\sum_{\rm agree}u\le R\sum_{e\in T}\sum_{\rm diff}u.
$$
Since $(R+1)\delta\le5/7$, (1) summed over $T$ yields $\sum_{e\in T} D_e\le\sum_{e\in T} H_e/4$. On $T$, the original Hamming distances are seven on edges changing the parity bit and eight on all others. Comparing with $2-g_e^2$ gives
$$
 \sum_{H_e=8} g_e^2\ge\sum_{H_e=7}(1/4-g_e^2). \tag{4}
$$
All edge sums here are restricted to $T$.

Every vertex is on a seven-edge. Within each connected component of $T$, the seven-edges connect all vertices, because a cut with no seven-edge has no eight-edge by the parity-bit cut bound. For a seven-edge (1) gives $g_e^2\ge1/4-(j-7)\delta^2$. Direct substitution gives
$$
 g_e\ge1/2-1/(R+1)
$$
in all rows. Place the heights in $[0,1/2)$ and split at $1/4$. Each seven-edge changes sides since $g_e\ge1/4$. It also changes the parity bit, so by connectivity every eight-edge stays on one side.

Let $b_i$ be a vertex's distance to the outer endpoint of its side, zero or $1/2$. For a seven-edge $e=ik$, $h_e=1/2-g_e=b_i+b_k\in(0,1/(R+1)]$. Thus $1/4-g_e^2=h_e(1-h_e)\ge R h_e^2$. An eight-edge has $g_e^2=(b_i-b_k)^2\le b_i^2+b_k^2$. Its degree count at each vertex is at most $R=N-2$ since there is a seven-edge there. Consequently
$$
 \sum_{H_e=8} g_e^2
 \le R\sum_i b_i^2\le R\sum_{H_e=7} (b_i+b_k)^2
 \le\sum_{H_e=7}(1/4-g_e^2).
$$
In the last two rows the seven-edge gap bound is strict, contradicting (4). In the first row the only possible equality has all $h_e=1/4$ and each seven-edge joining a zero depth to depth $1/4$. Then all lower vertices have depth zero and all upper ones depth $1/4$ since the lower interval is half-open. All eight-edge gaps vanish, again contradicting (4).

Thus at most $2r$ layers fit in any interval shorter than $1/2$. Their occurrence count in length $L$ is at most $4rL+O(1)$. Each layer has covolume two and bounded tile diameter, so uniform aligned cube counts imply the asserted upper number density $2r$.
