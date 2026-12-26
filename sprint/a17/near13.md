# The exact 14D bound for continuous motion of checkerboard layers

Use separation $\sqrt2$ and full translates of $D_{13}$ over a line. The orientations agree. Heights and multiplicities are unrestricted. Suppose that in each height interval of length strictly less than $1/2$ there is an origin relative to which each shift is within coordinate sup norm
$$
 \epsilon=1/(8\sqrt2)
$$
of a half-integer shift. The origin may change between intervals. Then the sharp upper **number density is four**.

This replaces the [quadratic loss in the perturbation bound](../../local/checkerboard-half-grid-perturbations.md) by an exact result, with increased tolerance. It allows continuous perturbations of each layer independently. It imposes no maximality on the layers at a height. The [exact half-grid example](../../geometry/unions.md) gives attainment. The proof uses a finite combinatorial lemma on five binary words, with a [short integer check](check13.py).

## Reduction to five words

Suppose five layers have span less than $1/2$. Relative to the local origin write their shifts as half-integer vectors plus perturbations $r_i\in[-\epsilon,\epsilon]^{13}$. Let $w_i$ be the doubled half-integer vectors reduced modulo two, and $H$ a pair's Hamming distance. Put $\delta=2\epsilon=1/(4\sqrt2)$. In each coordinate the absolute perturbation difference $u=|r_{i,h}-r_{j,h}|$ is at most $\delta$. Rounding residuals have magnitudes $u$ on agreeing bits and $1/2-u$ on differing bits. Write $g$ for a pair's height difference in absolute value and $D$ for its squared internal distance. Then $D\ge2-g^2>7/4$.

If $H\le2$, with $m$ the maximum rounding residual, correcting parity gives $D\le1-2m+2m^2+11\delta^2<7/4$. For $H\ge3$ parity can be corrected on a differing bit at cost at most twice the minimum $u$ there. Thus
$$
 D\le H/4-(1-\delta-2/H)\sum_{\rm diff}u
          +\delta\sum_{\rm agree}u. \tag{1}
$$
In particular $D\le H/4+(13-H)\delta^2$, which for $H\le6$ is at most $55/32<7/4$. Thus every Hamming distance is at least seven. When $H=7$ we get $g^2\ge1/4-6\delta^2=1/16$, so such pairs differ in height by at least $1/4$.

## A combinatorial fact

For any five length-13 binary words with pairwise Hamming distances at least seven, there is a graph $T$ on the five indices with the following properties.

1. Its edges have Hamming distance seven or eight. Its seven-edges form a nonempty connected graph on all the vertices used by $T$.
2. In each bit position, and for each cut of the five indices into two classes, the number of edges of $T$ across the cut that agree in this bit is at most three times the number across the cut that differ in this bit.

Here are the full details of the [finite verification](check13.py). Split the five words by parity of weight. Distances within a class are at least eight and those across classes at least seven. The classes are nonempty since the total Hamming sum is at most $13\cdot6=78<80$. Relabel so that the first $p=1$ or $2$ words form the smaller class. Each bit can be complemented throughout to have minority size at most two. A constant bit is impossible since it would leave total at most $12\cdot6=72$ against a required minimum $80-p(5-p)\ge74$.

Each singleton bit contributes four to the total and each two-element minority contributes six. Enumerate the five singleton multiplicities of total $s$ and the ten excesses of the distances over their minima, of total $78-2s-(80-p(5-p))$. There are at most two singleton bits. For each list subtract the singleton contributions, leaving distances $r_{ij}$ formed from $n=13-s$ two-element minority columns. Regard such columns as edges with multiplicities $m_{ij}$ and degrees $d_i$ on five indices. Then
$$
 r_{ij}=d_i+d_j-2m_{ij},\qquad d_i=\sum_{j\ne i} r_{ij}-2n.
$$
This reconstructs all column counts uniquely. Retain the nonnegative integral lists. There are 15 for $p=1$ and 110 for $p=2$.

For each list start with the edges of distance seven and eight. Repeatedly discard edges having an endpoint on no remaining seven-edge. For each bit discard edges whose ends are disconnected in the subgraph of remaining edges differing in that bit. Repeat to a fixed point. The check verifies property 1 directly for this graph and property 2 by testing each bit type present against each of the 15 nontrivial cuts up to complement. No optimality of the discard rule is needed.

## Combining the continuous and discrete estimates

For each coordinate apply property 2 to the cuts defined by thresholding that coordinate of the perturbations. Integrating over the threshold weights each crossing by the absolute difference $u$. Summing over coordinates gives
$$
 \sum_{e\in T}\sum_{\rm agree}u\le3\sum_{e\in T}\sum_{\rm diff}u.
$$
Since $4\delta=1/\sqrt2<5/7$, (1) summed over $T$ yields $\sum_{e\in T} D_e\le\sum_{e\in T} H_e/4$. Comparing with $2-g_e^2$ gives
$$
 \sum_{H_e=8} g_e^2 \ \ge\ \sum_{H_e=7}(1/4-g_e^2), \tag{2}
$$
where both sums are on $T$.

To contradict (2), put all heights into $[0,1/2)$ and split at $1/4$. Every seven-edge changes sides because $g_e\ge1/4$. As seven-edges also change word parity and are connected on the used vertices, every eight-edge stays on one side. Each used vertex has depth $b_i$ given by its distance from the outer endpoint of its side, zero or $1/2$. For a seven-edge $e=ij$, let $h_e=1/2-g_e=b_i+b_j\in(0,1/4]$. Hence
$$
 1/4-g_e^2=h_e(1-h_e)\ge3h_e^2.
$$
Each eight-edge has $g_e^2=(b_i-b_j)^2\le b_i^2+b_j^2$. There are at most three eight-edges at each used vertex, so
$$
 \sum_{H_e=8} g_e^2
 \le 3\sum_{i\,\rm used} b_i^2
 \le 3\sum_{H_e=7} (b_i+b_j)^2
 \le \sum_{H_e=7}(1/4-g_e^2).
$$
At least one step is strict. If any $h_e<1/4$ the final one is strict. Otherwise every seven-edge has $h_e=1/4$. If all such edges have a zero-depth endpoint, the other endpoint would have depth $1/4$ and must be on the upper side, since the lower side is half-open. All upper vertices would then have depth $1/4$ and all lower ones zero. Every eight-edge would have zero gap, contradicting (2) immediately. In all other cases an edge with two positive depths makes the middle inequality strict.

Thus five layers cannot have span less than $1/2$. The occurrence count in an interval of length $L$ is at most $8L+O(1)$. Each layer has covolume two and bounded tile diameter, so uniform aligned cube counts imply the asserted upper number density.
