# Pair estimates and triangle transfer

Use [the notation of the accounting](README.md#accounting) and the [count proof](COUNTS.md#lis-quadratic-forms). In the following comparisons let $p=0.000070$. For a triangle with sides $d,e$ incident to a vertex, let $u$ be the cosine there and $t$ the opposite side. Call lengths near, middle or far by the thresholds in the accounting. We include all cases with $t>2.6$ when applicable. Put
$$
 10^6 R(u)=
 \begin{cases}
 5&0.245\le u<0.28,\\
 35&0.28\le u<0.35,\\
 110&0.35\le u<0.49,\\
 25&0.49\le u<0.497,\\
 0&\text{otherwise}.
 \end{cases}
$$
Use $W$ from the [clique estimate](CLIQUES.md#three-clique-comparisons).

## What the verifier proves

The slack $-P$ in (2) is always nonnegative by Li. In addition [pairs.py](pairs.py) verifies the following statements.

1. With $d,e$ near, $-P\ge R(u)+W(u)$. If $t$ is middle, one may add $2p$.
2. With one of $d,e$ near and the other middle, $u\ge0.30$ and $t>A$, the slack is at least $p$. With $t$ middle it is at least $3p/2$, regardless of the angle.
3. With both $d,e$ middle, $u\ge0.30$ and $t>A$, the slack is at least $p$.

For item 1, $t$ middle implies $0.35\le u\le0.5$. There is nothing to prove outside $[0.22,0.5]$ since [graph.py](graph.py) checks $y_j\le0$ on $[-1,0.22]$. For item 2 with $t$ middle one has $u\ge0.34$ and in either case checked $u\le0.58$. For item 3 one has $u\le0.62$. These follow from the law of cosines. At the thresholds both adjacent checks are made. For $0.22\le u\le0.46$ the verifier checks $y_j'\ge0$ and bounds the nonedge version of $W$ using the right endpoint on each subinterval. Above $0.46$ it simply adds the affine function $0.00225(0.5-u)$ to the polynomial on $[0.46,0.5]$.

To prove (3), retain the $R+W$ amount at every near-near corner. Each eligible incidence should receive $p$. If the opposite edge is longer than $A$, this is available at the same corner. If there are two near edges and one middle edge, item 1 covers both eligible corners from the near-near corner. If there is one near edge and two middle edges, item 2 at the two near-middle corners covers all three possible payments. These cases cover every eligible corner since the opposite edge is either near or longer than $A$. Each transferred amount stays in the same unordered triangle, whose three centers all belong to the finite packing. The argument still applies if a triangle with an eligible corner has a side beyond the range of the crop, since it then needs no transfer.

## Formula for the pair slack

Let $j$ be the maximum segment index of $d,e$. For group $m$ let $B_{ml}$ be Li's $l$th three-point block, so $B_{m0}=B_m$. With $L^{(l)}$ the initial vector of Legendre polynomials of length $\dim B_{ml}$ at $u$, put
$$
 h_m(u)=\left(2\mathbf 1^T B_{m0}L^{(0)}
   +\sum_l(1-u^2)^l (L^{(l)})^T B_{ml}L^{(l)}\right)/3.
$$
This is Li's symmetrized three-point polynomial with arguments $1,u,u$, by the normalized Gegenbauer value at one. Then
$$
 P(d,e,u)=\sum_{l=0}^{16}G_l(u)\phi(d)^T A_l\phi(e)
            +\sum_{m=j}^2 h_m(u)-\Pi(d,e,u),
$$
where $\Pi$ is the volume common to both caps. The polynomial part has coordinate degrees at most $3,3,28$.

## Overlap and derivatives

Here is the integral evaluation used in [pairs.py](pairs.py), equivalent to [Li's formulas][li]. Throughout the boxes $d,e\in[2,2.28]$, $0.22\le u\le0.62$. Put $h=d/2$, $k=e/2$, $r=1.3$, $s=\sqrt{1-u^2}$, $y=(k-hu)/s$ and $w=\sqrt{(r^2-h^2-y^2)_+}$. We have $y>0$ and likewise on interchanging $h,k$. When $w=0$ the two cap half-spaces meet only outside the open ball. Otherwise polar coordinates in the two-direction plane give $\Pi=4\pi/15$ times the sum over both orders of the integral of $(r^2-h^2\sec^2 x)^{5/2}$ from $\arctan(y/h)$ to $\arccos(h/r)$. This is the interior split of Li's Lemma 3.2. The integral is
$$
 r^5\arctan\frac{hw}{ry}
 -\frac{h(15r^4-10r^2 h^2+3h^4)}8\arctan\frac{w}{y}
 +\frac{hyw(9r^2-5h^2-2y^2)}8.
$$
It is checked by differentiating with respect to the lower endpoint, with $y=h\tan x$, and noting the zero at the upper endpoint.

By Li's Lemma 3.3, $\partial_u\Pi=4\pi w^5/(15s)$. For $c^2=r^2-h^2$ we have
$$
 -\partial_d\Pi=\frac{2\pi}3\int_y^\infty(c^2-z^2)_+^{3/2}\,dz
 =\frac{\pi}{12}\left(3 c^4\arctan(w/y)-y(5c^2-2y^2)w\right).
$$
This follows by slicing on the first boundary plane and integrating the circular power. Swap $d,e$ for the other derivative. The derivatives extend by zero at vanishing overlap.

On a box $\partial_u\Pi$ is largest at the two smallest distances and largest cosine, and smallest at the opposite corner. Indeed $h^2+y^2=(h^2+k^2-2hku)/(1-u^2)$ increases with each height and decreases with $u$ since $h-ku,k-hu>0$. For the other derivative magnitudes take the independent extrema of $c^2$ and $y$. The integral increases with $c^2$ and decreases with $y$, while $y$ decreases with $d,u$ and increases with $e$. This explains the two distinct distance arguments in **dd**.

## Finite arithmetic

First convert the polynomial part to a tensor of Bernstein coefficients over each root box in rational arithmetic as in [the count check](COUNTS.md#exact-comparisons). Round each coefficient upward on the grid $10^{-14}\mathbb Z$. Split a coordinate in half by de Casteljau averaging rounded upward at every step. This preserves upper bounds since all averages use nonnegative weights. The root scaled integers have absolute value below $2^{60}$ and rounded averages stay in the same range. The implementation uses signed 64-bit integers. All additional affine coefficient arrays are checked below $2^{55}$ in magnitude, and the scaled constant is below $2^{36}$, so additions and subtractions fit.

Prune boxes violating an opposite side constraint by monotonicity of $(d^2+e^2-t^2)/(2de)$ in $d,e$ for the positive thresholds $t=A,B$ used here. On the other boxes it suffices to bound the maximum polynomial coefficient plus the desired payment by zero, or by the overlap at the largest distances and smallest cosine. The last test uses the mean value theorem from the box center. Subtract the center overlap and the affine function of the displacements given by a possible gradient. In a coordinate of half-width $b$ and degree $m$, the $i$th coefficient of the displacement is $b(2i-m)/m$. For that coefficient use the derivative endpoint giving the smaller product. Thus each coefficient bounds the corresponding expression for every possible gradient, including the one supplied by the mean value theorem for each point. Gradient bounds and overlaps use Arb at 128-bit precision with lower enclosures rounded down on the same grid. All non-pruned leaves must pass at least one test.

[li]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/paper.pdf
