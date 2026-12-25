# Quantitative robustness around the checkerboard half-grid

Use minimum center separation $\sqrt2$. For $j=13,14,15$, consider complete parallel $D_j$ layers above a line, with common internal orientation. Suppose that after one common translation, each layer shift is within coordinate sup norm $\epsilon\le1/16$, modulo $D_j$, of a half-integer shift. The shift perturbations need not agree across layers. Put $k=4,8,16$ respectively, the [maximal same-height bundle sizes](../geometry/unions.md).

**Proposition.** The number density in dimension $j+1$ is at most

$$\frac{k}{\sqrt{1-16(j-7)\epsilon^2}}.$$

At $\epsilon=0$ this is the sharp half-grid density. For small $\epsilon$ the upper bound exceeds that value by only $O(\epsilon^2)$, uniformly over the placement and abundance of the perturbations.

For each layer choose one nearby half-integer shift and label it by the parity of the doubled shift on each coordinate. Among any $k+1$ layers there is a pair whose labels have Hamming distance $H\le7$. Otherwise their nearby exact half-integer shifts would all differ by at least eight half-integer coordinates, so all their whole cosets could be placed together at the same height, contradicting the same-height bound.

For the selected pair, rounding residual magnitudes of their true shift difference are at most $2\epsilon$ on the $j-H$ agreeing coordinates, and of the form $1/2-a_i$ with $0\le a_i\le2\epsilon$ on the $H$ disagreeing ones. Write $D$ for the squared internal torus distance. If $H\le6$ and $D\ge7/4$, apply the [pointwise rounding bound](maximal-checkerboard-bundles.md) with $w(a)=7a^2/(3+8a)$ to get

$$D\le H/4+(j-H)w(1/8)\le6/4+9(7/256)<7/4,$$

a contradiction. If $H=7$, correct parity on a disagreeing coordinate with the smallest $a_i$, at cost at most $2\min_i a_i$. Squaring residuals on the seven disagreeing coordinates gives

$$D\le7/4-\sum_i a_i(1-a_i)+2\min_i a_i+4(j-7)\epsilon^2
\le7/4+4(j-7)\epsilon^2.$$

The last step uses $1-a_i\ge7/8>2/7$. Thus in either case the pair's height difference is at least $L=\sqrt{1/4-4(j-7)\epsilon^2}$. Every interval shorter than $L$ contains at most $k$ layers, and the number density of each layer in its fiber is $1/2$. This gives the claimed upper bound $k/(2L)$.
