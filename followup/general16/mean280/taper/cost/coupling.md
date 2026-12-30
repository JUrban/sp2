# Charging angular pairs and the total mass in one inequality

[Original weighted criterion](../criterion.md) · [Total bounds](../total/README.md) · [Use in density](../../../tapered/criterion.md)

Fix any of the three widths in the total bounds and use the corresponding
$N$. Write $M=\sum_i w_i$, $A=\sum_i w_i(1-w_i)$, and
$E=\sum_{i\ne j} w_i w_j\sigma(t_{ij})$ for a score on the angles.
Allow either sign for $\eta$ in the original criterion, and use any
of the admissible prices stated there. For reference, writing $K,J$
for their combined allowance and payment, test
$$
 D(t)=\sigma(t)+B(t)-\eta+d(t)F(1;t,t)-2v^\top b_0(t)+K(t)\le0
$$
and
$$
 \sum_{\mathrm{cyc}}[D(x)+N(F(x;y,z)-J(x;y,z))]\le0.
$$
Here $d(t)=1-(8/h)(t-1/2)_+$ as before. The [wider directional
bound](../joint.md) can be used in $K,J$. One may also take no prices.

**Conclusion.** With no restriction on the mass except $M\le N$,
$$
 E\le \big(g+B(1)-\eta\big)M+\eta M^2-\big(B(1)-\eta\big)A .
 \tag{1}
$$
In the case $\eta=-q\le0$, for any pivot $m$ this gives
$$
 E+(2qm-g-B(1)-q)M+(B(1)+q)A+q(M-m)^2\le qm^2 .
 \tag{2}
$$
The diagonal bound $d$ holds throughout these widths, as in the
total bounds. Follow the argument of the original criterion to
the sum over ordered distinct pairs with weights $w_iw_j$.
The $\eta$ term is exactly $-\eta(M^2-M+A)$ and the zonal kernel
sum is bounded below by $-B(1)(M-A)$. All other steps are unchanged.
This yields (1). Complete the square to obtain (2).

The validity of (1) is simultaneous over all subsets of the neighbors,
since the inputs can use a packing consisting just of the chosen
neighbors and the center. For $q>0$ the last term in (2) also controls
the variance of $M$ between sites, even when the average $M$ equals
the pivot. The third term charges intermediate squared lengths.

## Use without a third angular variable in the density calculation

Suppose $\sigma(t)=0$ for $t<1/4$. The largest squared side of a
triangle contributing to $E$ is at most $2(4+h)(1-1/4)\le6.3$.
Indeed $u^2+v^2-2uv/4$ is increasing in each leg length on
$[2,\sqrt{4+h}]$. Thus $E$ is confined to the all-short triangle
domain of the density calculation. Set $c=2qm-g-B(1)-q$.
Use any price $\lambda\ge0$. Ignoring only the square, add
$\lambda q m^2$ to the site constant and subtract
$$
 \lambda w_i\left[c+(B(1)+q)(1-w_i)\right]
$$
from its short diagonal at neighbor $i$. Subtract
$2\lambda w_iw_j\sigma(t_{ij})$ from the term for the unordered
pair $i,j$ of short neighbors. Their sum with the added constant
is nonnegative by (2). The sign test on triples with a long opposite
edge is unchanged. This allows a trade between the total and the
angular distribution. Its numerical effect depends on attainable
choices of the constants.
