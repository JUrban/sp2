# Testing the total weight on three angles

**[Sharp extension](rank.md)** gives the same directional allowance through $h=4/15$ for packing neighbors. The shorter argument below uses weaker assumptions for $h\le1/8$.

[Increasing weights under projection](chain/boost.md) · [Unweighted test](../../angular/record/README.md) · [Weighted degree test](criterion.md)

Fix a site. Label its neighbors of squared distance $4+x_i$ by their
unit directions $u_i$ and give them weights $w_i=(1-x_i/h)_+$,
omitting zero weights. Use $0<h\le1/3$. For
$t_{ij}=u_i\cdot u_j$, $a_i=1-w_i$, put
$$
 c=1-\frac2{4+h},\qquad \alpha=h/4,\qquad
 b(t)=\frac8h(t-1/2)_+ .
$$
We have $t_{ij}\le c$ and $b(t_{ij})\le(a_i+a_j)/2$ for distinct
indices, by [the two product bounds](cap.md). Only these last conditions
are needed below except when taking a continuous change of weights.

## Charges in any direction

For $0<h\le1/8$ and any vector $v$,
$$
 \sum_i w_i\left(((v\cdot u_i)_+)^2-L\right)_+\le L,\qquad L=|v|^2/2 .
 \tag{1}
$$
This includes all the tilted directions $v=p u_j+q u_k$ used by the
[contact calculation](../../angular/tilt/README.md).

It suffices by homogeneity to take $|v|=\sqrt2$. Keep only
contributors $z_i=v\cdot u_i>1$. Let $M=\sum w_i$ on this list. We
first show $M\le30$. If the list has at least two members, none of
them is parallel to $v$ since $c<1/\sqrt2$. Project perpendicular to
$v$ and normalize. As both original components along $v/|v|$ exceed
$1/\sqrt2$, the new products are at most
$2t_{ij}-1\le\alpha(a_i+a_j)/2$. Indeed the derivative of
$(t-xy)/\sqrt{(1-x^2)(1-y^2)}$ in $x$ has the sign of $tx-y<0$,
and similarly for $y$. Apply the [weighted polynomial bound](cap.md)
in dimension 15 with $s=0$, $\delta=\alpha$ and $f(t)=t(t+1)$.
Its constant is $1/15$, $f(\alpha)\le1/15$, and convexity supplies
the intermediate comparisons.

Put $H=\sum w_i z_i^2$, $P=\sum w_i z_i$, $Q=\sum w_i a_i z_i$
and $S=\sum w_i a_i z_i^2$. Then
$$
 P^2\le2\left|\sum_i w_i u_i\right|^2
 \le (1+\alpha) M^2+(1-\alpha) M\le 30630/32<32^2 .
$$
Here the middle inequality uses the uniform product bound
$(1+\alpha)/2$, and the right side increases in $\alpha$ for $M\ge1$.
For $M<1$ the desired result is immediate. The other projection estimate is
$$
 H^2\le2\left|\sum_i w_i z_i u_i\right|^2
 \le H-S+P^2+\alpha P Q
 \le H+MH,
$$
using $Q\le S$, $\alpha P\le1$ and Cauchy. Thus $H-M\le1$.
## Total weight test

Fix $N\ge4$ and $m=N-1$, allowing real $N$. Put $B(t)=\sum_{j\ge1}
B_j Z_j^{(16)}(t)$ for finitely many $B_j\ge0$. Use functions
$W(t;u,v)$ such that for each root, with products $u,v$ to two other
points and product $t$ between those points, $W$ gives a positive
semidefinite kernel on the other points. One can use the projection
kernels of the [contact proof](../../angular/record/README.md), with
arbitrary features of $u$ and $v$. Write $D(t)=W(1;t,t)$.

For an edge of product $t$, and a third point with products $u,v$
to the ends, allow charges $J(t;u,v)$ symmetric in $u,v$ satisfying
$$
 \sum_{k\ne i,j} w_k J(t_{ij};t_{ik},t_{jk})\le K(t_{ij}),\qquad K\ge0 .
$$
For example, (1) gives a charge by averaging both orders of the
endpoints, with $K(t)=(p^2+q^2)/2+pqt$. We can use sums of charges
with nonnegative multipliers depending on $t$.

Take $\psi=0$. Alternatively if
$\sum_{i\ne j} w_i w_j\psi(t_{ij})\le576\sum_i w_i a_i$ and
$\psi\ge0$, use this $\psi$. In a packing one can take $\psi=b$.
Indeed sum the bound on $b$ over both indices and use the
[576 bound](chain/boost.md) on the list at product $>1/2$ at
each index. For $h\le1/3$ the weights at $h=1/3$ dominate the weights
in use.

**Criterion.** Suppose for every triple with $-1\le t,u,v\le c$ and
$1+2tuv\ge t^2+u^2+v^2$ we have
$$
 \sum_{\rm cyc}\left[
 \frac{N-2}m W(t;u,v)+ B(t)
 + \frac{(1-b(t))D(t)+ B(1)(1-(N-2)\psi(t)/576)}m
 + K(t)-(N-2)J(t;u,v)\right]<0.
 \tag{2}
$$
Then total weight $N$ is impossible. In the packing application
this proves the sum at each site is **strictly below** $N$ whenever
the charge bounds cover all packings. Uniform expansion continuously
decreases the sum to zero if it starts larger. The choice $\psi=0$
needs no cap bound or additional hypothesis on the products.

**Proof.** Suppose $M=\sum_i w_i=N$. Write $V=\sum_i w_i^2$ and
$A=N-V$. Sum (2) over ordered distinct triples with product weights
and divide by three. We have at least one triple. For one ordered
pair write $d=(w_i+w_j)/2$. The total third weight is $N-2d\ge N-2$,
so the net charge term contributes nonnegatively. Projection positivity
at each root leaves at worst the missing diagonal $w_iw_j^2D(t)$
with factor $(N-2)/m$ for root $i$. Averaging both orientations, this
is covered since
$$
 (N-2d)(1-b(t))\ge (N-2)d.
$$

It remains to check $B$. Represent the zonal kernel by vectors $y_i$
with squared length $B(1)$ and put $Y=\sum_i w_i y_i$ and
$Z=\sum_i w_i a_i y_i$. As $N-2d=N-2+a_i+a_j$,
$$
 \sum_{i\ne j} w_i w_j(N-2d)B(t_{ij})
 = (N-2)|Y|^2+2Y\cdot Z
 - B(1)\left[(N-2)V+2\sum_i w_i^2a_i\right].
$$
The first two terms are at least $-|Z|^2/(N-2)\ge-B(1)A^2/(N-2)$.
Furthermore $\sum w_i^2a_i=A-\sum w_i a_i^2\le A-A^2/N$.
The remaining constant and price terms contribute at least
$$
 \frac{B(1)}m\big[(N-2)(N^2-V)+2mA-(N-2)NA\big],
$$
since $\sum_{i\ne j} w_iw_j(a_i+a_j)=2NA-2\sum_i w_i^2a_i\ge2mA$.
Adding gives at least $B(1) A^2(2/N-1/(N-2))\ge0$, contradicting
the strict test.

The coupling of pair and triple kernels and the use of charges come
from [Kravatskiy's unweighted method](https://github.com/alexlegeartis/KissingNumbers/blob/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds/COUPLED.md).
Here the pair sum needs a correction because the mass available to
complete an edge depends on its two weights. The test only has three
continuous variables. An actual upper bound using it still requires
a certificate of (2).
