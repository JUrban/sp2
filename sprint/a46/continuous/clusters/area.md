# Pointwise area for the cluster allocation

Use [the notation](README.md), $d=D^2$ and $\beta=d-1/\pi>0$. As in [the original area argument](../../hybrid/binary/area.md), begin with the radius-$D$ disk and charge twice the area lost divided by $\beta$. The target of area one requires charges at most $2\pi$.

For a short half-side with squared length parameter $X$ and squared site-to-endpoint radius $r$ the charge is
$$
 A(X,r)=\frac{d f(X,r)-\sqrt{X(4r-X)}/4}{\beta},\qquad f(X,r)=\arccos\sqrt{X/(4r)}.
$$
Above $X=4r$ set both to zero. A compact ordinary side ($T\le X\le C$) pays $J(X)=A(X,d)$ on each half. Long sides ($X>C$) pay nothing. This upper-bounds all loss except the negative triple exclusions, since all short sides are kept in full and the entire ordinary caps can be subtracted. For each half-side reserve its nonnegative charge from its bearing on the corresponding side, replacing any negative charge by zero. We prove that the reservations fit and leave enough for every negative block.

## Interior triangles

An interior vertex of a selected region comes from three sites of the same cluster on a circle of radius below $R$. Their total squared gaps are strictly below $9R^2=9/2$ by the centroid identity. Every gap has square at least one, or at least $7/4$ if a nearest integer rounding with even sum is used. Thus at most one pair has such even rounding.

Choose arbitrary nearest roundings, taken cyclically around the triangle. They cannot all be odd. Otherwise the three integer rounding vectors sum to a vector with odd coordinate sum. For some coordinate the three absolute errors sum to at least one. On an odd pair the squared gap is at least $1+(2-S)m\ge1+3m/2$ with maximum absolute error $m$. Summing gives at least $9/2$, impossible. Thus there are two odd pairs with squares $1+a,1+b$ and an even diagonal of square $2-e$, where $a,b\ge0$, $0<e\le1/4$. Put $v=a+b$. The two maximum absolute errors on the odd pairs sum to at most $2v/3$. By the triangle inequality on each coordinate circle this bounds the maximum error on the diagonal. The squared error there is at most the maximum times $1/2$ and also at most seven times its square. Hence
$$
 0<e\le\min(v/3,28v^2/9).
$$

The squared circumradius satisfies
$$
 r=\frac{(2-e)(1+a)(1+b)}{4(1+a)(1+b)-(v+e)^2}
 \ \ge\ \frac{(2+v)^2}{4(2+2v+e)}.
$$
This uses $(1+a)(1+b)\le(1+v/2)^2$. Since $r<1/2$, we obtain $v^2<2e$, $0<v<2/3$, and
$$
 9.05(1/2-r)\le t(v,e):=\frac{9.05(2e-v^2)}{4(2+2v+e)}<0.1.
$$
For the last bound increase $e$ to $v/3$ and use $9.05v^2-5.1v+0.8>0$. In particular $r>0.47>d$.

On $1\le X\le T$, $0.47\le r\le1/2$, we have
$$
 -\partial_X A=\frac{2d+2r-X}{4\beta\sqrt{X(4r-X)}}>5,\qquad
 -\partial_r A(1,r)=\frac{r-d}{2\beta r\sqrt{4r-1}}<9.05.
$$
The first denominator uses $\sqrt{X(4r-X)}\le2r\le1$. The last expression increases in $r$ on this range by logarithmic differentiation. Its upper endpoint and the first lower bound are checked in [the code](check.py). As $A(1,1/2)=\pi/4$, this gives
$$
 A(1+a,r)\le\pi/4+t(v,e)-5a<0.89
$$
for a short edge. At a circle endpoint simply omit $t$.

## Fitting adjacent reservations

At a circle exit the short charge fits within the half-angle $f(X,1/2)$ since $\sin(2f)/4\ge f/\pi$ on $[0,\pi/4]$. The ordinary compact charge is bounded by $J(T)<0.24$ by monotonicity and is smaller than the circle half-angle $f(C,1/2)$. These facts handle all gaps involving a circular arc. For an interior corner let $\theta$ be the gap between its two normals.

* With no short edge, two ordinary compact directions have angular gap at least $G(C,C,1)>0.48$. For one ordinary compact and a long direction use $G(C,2,1)>0.24$.
* For two short edges the opposite side must be the even diagonal. Then $\cos\theta\le(v+e)/2\le2v/3\le4/9$, so $\theta\ge\pi/2-v$ by $\arcsin z\le3z/2$ on $[0,4/9]$. The sum of both charges is at most $\pi/2+2t(v,e)-5v<\pi/2-v$, since $t\le9.05v/12$. If a charge is clamped, use $G(T,T,7/4)>0.89$ for the remaining one.
* With one short edge and the other incident edge odd, the opposite side is again the diagonal. Use $G(T,C,7/4)>0.89+0.24$ if the other edge is compact, and $G(T,2,7/4)>0.89$ otherwise.

It remains to consider a short edge of square $1+a$ next to the even diagonal of square $Y=2-e$. Then $\theta=G(1+a,Y,1+v-a)$. At fixed $v,e$ the derivative with respect to $a$ is at least $-2$ throughout the interval from zero to the actual $a$. Indeed the derivative of the cosine is at most $1/\sqrt{(1+a)Y}$, while $\theta\ge G(T,2,1)$ and the cosine is positive. Consequently it suffices to prove
$$
 G(1,Y,1+v)>\pi/4+t(v,e).
$$
The cosine on the left times $\sqrt2$ is
$$
 \frac{Y-v}{\sqrt{2Y}}\le 1-e/4-v/2.
$$
On the right the corresponding quantity is $\cos t-\sin t\ge1-t-t^2/2$. We verify $t(1+t/2)<e/4+v/2$.

For fixed $v$ the ratio $t/(e/4+v/2)$ increases in $e$ in the stated range. For example its logarithmic derivative is
$$
 \frac{2}{2e-v^2}-\frac1{2+2v+e}-\frac1{e+2v}>0
$$
by $e\le v/3$ and $0<v<2/3$. Also $t$ increases in $e$, so take $e=\min(v/3,28v^2/9)$. Up to $v=3/28$ the ratio increases in $v$, being a positive constant times
$$
 \frac{v}{(2+2v+28v^2/9)(2+28v/9)}.
$$
This follows by differentiation, or by bounding the sum of the two logarithmic derivatives of the denominators by three. From $3/28$ onward the ratio decreases, being proportional to $(2/3-v)/(2+7v/3)$. For $v\le3/25$ use its value at $3/28$ and $t\le t(3/25,1/25)<0.067$, since $t(v,v/3)$ is increasing up to $3/25$. For $v\ge3/25$ use the ratio at $3/25$ and $t<0.1$. Both products with $1+t/2$ are strictly below one, as checked by exact rational arithmetic. This finishes the diagonal estimate and proves disjointness of all the reservations.

## Paying for negative blocks

Consider a negative triple $p,q,r$ with $x=|p-q|^2$, $y=|p-r|^2$, $c=h_{qr}$ and $\gamma=\angle qpr$. A possible loss at $p$ requires $x,y<C$ and $\gamma<f(x,d)+f(y,d)$. Call the smaller interval between the two bearings a block in this case. As in [the binary proof](../../hybrid/binary/area.md#negative-triples) its width need only pay for an upper bound on the loss.

No other compact direction or possible block endpoint lies inside a block. Indeed let $s$ give this direction and put $u=|p-s|^2$. Then $1/2\le u\le C$. The lower bounds $l,m$ on $qs,rs$ can be taken between $1/2$ and one with sum at least $3/2$. If $s$ is in the cluster of $q$ or $r$, use one for that gap and at least $1/2$ by the negative triple with $p$ for the other. In any other case $q,r,s$ itself is negative. The directed test `empty` takes $x,y,u\in[1/2,C]$, $x+y\ge3/2$, $l\in[1/2,1]$ and verifies
$$
 G(x,u,l)+G(y,u,3/2-l)>f(x,d)+f(y,d).
$$
This contradicts an intervening direction. Distinct potential endpoints cannot share a bearing since their mutual gap is at least $1/\sqrt2$ and their radii from $p$ range over $[1/\sqrt2,2D]$. Thus the blocks have disjoint interiors.

No ordinary reservation can enter from outside a block since the lower angular gap from a compact ordinary bearing to an endpoint exceeds $J(T)$ by the rectangle test on $[1/2,C]\times[T,C]$ with gap square $1/2$. For any short bearing from $s$ the lower bound on $qs$ is at least $3/2-c$ by the negative triple $q,r,s$. The total penetration from that end is therefore at most
$$
 I(x,c)=\max\!\left(0,0.89-\min_{1\le X\le T}G(x,X,3/2-c)\right).
$$
Use the analogous bound at the other end.

The centroid argument and angular intersection integral of the binary proof still apply by the lower bound $5/2$ on the sum of the three squared gaps. The test `budget` checks
$$
 \int_{5/18}^d \max(0,f(x,t)+f(y,t)-\gamma)\,dt
 <\beta\left(\gamma-I(x,c)-I(y,c)\right).
$$
Subdivide $x,y\in[1/2,C]$ and $c\in[1/2,1]$. On each box raise the lower bound on $c$ to at least $5/2-\min(1,x_{\max})-\min(1,y_{\max})$. Use this lower bound and rectangle minima to bound $\gamma$ from below, and the upper endpoint of $c$ for penetration. Use the lower endpoints of $x,y$ in the integral and 64 equal steps with right endpoints. Boxes where the block is impossible require no cost test. This accounts for every possible loss with the angular width remaining in its own block. The charges total at most $2\pi$ at $p$, proving the pointwise area bound.
