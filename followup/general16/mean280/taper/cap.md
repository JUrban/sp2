# Paying for angular slack by reduced weight

[Exact check of three univariate signs](cap.py) · [Coefficients](cap.log) · [Unweighted test](../degrees.pdf)

## Weighted spherical polynomial bound

Let $v_i$ be a nonempty finite list of unit vectors in $\mathbb R^m$
with weights $0<w_i\le1$. Suppose
$$
 v_i\cdot v_j \le s+\delta(1-(w_i+w_j)/2)\quad(i\ne j).
$$
Here $\delta\ge0$. Let $f$ have nonnegative zonal coefficients in
dimension $m$ with constant coefficient $f_0>0$. It suffices that
$$
 f(t)\le0\qquad(-1\le t\le s),
 \qquad f(s+r\delta)\le r f_0\quad(0\le r\le1).
$$
Then the **same upper bound as for the unweighted code at $s$** holds,
$$
  \sum_i w_i\le f(1)/f_0 .
$$
The second condition follows from $f(s)=0$, convexity on
$[s,s+\delta]$ and $f(s+\delta)\le f_0$. These conditions also
make sense for $s<-1$ with an empty first interval.

Indeed let $M=\sum_i w_i$ and $V=\sum_i w_i^2$. The full kernel sum
with product weights is at least $f_0 M^2$ by harmonic positivity.
The diagonal contributes $f(1)V$. The rest is at most
$$
 f_0\sum_{i\ne j} w_i w_j (1-(w_i+w_j)/2)\le f_0 M(M-V)
$$
by adding the missing nonnegative diagonal of this last expression.
Cancel and divide by $V>0$. This proof does not need a prior bound on
the total weight or the size of the support.

## Application in dimension sixteen

At any center of a packing of unit balls take the neighbors with squared
leg lengths $4+x_i$ up to $4+h$, $0<h\le .15$. Give neighbor $i$ weight
$w_i=(1-x_i/h)_+$ and discard zeros. Let $u_i$ be its unit direction.
For distinct indices its angular products satisfy
$$
 u_i\cdot u_j\le c=1-\frac2{4+h}\le\frac{43}{83},\qquad
 u_i\cdot u_j\le\frac12+\frac{x_i+x_j}{16}.
$$
The first bound uses monotonicity of the cosine in the two legs. The
second follows by bounding the product of squared lengths below by
$16+4(x_i+x_j)$ and taking the tangent to the resulting square root.

**Theorem.** Fix any two distinct directions $u,v$ in the list and
put $t=u\cdot v$. Sum the weights of the other directions which have
product at least $1/2$ with both. This sum is at most
$$
 U(t)=
 \begin{cases}
 0& t<-1/2,\\
 -1-1/t& -1/2\le t<-1/16,\\
 15& -1/16\le t<-3/86,\\
 28(1-s)/(1-14s)&-3/86\le t<0,\\
 14(1-s)(2+15s)/(1-14s^2)&0\le t\le1/3,\\
 28(1-s)(1+16s)/(1+2s-16s^2)&1/3<t\le c,
 \end{cases}
 \quad s=\frac{t}{1+2t}.
$$
In particular at $t=1/2$ the bound is 210, exactly the value of
the elementary estimate for contacts.
The assertion also holds for any other weighted code satisfying the
two product bounds with $x_i=h(1-w_i)$.

### Projection without charging the difference coordinate

Write $B=1/\sqrt{2(1+t)}$. No common direction exists at $t=-1$.
Otherwise each has bisector coordinate at least $B$. This settles
$t\le-1/2$, including equality. For $t>-1/2$ denote the coordinates
along the unit bisector and normalized difference by $P_i,Q_i$, and
put $r_i=(P_i^2+Q_i^2)^{1/2}$. Then
$$
 B>.57,\qquad P_i-B\ge\sqrt{\frac{1-t}{1+t}}|Q_i|\ge |Q_i|/2,
 \qquad |Q_i|\le\frac{c-1/2}{\sqrt{2(1-c)}}<.02.
$$
Write $e_i=P_i-B$. This gives
$r_i-B=e_i+Q_i^2/(r_i+P_i)\le1.04e_i$. For a pair,
$|Q_i Q_j|\le.01(|Q_i|+|Q_j|)\le.02(e_i+e_j)$, so
$$
 P_iP_j+Q_iQ_j\ge B^2+(B-.02)(e_i+e_j).
$$
If $B^2>c$, all remaining inner products are negative. The orthogonal
projections in dimension fourteen are affinely independent, using the
positive and negative parts of any putative affine dependence. This
gives the bound 15 when $t<-3/86$, since $B^2>43/83$ there.

For the other estimates set $b=1/2+(x_i+x_j)/16\le .51875$. The
unit directions of the projections perpendicular to both axes have
product at most
$$
 (b-B^2)/(1-B^2).
$$
Indeed, the assertion follows at once if $b\le B^2$ by the negative
numerator and the denominator bound $1-B^2$. If $b>B^2$, put
$D=\sqrt{(1-r_i^2)(1-r_j^2)}$. Concavity of $\sqrt{1-r^2}$ gives
$$
 1-D/(1-B^2)\le \frac{(r_i-B)+(r_j-B)}{1-B}.
$$
Since $(B-.02)(1-B)>1.04(.52-B^2)$ for $B>.57$,
$$
 P_iP_j+Q_iQ_j\ge B^2+(b-B^2)(1-D/(1-B^2)).
$$
The same estimates show that a zero projection precludes any other
direction in the sum, using strictness when $e_i+e_j>0$. All the
bounds for $t>-1/2$ are at least one.
### The four polynomial tests

The projected bound just proved equals
$$
 s+\frac h4(1-s)\left(1-\frac{w_i+w_j}{2}\right).
$$
Apply the weighted spherical bound in dimension fourteen with
$\delta=3(1-s)/80$ and the following choices.

| range of $s$ | $f(z)$ | parameter |
|:---|:---|:---|
| $s\le-1/14$ | $z-s$ | |
| $-1/14\le s\le0$ | $(z+1)(z-s)$ | |
| $0\le s\le1/5$ | $(z-s)(z+b)^2$ | $b=(1+s)/(1+14s)$ |
| $1/5\le s\le43/169$ | $(z+1)(z-s)(z+b)^2$ | $b=1/(16s)$ |

All have the required signs up to $s$, and convexity above $s$
follows by expanding in powers of $z-s$. The nonconstant zonal
coefficients are nonnegative by direct inspection in degrees one
and two and by Lemma 2 of the [contact proof](../degrees.pdf) for
the last two polynomials. The four constant coefficients are
$$
 -s,\quad 1/14-s,\quad (2b-s)/14-s b^2,\quad
 (3/16-s+2b(1-s)+(1-14s)b^2)/14.
$$
For the linear polynomial $\delta\le-s$. The other three satisfy
$f(s+\delta)<f_0$ by rational polynomial checks. Multiply the slack
by the square of the denominator in $b$ when present. Its degrees
are at most $2,5,6$. On linearly mapping each range to $[0,1]$ all
its Bernstein coefficients at these degrees are positive. See
[the full list](cap.log), reproduced by the following command using
only the Python standard library.

~~~sh
set -eo pipefail
python -ISB cap.py | diff -u cap.log -
~~~

The ratios $f(1)/f_0$ now give the required cases of $U$. In the
linear case $1-1/s=-1-1/t$. Keep the stronger rank estimate on the
part of the quadratic interval specified in the theorem.
