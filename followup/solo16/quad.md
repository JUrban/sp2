# Four short vectors and an upper bound for lattice packing in dimension 16

**Theorem under review.** Every lattice packing of equal balls in $\mathbb R^{16}$ has density at most
\[
 \frac{3148015804715809708694}{206435250001724580722025}
 <0.015249410188859 .
\]
This is about 3.68% above Barnes–Wall's density. This proof assumes no distance gaps. It uses the lattice property in both parity counting and an identity for quadruples. The unrestricted problem is still open.

Use the notation and proof of [the weighted count](star.md) with the [new certificate](quad.json). Normalize the minimum distance to one, let $N=65535$, take $T=19/50,\ \tau=1/4$ and let $X$ contain all lines of squared length at most $1+T$. The degree of the Laguerre expansion is now 49. The retention probability $\rho(b)$ is $1-4(b-2)$ on $[2,9/4]$ and zero beyond. The kernel uses six Chebyshev polynomials and even angular degrees up to ten. Recall that for distinct lines $x,y\in X$ of squared lengths $r,s$ the unordered image pair consists of $x-y,x+y$ in the same parity class. Their sorted squared lengths are $a,b$, with $a+b=2(r+s)$.

## 1. Three partitions

Fix $e=1/500$ and the disjoint intervals
\[
 I=[1.505,1.56],\qquad J_*=[1.22,1.499].
\]
For a line $v$ with squared length $a$ in $I$ let $m_v$ count representations $v=x+y$ by two distinct lines with $r+s\le2+e$, taking signs as needed and ignoring order. For $a\in J_*$ use $r+s\le2+2e$. The represented line is necessarily the shorter of the two image lines. We claim
\[
 \sum_{v:\,a\in I}\binom{m_v}2\ \le\
 \sum_{v:\,a\in J_*}\binom{m_v}2 . \tag{Q}
\]

Indeed two distinct representations counted on the left cannot share a line. If $x+y=x+z$ they coincide. If $x+y=-x+z$, then $|z-y|^2=4|x|^2\ge4$ implies $|z+y|^2\le4e<1$. Hence $z=-y$, which forces $x=-y$ and is impossible. A pair of representations thus gives four distinct lines admitting representatives $x,y,z,w$ with zero sum. Their signs are unique up to simultaneous negation, since a second choice would yield a vanishing proper subsum.

For these four vectors the three partitions give outputs with squared lengths
\[
 a=|x+y|^2,\quad d=|x+z|^2,\quad f=|x+w|^2 .
\]
By direct expansion, $a+d+f=|x|^2+|y|^2+|z|^2+|w|^2\in[4,4+2e]$. Each output has squared length at least 1. If $a\in I$, then
\[
 1.22\le (4-a)/2\le\max(d,f)\le3+2e-a\le1.499 .
\]
In particular only one partition of this signed quadruple has an output in $I$. The partition giving $\max(d,f)$ yields two representations counted on the right, since each pair of input lengths squared sums to at most $2+2e$. Break ties by any fixed ordering. The image determines the four lines and hence the unique partition on the left. This proves (Q).

## 2. Multiplicity bounds

For $v$ fixed choose the signs with $x+y=v$ and write $u=x-y$. Distinct representations give distinct lines $u$ in the class of $v$. Now
\[
 4-a\le |u|^2\le4+4e-a,\qquad |v\cdot u|\le 2e .
\]
Project the $u$ onto $v^\perp$ and normalize. The projections are nonzero. Put $D=4e^2/a$. The absolute inner products of different normalized projections are at most
\[
 h(a)=\frac{2+4e-a+D}{4-a-D}.
\]
Indeed the parity inequality bounds $|u\cdot u'|$ by $2+4e-a$ and projection changes an inner product or a squared length by at most $D$. This bound is decreasing in $a$ on the intervals used, as seen by writing it as $1-(2-4e-2D)/(4-a-D)$.

Here are upper bounds $M(a)$ on $m_v$. At a boundary shared between rows either upper bound applies.

| Interval for $a$ | $M(a)$ |
|---|---:|
| $[1.22,1.40]$ | 150 |
| $[1.40,1.45]$ | 90 |
| $[1.45,1.47]$ | 55 |
| $[1.47,1.48]$ | 48 |
| $[1.48,1.499]$ | 45 |
| $I$ | 40 |

To check a row, let $q$ be the square of the upper bound on the absolute inner product at the left endpoint. On the unit sphere in dimension 15 use one of the polynomials $t^2-q$ and $t^2(t^2-q)$. Their constant Gegenbauer coefficients are $1/15-q$ and $1/85-q/15$. The nonconstant coefficients are nonnegative for $q\le6/19$, by the normalized Gegenbauer recurrence. Each gives a bound of $1-q$ divided by the constant coefficient when that coefficient is positive. Take the smaller applicable bound and round down. The listed bounds suffice. The primary verifier uses the slightly sharper bound with denominator $4+4e-a-D$ instead of $4-a-D$. To see this, for squared lengths $s,t$ before projection use
\[
 \frac{s+t-4+2D}{2\sqrt{(s-D)(t-D)}} .
\]
The ratio increases in $s,t$ over the specified range, since $s-t+4-4D>0$ and likewise with $s,t$ exchanged. Take both at their upper limit. The second verifier uses $h$ directly.

## 3. The extra class allowance

Let $\lambda$ be the first entry of the array `rel` and $p(a)$ the polynomial given by the remaining three Bernstein coefficients of degree two on $I$. The certificate verifies $\lambda\ge0$. Use the functions $H,K,D,J,B$ defined in [the weighted count](star.md), so $J$ is the radial function including its diagonal correction. We impose one further radial condition
\[
 J(a)+m p(a)-\lambda\binom m2\le B \quad(a\in I,\ 1\le m\le40). \tag{R}
\]
On $I$ we have $J=H$. We modify only the last case of (4) in that proof. When $a\in I$ and $r+s\le2+e$ use $K+H(b)\le p(a)$. When $a\in J_*$ and $r+s\le2+2e$ require
\[
 K+H(b)\le-\lambda (M(a)-1)/2.
\]
Both cases have $b\ge4-a>2+\tau$.

To check the deduction, a line $v$ with squared length $a$ in either interval is the unique line below 2 in its parity class. All longer lines there have $b>2+\tau$. Each of its $m_v$ representations appears exactly once as a pair from $X$. All other contributions are bounded as before. On $I$, (R) permits an excess over the class budget $B$ of at most $\lambda\binom{m_v}2$. For $m_v=0$ use the original radial inequality. On $J_*$ we save at least $\lambda m_v(M(a)-1)/2\ge\lambda\binom{m_v}2$. Thus (Q) pays for all the excesses. The sum of $J$ over lines plus the sum of $K$ over unordered pairs in $X$ is at most $NB$. The positive semidefinite inequality (1) and Poisson summation in [the weighted count](star.md) give the claimed rational bound.

## 4. Verification

Run the following with NumPy and python-flint from this directory.

~~~sh
python -B quad_check.py
python -B quad_cross.py
~~~

Both programs use the verification methods of [the weighted count](star.md) and [the partner argument](partner.md#4-checking-the-continuum) for the radial polynomials, unbounded rays, matrix signs and triangle polynomials. The [first verifier](quad_check.py) slices polygons in $U=b-2,L=r+s-2$, checking all pairs except the positive region at the original or stronger bounds. It also checks each negative subinterval separately, using [517 boxes in all](quad.log). The [independent verifier](quad_cross.py) clips rectangles in $a,b$ by the affine half-planes, including $a+b=4+2e$ and $4+4e$ as cuts, and uses [426 final boxes](quad-cross.log). Both test closed pieces, including endpoints at which the adjacent formula may be stronger.

The [optional search](quad_search.py) can be run with the additional dependencies of [the earlier search](star_search.py) by

~~~sh
OPENBLAS_NUM_THREADS=1 python -B quad_search.py 49 5 6 6 .38 trial .25 3 1.505 1.56 .002
~~~

Only the exact checks of the fixed file are used in the proof.
