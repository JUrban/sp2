# Finite comparison by three radial functions

**Search notes.** The [finished draft](replace.pdf) gives the result also for nonlattice references. Take three radial functions $f,g,h$ of the squared distance with the matrix kernel
$$
\begin{pmatrix} f& g\\g& h\end{pmatrix}
$$
positive definite. For insertions $E$ and deletions $D$ as in the [plan](plan.md), write $n=|E|$ and $m=|D|$. Require
$$
 f(s)\le a,\quad g(s)\ge -b\quad(s\ge4), \qquad h(2k)\le c\quad(k=2,3,\ldots).
$$
Suppose also that $g(s)\ge p(4-s)\ge0$ for $0\le s<4$ and
$$
 \sum_{d\in B,\ |x-d|<2}p(4-|x-d|^2)\ \ge L\qquad (x\notin B).
$$
Only Barnes–Wall itself is used in this single-site estimate. Then
$$
 n (L-mb)_+^2\le m(f(0)+(n-1)a)(h(0)+(m-1)c)
$$
by Cauchy–Schwarz. This is most useful on smaller changes. The test allows a **positive** value of $g(4)$ and independent positive errors $a,b,c$. A single test of this form with fixed positive errors will not work for arbitrarily large changes.

## Geometry

Use the embedding $B\subset D_{16}^+$ of index sixteen. Each point $x$ has an ambient neighbor $y$ with $t=|x-y|\le\sqrt2$. Take the nearest. If $y$ is occupied use its 4320 contacts and its own weight. Otherwise use the 32 occupied neighbors of squared distance two from $y$, and the 3840 at squared distance four. The first list is an orthogonal frame and its negative. In that frame the second list has eight coordinates $\pm1/\sqrt2$ on the affine hyperplanes of four-space over the binary field, with fixed sign parity. All three lists have simple directional moments through degree six. Each individual projection on $(x-y)/t$ of a point in the list of squared length $s$ is at most $s/(2t)$ by nearest choice of $y$.

On each of a finite list of intervals for $t$, use polynomials of degree at most six in the projections as lower bounds, taking care to assign no conflict weight at squared distance four. Test by the moments. At $t=0$ a vacant $y$ has 32 contributions of $p(2)$. The occupied case $t=0$ is excluded.

## Search

Try positive matrix combinations of spherical averages $\Omega_{16}(\lambda\sqrt s)$ with rational frequencies $\lambda$. Sample the three outer inequalities and impose two estimates suggested by the one-variable moment problems, $28 g(2)\ge1$ and $g(0)+840 g(4)\ge1$. The numerical value of $(f(0)+h(0)+5000(a+2b+c))/2$ near 0.965 suggests there is room at 5000 deletions. The moment problems over all $0<t\le\sqrt2$ and the continuum inequalities on $s$ need separate exact verification.
