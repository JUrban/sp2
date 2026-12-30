# A sharp mean touching degree on the contact sphere

[Plan](plan.md) · [Arithmetic](sphere.py) · [Output](sphere.log) · [Packing question](../response/README.md)

Let $S$ consist of $n>0$ points of norm two in $\mathbb R^{16}$
at mutual distances at least two. Let $k$ be their mean degree
in the graph joining pairs at distance two. This is the mean number
of common contacts along the $n$ edges out of the origin when $S$
is its full set of contacts. We use ordered pairs for sums over $S$.

**Theorem.** Suppose squared distances within $S$ avoid
$(6,8)$ and $(10,12)$. Then

$$
 n\le4320,\qquad
 k\le\frac1n\sum_{u\ne v\in S}\left(\frac{6-|u-v|^2}{2}\right)_+
 \ \le\ 280-\frac{7}{216}(4320-n).
$$

Equality $k=280$ holds exactly when $n=4320$. In that case $S$ is
antipodal and after normalization is a spherical 7-design. If instead
we merely know that every squared distance inside $S$ belongs to
$\{4,6,8,10,12,16\}$, the following two-sided estimate holds.

$$
\frac7{216}(4320-n)\ \le\ 280-k\ \le\ \frac5{72}(4320-n).
$$

There is no assumption of antipodality or of lattice membership. The
contact shell of Barnes–Wall attains $k=280$. The point of the estimate
is the control on the number of touching pairs, including for subsets.
Controlling the size under the two gaps also follows from standard
angular linear programming. This result is a necessary test for
[nonnegative local payments](../edge/barrier/contacts.md).

## Proof with a signed version

For $u,v\in S$ put $t=u\cdot v/4$ and $x=2-4t=(|u-v|^2-4)/2$.
Use the polynomials

$$
 B(x)=(1-x)(1-x/2)(1-x/3)(1-x/4)(1-x/6),\qquad
 J=-xB(x)/40,\quad P=-(1+15x/2)B(x).
$$

For the normalized zonal polynomials of the unit sphere in dimension
sixteen, $Z_0=1$, $Z_1=t$ and
$(j+14)Z_{j+1}=(2j+14)t Z_j-jZ_{j-1}$, the coefficient lists are

| Degree | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $J$ | $1/4320$ | $1/270$ | $17/1056$ | $25/297$ | $17/108$ | $68/165$ | $323/990$ |
| $P$ | 0 | $14/27$ | $27/11$ | $5930/297$ | $119/3$ | $3944/33$ | $3230/33$ |
| $P_j/J_j$ for $j>0$ | | 140 | $2592/17$ | $1186/5$ | 252 | 290 | 300 |

These identities follow by substitution. Let $U_F$ denote the sum of
$F$ on all pairs including the diagonal, divided by $n$. By harmonic
addition $U_{Z_j}\ge0$. Consequently

$$
 U_J\ge n/4320,\qquad
 140(U_J-n/4320)\le U_P\le300(U_J-n/4320).
$$

On the diagonal $J=1$, $P=280$. Since $140J-P=(1+4x)B(x)$ and
$300J-P=B(x)$, this gives the following identities of interest as
**inequalities without any gaps**, with sums over ordered distinct
pairs.

$$
\begin{aligned}
 \frac1n\sum_{u\ne v}xB(x) &\le 40(1-n/4320),\\
 \frac1n\sum_{u\ne v}(1+4x)B(x)&\le 280-140(1-n/4320),\\
 \frac1n\sum_{u\ne v}B(x)&\ge 280-300(1-n/4320).
\end{aligned}
$$

With the two gaps $B(x)\ge0$ on all occurring off-diagonal indices
$x\in[0,1]\cup[2,3]\cup[4,6]$. For $0\le x\le1$ we have
$(1+4x)B(x)\ge1-x$, since the logarithm of
$(1+4x)(1-x/2)(1-x/3)(1-x/4)(1-x/6)$ is concave and the endpoint
products are $1$ and $25/24$. This proves both upper bounds. On the
six-element distance set, $B(x)$ off diagonal is exactly the indicator
of a touching pair, which proves the two-sided claim.

If $n=4320$, equality in the first estimate forces $xB(x)=0$ off
the diagonal, so the two-sided estimate forces $k=280$. Also every
nonconstant zonal sum through degree six vanishes. Thus $S/2$ is a
6-design by the addition formula. For each fixed $u$, the polynomial
$t(t^2-1/4)(t^2-1/16)$ has mean zero and vanishes on all occurring
products except $\pm1$. The self term forces the antipode. Antipodality
gives the odd degree seven as well. Conversely $k=280$ forces $n=4320$
by the upper bounds.

Run `python -ISB sphere.py | diff -u sphere.log -`
with the Python standard library. The matrices in the interpolation
have distinct nodes and a triangular change of basis to monomials.
No numerical optimization enters the argument.
