# Fourier summation on centers and short edge sums

This is a proposed strengthening of the [unrestricted criterion](../universal/criterion.md). The argument below proves a sufficient condition. The search for coefficients is separate.

Normalize the minimum distance to one and put $r=|x-y|^2$. Use a periodic packing $P$, as justified in the unrestricted criterion, with number of points per volume $\lambda$, occupied fraction $\theta=\lambda\pi^8/(8!\,2^{16})$, and $N=65535$. Let $1<S<T<2$. Keep the notation for $x=(r-1)/(T-1)$, $w(x),D,L,g$ and the long-edge allowance $B$ of that criterion. Use the same nonnegative angular inequality with short distances $r<T$.

## Two periodic measures

Use unit masses at $2x_i$ for all $x_i\in P$. As a second measure put mass $q(r)$ at $x_i+x_j$ for each unordered edge $\{i,j\}$ with $r=|x_i-x_j|^2<S$. Here $q(r)=w((r-1)/(T-1))l(r)$ on $[1,T]$, with $l$ a nonnegative function vanishing on $[S,T]$. Extend $q$ by zero for larger arguments.

* Doubling the centers makes their separation at least two.
* For a center and an edge, if the center is an endpoint, the squared separation is $r$. Otherwise it is $2(a+b)-r\ge4-S$, where $a,b$ are the two other squared lengths.
* For distinct edges sharing an endpoint the squared distance between sums equals the opposite squared length.
* For disjoint edges with parameters $r,s$ the squared distance between sums is at least $4-r-s\ge4-2S$. In fact adding $r+s$ gives the sum of the four squared cross distances. Thus in particular if $S\le3/2$ the two measures together are supported on a packing of the original separation.

Let $\nu$ be the total mass of the second measure per original center, divided by $N$. Equivalently $\nu=(2N)^{-1}\operatorname{av}_i\sum_{j\ne i}q(|x_i-x_j|^2)$. No restriction on $\nu$ is needed.

## Matrix Fourier bound

Use three radial functions $f_0,f_1,f_2$ with Fourier transforms forming a positive semidefinite matrix
\[
  \begin{pmatrix}\widehat f_0&\widehat f_1\\\widehat f_1&\widehat f_2\end{pmatrix}
\]
everywhere. Use the normalized Laguerre pairs $P_i,Q_i$ of the unrestricted criterion. Take $\sigma_0=4$, $\sigma_2>0$, $2/\sigma_1=1/\sigma_0+1/\sigma_2$, and define
\[
 f_i[s]=N^{-i}(\sigma_i/4)^8 e^{-\sigma_i s/2}P_i(\sigma_i s),\qquad
 H_i(s)=N f_i[s].
\]
The bracket denotes the squared length. The Fourier condition reduces to
\[
 Q_0(v), Q_2(4v/\sigma_2)\ge0,\quad
 Q_0(v)Q_2(4v/\sigma_2)\ge Q_1(4v/\sigma_1)^2
 \qquad(v\ge0),
\]
since the Gaussian factors cancel. Put $A_i=Q_i(0)$.

Apply periodic summation to the two measures, including both orders, and divide by the number of original centers in a fundamental domain of the original periods. On the spatial side use $H_i$. The nonzero dual frequencies are nonnegative by the matrix condition applied to the two structure factors. At zero the volume is $2^{16}$ times the original volume. The lower bound on the sum is therefore
\[
 N\frac{8!}{256}\theta\left(A_0+2\nu A_1+\nu^2 A_2\right).
\]
Fix a target $\theta_0>0$ and suppose $\theta\ge\theta_0$. Write $\eta=8!\theta_0/256$. Since the quadratic is nonnegative, the displayed expression is at least
\[
 N\eta(A_0-\delta^2 A_2)+2N\nu\,\eta(A_1+\delta A_2)
\]
for any $\delta$, by $A_2\ge0$.

## Sufficient signs

Require $H_0(4r)\le0$ for $r\ge T$, $H_1(d)\le0$ for $d\ge4-S$ and $H_2(d)\le0$ for $d\ge4-2S$. Add the angular inequality to the spatial sum. Pay the single-neighbor terms by
\[
 H_0(4r)+D(x)+2q(r)H_1(r)+q(r)^2 H_2(0)/2
 \ \le\ q(r)\eta(A_1+\delta A_2) \qquad (1\le r\le T).
\]
The $H_1$ term covers the two endpoints and the two orders on each edge. The $H_2$ term is the diagonal for the second measure.

For short adjacent sides $r,s$ and opposite squared length $a$ set $x=(r-1)/(T-1)$, $y=(s-1)/(T-1)$, $t=(r+s-a)/(2\sqrt{rs})$. Define
\[
 J(r,s,a)=L(x,y,t)+2l(r)l(s)H_2(a),\qquad
 M(r,s,a)=2q(a)H_1(2(r+s)-a).
\]
$J$ includes the ordered pairs of edges sharing the center vertex. $M$ counts the two orders of the center with the opposite edge. All $M$ terms are nonpositive. Choose $C(r,s)\ge0$ with $w(x)w(y)C(r,s)\le1$. Require
\[
 \sum_{\rm cyc} w(x)w(y)[J(r,s,a)+C(r,s)M(r,s,a)]\le0
 \qquad (1\le r,s,a\le T),
\]
and, for $1\le r,s\le T$, $T\le a\le(\sqrt r+\sqrt s)^2$, require
\[
 J(r,s,a)+C(r,s)[M(r,a,s)+M(s,a,r)]+2B(r,s,a)H_0(4a)\le0 .
\]
In each cyclic summand $x,y$ are recalculated. Each discarded part of an $M$ is nonpositive. Each triangle with exactly two short sides occurs just once in the last test. All disjoint-edge contributions and the remaining center-edge terms are nonpositive. The use of $H_0$ for a long opposite edge is valid by the bound on the total allowance proved in the unrestricted criterion.

Consequently
\[
 \eta(A_0-\delta^2 A_2)\le P_0(0)+g/(2N).
\]
A strict inequality in the reverse direction proves $\theta<\theta_0$ for periodic packings, with a uniform gap if $A_0-\delta^2 A_2>0$. Indeed in this case $A_0+2\nu A_1+\nu^2A_2$ is bounded below by a positive constant provided $A_0 A_2>A_1^2$ or $A_2=0$. One may instead take the limit along a sequence converging to $\theta_0$ from below, since the finite separation bounds $\nu$ uniformly for bounded $q$. Thus for bounded $q$ the strict upper bound passes to the supremum.
## Retaining the whole cross contribution at shorter distances

One can relax the requirement on $H_1$. For $0<c\le1$ take
\[
  C(r,s)=1/\max(c,w(x)w(y)),\quad h=1,
\]
and require $H_1(d)\le0$ only for $d\ge4+2(1-c)(T-1)-S$. Indeed if $w(x)w(y)<c$, then $x+y>1-c$. Hence $2(r+s)-a$ is above the stated threshold whenever $q(a)>0$. If one or both adjacent lengths are long this also holds. In the remaining region $w(x)w(y)C(r,s)=1$, so there is no loss. The long-side rule is unchanged.

## Search implementation

[The optimizer](search/middle.py) sets $l(r)=((S-r)/(S-1))_+^m$ and uses the product of truncated geometric series for $C$. [A variant](search/clipped.py) uses the reciprocal above. They enforce the two by two Fourier condition on a grid with a second-order cone and search for the smallest eigenvalue of row-normalized test matrices. The Fourier tests at infinity, sign tests on continuous regions and rounded matrix tests would need separate verification. The two numbers in the numerical output to distinguish are the target fraction (an input used in the constraints) and the objective. To have a candidate at that target the objective must be strictly smaller than the target.

From the search folder use the dependencies of [the universal search](../universal/README.md).

~~~sh
export PYTHONPATH="$(cd ../.. && pwd):$(cd ../../universal/search && pwd)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in global price
do
    t=$s
    if test "$s" = price; then t=pricescan; fi
    g++ -O3 -march=native -ffast-math -fPIC -shared "../../universal/search/$s.cc" -o "../../universal/search/$t.so"
done
for s in middle clipped
do
    g++ -O3 -march=native -ffast-math -fPIC -shared "$s.cc" -o "$s.so"
done
export INIT=../../universal/search/fit EPS=.009 DENSE=38
TARGET=.0224775 IT=8 python -Bu middle.py 1.12 12 39 39 example
TARGET=.022475 CLIP=.135 python -Bu clipped.py 1.12 12 39 39 trial
~~~
