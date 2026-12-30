# Projected triples with radial weights

[Previous common-neighbor inequalities](../README.md) · [Polynomial computation](polar.py) · [Integer cover](box.cpp)

## Claim

In any unit ball packing in dimension sixteen, fix any two distinct sites $p,q$. For each other site $r$ define
$$
 v_r=\frac{|p-r|^2+|q-r|^2-8}{2}.
$$
The two estimates are
$$
 \sum_r (1-5v_r/2)_+^2<570,\qquad
 \sum_r (1-5v_r/3)_+^2<573.
$$
The first uses $H=2/5$ with [data](x570.txt) and [verification](x570.log). The second uses $H=3/5$ with [data](x573.txt) and [verification](x573.log). It improves the [previous 576 bound](../README.md) at the same width. Neither uses a global density theorem.

## Two inequalities of three variables each

Let $y_i$ be unit vectors in $\mathbb R^n$ labeled by $x_i\in[0,1]$ with weights $w_i=w(x_i)$ in $[0,1]$. Suppose $w$ is continuous with $w(1)=0$ and $t_{ij}=y_i\cdot y_j$ for distinct indices satisfies $t_{ij}\le m(x_i,x_j)$, for an upper bound nondecreasing in both labels with $m(1,1)<1$. To prove $\sum w_i<N$ it suffices to exclude equality on finite configurations. One can increase all labels continuously to one. In applications to packings the sum here is over a finite neighborhood.

Let $P_k^{(n)}$ be the normalized zonal polynomial, $P_k^{(n)}(1)=1$. Write
$$
 A(t;u,v)=\sum_{k=0}^d U_k(u)^t F_k U_k(v)
 [(1-u^2)(1-v^2)]^{k/2}
 P_k^{(n-1)}\left(\frac{t-uv}{\sqrt{(1-u^2)(1-v^2)}}\right)
$$
using polynomial continuation of the last two factors. Here $F_k$ is positive semidefinite and $U_k$ is a vector function of one variable. At pole $y_i$ the matrix with entries $A(t_{jk};t_{ij},t_{ik})$ over $j,k\ne i$ is positive semidefinite, by orthogonal projection off $y_i$ and the addition theorem. At a degenerate projection each degree above zero extends by zero. This uses the [Bachoc–Vallentin three-point construction](https://arxiv.org/abs/math/0608426). Denote its diagonal by $D(u)=A(1;u,u)$.

First find an envelope $\Phi$ satisfying
$$
 \sum_{\rm cyc} A(t;u,v) <\Phi(t)+\Phi(u)+\Phi(v)
$$
for $t,u,v\in[-1,m(1,1)]$ with $1+2tuv-t^2-u^2-v^2\ge0$. This test has no radial variables.

For the second test take the positive semidefinite kernel
$$
 B(x,y,t)=\sum_{k=0}^l V(x)^t B_k V(y) P_k^{(n)}(t),\qquad B_k\succeq 0,
$$
and let $D_B(x)=B(x,x,1)$. Write $a=w(x)$ and $b=w(y)$. Require for all $x,y\in[0,1]$ and $-1\le t\le m(x,y)$ that
$$
 (N-a-b)\Phi(t)+\tfrac12(a+b)D(t)+B(x,y,t)+
 \tfrac12\left(\frac{a D_B(x)}{N-a}+\frac{b D_B(y)}{N-b}\right)<0.
$$

Indeed if the total were $N>2$, sum the first inequality over ordered triples of distinct sites with product weights. The missing diagonal terms at each pole are $w_i w_j^2 D(t_{ij})$. Thus the first two terms of the second test have nonnegative sum over ordered distinct pairs with weights $w_iw_j$. The last two terms also have nonnegative sum, since the total other weight at $i$ is $N-w_i$. This contradicts strict negativity.

## Inputs

Take $n=15$, $c=1/3$, $w(x)=(1-x)^2$ and $m(x,y)=c+s/9+s^2/36$ where $s=H(x+y)$. For labels $x_i=v_i/H$ with $v_i<H$ take the directions from the [bisecting hyperplane argument](../README.md). If there is at most one contributor the claim holds at once. Otherwise the projection gives product at most
$$
 \frac{1+s/2+s^2/8}{3\sqrt{(1+Hx/3)(1+Hy/3)}}\le m(x,y).
$$
Replace the denominator under the radical by $1+s/3$. The difference of squared sides after clearing this smaller denominator is
$s^5/432+17s^4/1728+5s^3/216\ge0$.

The data header after the tag gives $N,d,l,p,f$, the clipping flag, numerator and denominator of $H$, exponent 2 and a common denominator for all subsequent entries. Put $R=m(1,1)$, $h=R-c$. The next row gives coefficients of $\Phi$ in the basis
$$
 \left(T_j((3\min(t,c)+1)/2)\right)_{0\le j\le f},
 \qquad ((t-c)_+/h)^j,\quad 1\le j\le4 ,
$$
where $T_j$ is the Chebyshev polynomial of the first kind. For flag zero use
$U_k(t)=(T_j((2t+1-R)/(1+R)))_{0\le j\le d-k}$. For flag one replace $R$ by $c$ and $t$ by $\min(t,c)$ here. Take $V$ to be the Bernstein basis of degree $p$ on $[0,1]$. The remaining rows encode $F_0,\ldots,F_d,B_0,\ldots,B_l$ in upper triangular order by rows. Check all leading minors strictly positive.

## Checking the inequalities

Run in this directory with NumPy, python-flint and a C++20 compiler supporting signed 128-bit arithmetic.

~~~sh
set -eo pipefail
bash run.sh x570.txt | diff -u x570.log -
bash run.sh x573.txt | diff -u x573.log -
~~~

The [expansion](polar.py) uses the Gegenbauer recurrence and exact rational polynomial arithmetic. In the first four boxes take zero through three arguments on $[c,R]$, the remaining arguments on $[-1,c]$. This suffices by symmetry. Include the Gram determinant as an auxiliary polynomial. For the last two boxes take $t$ from $-1$ to $c$ or from $c$ to $m(x,y)$ by affine interpolation. Clear the positive denominator $(N-a)(N-b)$. All boxes are now parametrized by unit cubes.

For Bernstein degree $n$ the ordinate at $i$ of the monomial of degree $j$ is $\binom ij/\binom nj$. Convert along the three axes and round each coefficient upwards to a dyadic number. The [cover](box.cpp) uses midpoint de Casteljau subdivision with upward rounding at each average. On a box it suffices that all upper ordinates of the desired polynomial are negative. In an angular box one may first add any nonnegative multiple of the corresponding Gram ordinates. This works even if the whole box is outside the Gram domain. The code tries a multiplier in the integer units of the two arrays and uses exact cross multiplication. A failed trial just causes subdivision or an inconclusive result.

The initial integer magnitudes are at most $2^{60}$, so averages with a rounding offset and differences fit signed 64 bits. All descendants obey the same bound. The multiplier numerator is at most $2^{60}+1$ and denominator at most $2^{60}$, so the comparisons fit signed 128 bits. The printed floating-point intervals on a failure are diagnostic only.
## Independent check

Run `bash compare.sh | diff -u compare.log -` with gmpy2, NumPy and python-flint and `set -o pipefail`. The [sample computation](samples.py) reads the fractions anew and uses successive Schur complements for the matrix tests. It computes the angular polynomials by the explicit coefficient formula and the Chebyshev polynomials by binomial expansion. It interpolates on rational grids by clearing common denominators and applying an integer Lagrange transform in each coordinate. Degrees are at most 15 on the lower angular interval and 8 on the upper interval. For the pair test, the lower box has degrees at most $(6,6,16)$ and the upper box $(36,36,16)$, using that $D$ has degree at most 16 and the last chart is quadratic in the radial variables. The [comparison](compare.log) matches all 81,912 rounded values across the two data sets, including the elevated Gram ordinates.

The [second cover](second.py) cycles axes and checks the interval for a feasible multiplier by integer products. In particular every ordinate with nonnegative first value must have negative Gram ordinate. For each such index $i$ and each $j$ with $G_j>0$ the condition is $A_i/(-G_i)<-A_j/G_j$. These strict inequalities give a common multiplier by finiteness. Where no $G_j>0$ exists, a sufficiently large multiplier suffices. All products use Python integers. Only the averaging step uses fixed-width integers with the same $2^{60}$ size bound.

The [mean application](../../mean/README.md) uses the second inequality to reduce 8049 to 8031.
