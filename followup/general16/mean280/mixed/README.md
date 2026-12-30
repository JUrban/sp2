# A signed upper bound on the weighted mean of shared neighbors

[Contact sphere](../sphere.md) · [Density transfer](../../response/README.md) · [First variations](../../angular/soft/incidence/score/link/README.md)

The mean here uses the exact weights of the density transfer. The
calculation treats varying radii and averages over the packing. A
bound at each center separately is [false](../../response/star.log).

## The estimate

Take any finite packing of unit balls in dimension sixteen. Count
ordered pairs and ordered triples of distinct centers. For
$d_{ij}=|i-j|^2=4+2x$ set
$$
 \ell_{ij}=(1-x)_+,\qquad p_{ij}=\ell_{ij}^4,\qquad
 q_{ij}=\ell_{ij}(1-1.06x+0.64x^2-0.36x^3).
$$
All three weights are zero on the diagonal. Set
$$
 H_i=\sum_j p_{ij},\qquad Q_{ij}=\sum_k q_{ik}q_{jk},\qquad
 m_r(i,j)=\sum_k(\ell_{ik}\ell_{jk})^r.
$$
Write $E=\sum_{i,j}p_{ij}(Q_{ij}-280)$. Define a signed price in
terms of $z=(d-4)/2$ by
$$
 P(d)=-(1+23z/4)(1-z)(1-z/2)(1-z/3)(1-z/4)(1-z/6)^2 .
$$
For $d\ge6$ use $r(d)=4$ when $P(d)>0$ and $r(d)=6$ otherwise.

**Theorem.** Without any distance gaps,
$$
 E+\sum_{i\ne j} x_{ij}p_{ij}
 \left(\frac14+\frac{H_i-p_{ij}}{1500}\right)
 \le \sum_{d_{ij}\ge6} P(d_{ij})m_{r(d_{ij})}(i,j).
 \tag{1}
$$
This holds per period for periodic packings, counting all images.
It holds with error $O(R^{15})$ with the first index restricted to
a ball of radius $R\ge1$ in any packing. All interactions have
bounded range and the number per site is bounded by separation.

In particular, if for each center the squared distances **among its
neighbors of squared radius less than six** avoid $(6,8)$ and
$(10,12)$, then $E\le0$ with the respective boundary convention.
Only pairs in these intervals with a shared near neighbor can contribute
positively. The conclusion $E\le0$ also follows under the weaker
signed comparison of the right side with the second term on the left.

* By the [density transfer](../../response/response.pdf) either sufficient
  condition gives density less than $1.011949$ times Barnes–Wall, with
  all other distances unrestricted.
* With the extra distance rule $[4,10]\cup[12,14]\cup[16,18]\cup\cdots$
  the conclusion is the **sharp bound** by the
  [motion theorem](../../angular/soft/incidence/score/link/motion.pdf).
* In a finite or periodic packing satisfying the two local gaps,
  equality $E=0$ requires every pair below squared length six to be
  a contact. Then every nonempty contact star must have exactly
  4320 points by the [sphere inequality](../sphere.md). Conversely
  these conditions give equality. For a finite packing a nonempty
  contact graph is impossible in equality, by taking a generic
  extreme vertex among its nonisolated sites and using antipodality.

We have no proof of $E\le0$ for arbitrary packings. The negative
terms in (1) do not by themselves guarantee this even on dilations.

## A positive kernel with two radial arguments

Use the normalized Gegenbauer lifts in dimension sixteen
$$
 U_0=1,\quad U_1=1+(x+y)/4-d/8,\quad
 (j+14)U_{j+1}=(2j+14)U_1U_j-j(1+x/2)(1+y/2)U_{j-1}.
$$
For two vectors of squared lengths $4+2x,4+2y$ with squared chord
$d$, these are the unit-sphere kernels times the product of the
two scaled radii (length divided by two) to power $j$. For
$v_i(x)=\binom3i x^i(1-x)^{3-i}$, $0\le i\le3$, use
$$
 F(x,y,d)=\sum_{j=1}^7 c_j v(x)^tG_j v(y)U_j,\qquad
 c=\left(\frac{232}{891},\frac{27}{11},\frac{1105}{81},
 \frac{119}{3},\frac{1139}{13},\frac{3230}{33},
 \frac{148580}{3861}\right).
$$
The seven [matrices](data.json) are given by their upper triangles
in row order, scaled by $10^{11}$. Each is positive definite with
entry one at $(0,0)$. Substitution gives $F(0,0,d)=P(d)$.
Write $g(x)=(1+x/2)^3$, $w(x)=(1-x)^2/g(x)$ for $0\le x\le1$,
and use $w=0$ on longer legs. By harmonic addition and the Schur
product theorem the sum of $w(x)w(y)F(x,y,d)$ over ordered pairs
of neighbors of a fixed center through squared length six,
**including** coincident neighbors, is nonnegative.

The rational checks establish the following three comparisons.
Use $0\le x,y\le1$, $\epsilon=1/1000$, and abbreviate $w(x)$ by
$w_x$ and similarly for $p,q,g$.

1. $F(x,x,0)\le(280-x/4)g_x^2$.
2. On $6\le d\le 16+4x+4y$,
$$
 F(x,y,d)+\epsilon(x+y)
 \le g_xg_y((1-x)(1-y))^{r(d)-2} P(d).
$$
3. For $0\le x\le y\le z\le1$,
$$
 \sum_{\rm cyc}\big[w_xw_y F(x,y,4+2z)+p_zq_xq_y\big]
 \le -\epsilon w_xw_y [x+y+z(1-z)].
$$

Sum the kernel over stars. Comparison 1 bounds the diagonal.
If exactly two sides of a triangle have squared length below six,
use comparison 2 at their corner, since $d\le2(4+2x)+2(4+2y)$.
Other triangles with a longer side contribute zero. For triangles
with all sides short, use comparison 3 twice, once in each
orientation. This is where grouping the three corners matters.

To see the stated remainder, observe that $p_x\le w_x$ since
$(1-x)^2g_x$ decreases on $[0,1]$. Also for $y\le z$,
$$
 z p_z\le [y+z(1-z)]p_y
$$
by bounding $((1-z)/(1-y))^4$ by $(1-z)/(1-y)$ for $y<1$.
Use this once with $y$ and once with $x$ to get
$\sum_{\rm cyc}p_xp_y(x+y)\le3w_xw_y[x+y+z(1-z)]$.
Consequently in both comparisons we can retain at least
$\epsilon p_xp_y(x+y)/3$ per ordered corner on average.
Its total is $\sum_{i\ne j} x_{ij}p_{ij}(H_i-p_{ij})/1500$.
This proves (1).

## Exact verification

[Direct polynomial check](direct.py) · [Log](direct.log) ·
[Separate interpolation check](interpolate.py) · [Log](interpolate.log)

The direct check borrows the recurrence and interval code from
[response](../../response/verify.py). It uses python-flint and NumPy.
The interpolation check uses only the Python standard library and
[these routines](../../response/audit.py). It pivots on the matrices
and uses the binomial formula for Gegenbauer polynomials.

For the cyclic test use $x=1-t,\ y=1-ts,\ z=1-tsu$ on the unit
cube. Multiply by $g_xg_yg_z$ and cancel $t^4s^2$. The three kernel
factors become $g_z,s^2u^2g_x,u^2g_y$. With $q_x=(1-x)V_x$ the
remaining triangle weight is
$$
 t^2u\,g_xg_yg_z(V_y V_z+s^3V_x V_z+s^3u^3V_xV_y).
$$
The polynomial extends through the canceled faces by continuity.
Degrees in $t,s,u$ are bounded by $17,15,12$, respectively.
The largest $t$ degree in the kernel part is $3+6+7=16$, and
in the weight it is $2+9+6=17$. For $s$ only the last two arguments
vary. In the weight this gives at most $3+6+6$, and in the kernel
at most $2+6+7$ when both legs vary. For $u$ only the last argument
varies, giving at most $2+3+7$ in the kernel and $4+3+3$ in the
weight. The interpolation check takes the original cyclic sum, using
zero forward differences to recover the canceled faces. In comparison
2 use a unit coordinate between consecutive endpoints $6,8,10,12$
and $16+4x+4y$. The degree bounds are $(10,10,7)$ on the first
three boxes and $(14,14,7)$ on the last. The diagonal has degree
at most 13, since $U_j(x,x,0)=(1+x/2)^j$.

~~~sh
set -eo pipefail
python -IB direct.py | diff -u direct.log -
python -ISB interpolate.py | diff -u interpolate.log -
~~~

The [optional search](search.py) uses CVXPY and Clarabel. Between
sampled solves it refines the grid by locating violations off grid.
Some solves report low accuracy. Only the rational checks above
are used in the proof. I reproduced the data with
$\texttt{python -IB search.py /tmp/new.json}$ and compared byte for
byte with the committed table.
