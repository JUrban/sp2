# An 8319 bound on the full weighted contact count

For any packing in dimension sixteen with separation at least two, fix a center and consider every other site at squared distance $s\le6$. Write $x=(s-4)/2$. The following three weights each have sum strictly below 8319.
$$
  (G_c(\sqrt s))_+\quad (c\ge C=24576/5),
 \qquad
  \frac{8319}{8319-150x}\, W_{1/20,17/50}(x),
 \qquad
 W_{1/30,1/3}(x)
$$
where
$$
 W_{a,b}(x)=\frac{(1-x)(1-x/2)(1-x^2/3)}
    {(1+x/2)^5(1+ax+bx^2)}.
$$
In fact the first weight times $8319/(8319-150x)$ is also covered. This is a one-center result for all radii in the first annulus. A bound for the density would still require paying for the other bands.

## The angular proof

Take the thirteen symmetric matrices $M_\ell$ of order four in [blocks.txt](blocks.txt), one row of the file per matrix with the upper triangle in row order, divided by the common denominator on the first line. Let $V$ be the vector of the four normalized Bernstein polynomials of degree three. For variable $x,y,z$ put $q=(1+x/2)(1+y/2)$ and define
$$
 F(x,y,z)=1+\sum_{\ell=1}^{13}
 V(x)^\top M_\ell V(y)\ q^{\ell/2}P_\ell(z/\sqrt q).
$$
Here $P_\ell$ is the normalized Gegenbauer polynomial with parameter seven, $P_\ell(1)=1$. Choose $x_i$ from the squared radius of each neighbor $u_i$ as above. Put $z_{ij}=u_i\cdot u_j/4$. The matrix $F(x_i,x_j,z_{ij})-1$ is positive semidefinite by the addition formula and tensoring the Gram matrices, including the individual radial factors.

The [exact check](check.py) proves all leading principal minors of the $M_\ell$ are positive and proves
$$
 W_{1/20,17/50}(x) F(x,x,1+x/2)<8319-150x,
 \qquad
 F\left(x,y,(1-v)\frac{2+x+y}{4}-v\frac{4+x+y}{4}\right)<0
$$
for $x,y,v\in[0,1]$. The first is multiplied through by the positive denominator. For distinct points the value $z_{ij}$ is bounded above by separation and below by the arithmetic-geometric mean inequality. This gives exactly the interval tested in the second condition, possibly enlarged. Hence for weights $w_i$ given by the second weight in the statement, if their sum is positive,
$$
  \left(\sum_i w_i\right)^2
 \le \sum_{i,j}w_i w_j F(x_i,x_j,z_{ij})
 \le \sum_i w_i^2 F(x_i,x_i,1+x_i/2)
 <8319 \sum_i w_i .
$$
The sum-zero case is immediate. The third weight is smaller or equal, since
$$
 1+x/30+x^2/3-(1-150x/8319)(1+x/20+17x^2/50)
  =x(227/166380-1199x/207975+17x^2/2773)
$$
with strictly negative discriminant of the quadratic.

## Bounding the modular kernel

Use the notation of [the full annulus paper](../full/soft.pdf), Section 4. In particular $D(y)=j(y/(2\pi))e^{-2y}/2$ with $j$ increasing and $D(y)\le1+50e^{-y}$ for $y\ge4\pi$. For $0<x\le1$,
$$
 (G_c(\sqrt{4+2x}))_+\le G_C(\sqrt{4+2x})
 =\frac{\sin(\pi x)}{\pi x}\left(1-x\int_0^\infty(1-D(y))e^{-xy}\,dy\right).
$$
The Euler product gives $\sin(\pi x)/(\pi x)\le(1-x^2)(1-x^2/4)(1-x^2/3)$. Indeed the product starting at index three is convex as a function of $x^2$ by differentiating every finite product twice. Its endpoint values are one and $2/3$ by telescoping. Thus to bound the first weight by $W_{1/20,17/50}(x)$ it suffices to show
$$
 \int_0^\infty(1-D(y))e^{-xy}\,dy \ge
 \frac{P(x)-1}{xP(x)},
 \qquad P(x)=(1+x)(1+x/2)^6(1+x/20+17x^2/50).
$$
At zero the weight is one.

[The integral check](laplace.py) runs on two meshes $[0,4\pi]$ with steps $2\pi/n$. On each interval $[a,b]$ take
$$
 L=1-j(\max(1/16,b/(2\pi))) e^{-2a}/2.
$$
This bounds $1-D$ below. If $L\ge0$, add
$$
 (b-a)L e^{-b}\sum_{k=0}^{33}\frac{b^k(1-x)^k}{k!}.
$$
If the nonnegative sign test fails, the program checks $a>8$ and adds $(b-a)L/(1+x)^8$ instead. Indeed $e^{-ax}\le(1+x)^{-8}$ there. Add $-50e^{-4\pi}/(1+x)^8$ for the tail. The coefficients in the positive sum are rounded down in units of $10^{-14}$ and the total subtraction rounded up. After clearing the positive denominators and canceling $x$ on the right, the difference has strictly positive Bernstein coefficients. The two versions use the theta identities and tail estimate in the [shared contact paper](../../../defect/interpolate/full/even/quad/reverse/pay/shared.pdf).

## Angular verification details

The first computation works in rational polynomials with the recurrence
$$
 T_0=1,\quad T_1=z,\qquad
 (\ell+14)T_{\ell+1}=(2\ell+14)zT_\ell-\ell q T_{\ell-1}.
$$
It converts to tensor Bernstein coefficients, rounds them up in units of $2^{-26}$ and checks for strict negativity by bisections. At each bisection take the levels of the midpoint de Casteljau triangle, rounding each average up. A signed 64-bit entry starts below $2^{60}$ in absolute value, and this bound is preserved. The sum or difference of two entries and the adjustment of one unit fit. Axis selection and debugging coordinates have no bearing on whether any box passes.
[The independent check](other.py) evaluates the polynomials exactly on equally spaced grids, with degree 23 on the diagonal and individual degrees $(16,16,13)$ for the distinct term. The degrees follow immediately from the displayed formulas. The zonal evaluations use
$$
 q^{k/2}P_k(z/\sqrt q)
  =\binom{k+13}k^{-1}\sum_{r=0}^{\lfloor k/2\rfloor}
     \binom{k+6-r}6\binom{k-r}r(-q)^r(2z)^{k-2r}.
$$
For interpolation in degree $n$, replace the variable by $s/(1+s)$ and multiply the polynomial by $(1+s)^n$. The Lagrange basis function at node $k/n$ becomes
$$\prod_{0\le j\le n,\ j\ne k}\frac{(n-j)s-j}{k-j}.$$
Its coefficient of $s^i$ divided by $\binom ni$ is the $i$th Bernstein ordinate. The independent computation rounds up in units of $2^{-18}$ and $2^{-24}$ respectively. Bisection in degree $d$ uses integer matrices with row sums $2^d$, followed by division rounding up once per step. The largest initial absolute value times $2^d$ (using the largest individual degree) is checked to be below $2^{62}$. Absolute values never increase in bisection. This also suffices for the second-difference heuristic, as the degrees are at least two.

## How much slack at this level?

**No test of this form, in any degree, can give a bound as low as 8313.78083.** Restrict to $x=y=0$ and write $F(t)=1+\sum_{j\ge1}a_jP_j(t)$ with each $a_j\ge0$. Both weights and the modular contact value are one. Suppose $F$ is nonpositive on $[-1,1/2]$. It suffices to find nonnegative masses $b_i$ at points $t_i$ of this interval with
$$
 1+\sum b_i>8313.78083,\qquad
 1+\sum b_i P_j(t_i)\ge0 \quad (j\ge1).
$$
Indeed $F(1)\ge F(1)+\sum b_i F(t_i)\ge1+\sum b_i$. The same argument applies to convergent infinite sums since $|P_j|\le1$.

[Eleven masses](scale.py) from a rational linear system suffice. The support includes $1/2$ and ten points near five other angles. Impose equality at degrees 1 through 9 and 12 and 13, then check every degree below 24 directly. For $j\ge24$ let $U$ be the first coordinate of a uniform unit vector in dimension fifteen. We use
$$
 P_j(t)=\mathbb E(t+i\sqrt{1-t^2}\,U)^j,\qquad
 |P_j(t)|\le \mathbb E(t^2+(1-t^2)U^2)^{12}.
$$
Indeed $(x_1+i x_2)^j$ is harmonic, and averaging over the stabilizer of the first axis yields the normalized zonal harmonic. For the last expectation use $\mathbb E U^{2r}=(1/2)_r/(15/2)_r$ with rising factorials, by the beta integral. The sum of the majorants times the masses is less than $4/5$. This comparison concerns the strength of the pair inequality. It gives no lower bound for any realizable star.
