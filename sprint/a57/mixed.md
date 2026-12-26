# Effective exponents by mixing stabilizer weights

For every integer $n\ge n_0$ all equal-ball packings satisfy
$\Delta_n<e^{-.05} 2^{-rn}$ for each row below. These estimates
improve the thresholds of the [single-type argument](README.md).

| $r$ | $n_0$ | $p$ |
|---|---:|---:|
| .60439 | 239,000,000 | 6 |
| .6044 | 20,000,000,000 | 9 |
| .6044005 | 866,000,000,000 | 9 |
| .60440054 | 32,340,000,000,000 | 9 |

The finite input is the [matrix graph inequality](matrix.md).
The added stabilizer weights fill a tilted box with one less free
coordinate than the total number of stabilizer rows. Variation in
the first stabilizer row cancels the leading variation from all
other rows. A positive definite kernel allows the different
stabilizer types to cooperate in the constant coefficient. The
resulting gain at $n=20$ billion before error terms exceeds 38
in natural log units.

## 1. Choice of stabilizers and kernel

Keep the notation and ambient sampling of the [single-type
proof](README.md), including the triangular errors $\eta_i$.
Below $Y$ denotes the matrix in [the graph proof](matrix.md),
$Y_j=\mu_j/m$ a dimension ratio coordinate. Define
$$
 P_{ij}=\frac12\left(-\frac1{a_i-b_j}+\frac1{1+a_i+b_j}\right),
 \qquad G_j=2\sum_i F_i P_{ij},\qquad c_j=G_j/G_1 .
$$
Thus $G_j=\partial_{b_j}\sum_i F_i$. The checker verifies $G_1<0$
and $c_j>0$. We use new $c_j$ here, with the overlap losses of
the earlier proof denoted by $e_i+\theta_i^2/2$ below.

For $2\le j<p$, take $k_j$ independently over the integers in
$[-M_j,M_j]$ and set $\mu_j$ equal to the nearest integer to
$mb_j-f_j$ plus $k_j$. Write $\delta_j=\mu_j+f_j-mb_j$.
Choose $\mu_1$ by rounding $mb_1-f_1-\sum_{j\ge2} c_j\delta_j$
to the nearest integer. Thus $\zeta=\sum_j c_j\delta_j$ has
magnitude at most $1/2$. Put
$$
 N_j=M_j+1/2\ (j\ge2),\qquad N_1=1/2+\sum_{j\ge2}c_jN_j .
$$
Then $|\delta_j|\le N_j$. The script checks the interlacing
and first-row conditions for the whole ambient box and all these
stabilizers.

Choose $R_1>1/2$, $R_j>M_j$ for $j\ge2$. Attach to each stabilizer
a point $z_\mu=(\zeta/R_1,k_2/R_2,\ldots,k_{p-1}/R_{p-1})$. Use
$$
 Y_{\mu\mu'}=\prod_j
 \frac{\sqrt{(1-z_{\mu j}^2)(1-z_{\mu' j}^2)}}{1-z_{\mu j}z_{\mu' j}}.
$$
This is positive definite with diagonal 1. Indeed, expand the
geometric series in each factor to get the Gram representation by
all monomials with a common nonzero weight at each point. Polynomials
separate the finitely many distinct points by interpolation. Each
coordinate multiplier $\operatorname{diag}_\mu z_{\mu j}$ is a
contraction in $\|\cdot\|_Y$ since removing the corresponding
geometric series gives a positive semidefinite matrix. In this
norm the diagonal operators $T_j=\operatorname{diag}_\mu\delta_j$
therefore satisfy
$$
 \|T_j\|\le D_j=R_j+1/2\ (j\ge2),\qquad
 \|T_1\|\le D_1'=R_1+\sum_{j\ge2} c_jD_j,\qquad
 \left\|\sum_j c_jT_j\right\|\le R_1.
$$
We use $D_1'$ as the first entry of the list $D_j$ to distinguish
it from a dimension error below.

Write $M=\prod_{j\ge2}(2M_j+1)$. Expanding the **squared** factors
of $Y$ and retaining only the constant monomial in the denominators
yields
$$
 \operatorname{tr}(Y^2)\ge\left(\sum_\mu\prod_j(1-z_{\mu j}^2)\right)^2
 \ge M^2\left(1-\frac1{4R_1^2}\right)^2
 \prod_{j\ge2}\left(1-\frac{M_j(M_j+1)}{3R_j^2}\right)^2 .
$$
Indeed all the terms of this expansion after summation are nonnegative
multiples of squares. Let $\mathcal G$ be the log of the final lower
bound divided by $M$, meaning $\log(\mathrm{bound}/M)$.

## 2. Cost

Use (4) of the [earlier proof](README.md) with $P$ now as in the
matrix graph inequality. The new stabilizer coordinates run in
$Y_j=b_j+([-N_j,N_j]-f_j)[0,1/m_0]$, used throughout the computation
of $W$. Replace the dimension error there by
$$
 D_1=\frac1{m_0}\sum_j\sup_{Y_j}
 \left(\frac{1+1/Y_j}{12}+\frac{(f_j+N_j)^2}{2A(Y_j)}\right)
$$
and add to the right side of (4)
$$
 D_2-\mathcal G,
 \qquad D_2=\frac{h(b_1)}2+\sum_{j\ge2}|h(b_j)-c_jh(b_1)|N_j.
$$
In fact $|\sum h(b_j)\delta_j|\le D_2$ by the choice of the first
row. The same worst-case dimension upper bound thus applies for
each $d_\mu$, and $\sum1/d_\mu$ introduces a factor $M$, absorbed
in the definition of $\mathcal G$.

## 3. A bound for edge norms

Take an edge increasing row $i$, and let $x$ be the centered midpoint
coordinate of the earlier proof. Put $y=x+\eta$ and $r_i=B_i+1$,
so $|y_i|\le r_i$ where the product of the two graph entries is
nonzero. Write $J_e(b)$ for the edge formula with real stabilizer
parameters $\mu_j=mb_j-f_j$. For any unit vector $z$ in the $Y$
norm the actual edge factor satisfies
$$
 \|C_e z\|_Y=\sqrt{J_e(b)}\,\|\exp(L)z\|_Y,
$$
where
$$
 L=\tfrac12\sum_j\left[
 \log\left(I-\frac{T_j}{m(a_i-b_j)+y_i}\right)
 +\log\left(I+\frac{T_j}{m(1+a_i+b_j)+y_i}\right)\right].
$$
This is exact by factoring the numerator differences of squares in
(76) at the edge midpoint. All the log series converge in operator
norm by the bounds below.

For any operator $L$ on a finite-dimensional real Hilbert space
and any unit vector $z$,
$$
 \log\|\exp(L)z\|\ge\langle z,Lz\rangle-\|L\|^2/8.
 \tag{1}
$$
Indeed let $g(t)=\log\|\exp(tL)z\|$, $u=\exp(tL)z/e^{g(t)}$,
$v=Lu-g'u$. Then $g'=\langle u,Lu\rangle$ and
$g''=\|v\|^2+\langle L^*u,v\rangle\ge-\|L\|^2/4$.
Integrating proves (1).

In the following sums over $(j,q)$ include for every stabilizer
row both $q=|a_i-b_j|$ and $q=1+a_i+b_j$. For each term let
$q'=q-r_i/m_0$ and $q''=q'-D_j/m_0$, checked positive. Put
$$
 A_i=\sum_{j,q}\frac{D_j}{2q''},\quad
 E_i=\sum_{j,q}\frac{D_j}{q q'},\quad
 T_i'=\sum_{j,q}\frac{D_j^2}{2q'q''}+\frac{A_i^2}{4},
 \qquad L_i^0=\sum_j P_{ij}T_j.
$$
Then $\|L\|\le A_i/m$ and the difference between $L$ and
$L_i^0/m$ is bounded in norm by
$$
 \frac1{2m^2}\left(|y_i| E_i+\sum_{j,q}\frac{D_j^2}{2q'q''}\right).
$$
For each log use the change in its linear term with $y_i$ and the
series estimate $\|\log(I+X)-X\|\le\|X\|^2/(2(1-\|X\|))$.

Write $l_i(z)=\langle z,L_i^0z\rangle_Y$ and
$g_{ij}=\partial_{a_j}\log F_i$. Apply (1) at the two ends of the edge.
For the remaining $J_e(b)$ use the midpoint lower bound, then the
affine log estimates of Section 3 of the earlier proof with **zero**
stabilizer shift. Exponentiating the total lower bound using $e^x\ge1+x$
gives
$$
 \frac{\|C_e z_\lambda\|_Y\|C_e z_\nu\|_Y}{F_i}
 \ge 1+\frac{\sum_j g_{ij}y_j+l_i(z_\lambda)+l_i(z_\nu)}m
 -\frac{Q_i' y_i^2+E_i|y_i|+T_i'}{m^2},
 \tag{2}
$$
where $Q_i'=(D(a_i,r_i)+D(1+a_i,r_i))/2+\sum_{j,q}D(q,r_i)$
in terms of $D(q,r)=1/(2q(q-r/m_0))$.

## 4. Cancellation and second differences

Apply (2) inside the minimum of the matrix graph inequality. The
terms $l_i$ need special treatment because the minimizing unit vectors
may be different at every vertex. In the doubled sum over undirected
edges, their coefficient before dividing by $mN$ is
$$
 2\sum_{i,\lambda} F_i v_\lambda
 (v_{\lambda+\mathbf e_i}+v_{\lambda-\mathbf e_i})l_i(z_\lambda).
$$
Use zero values outside the support. Replacing the sum of neighboring
entries by $2v_\lambda$ gives a term bounded below by
$-2N|G_1|R_1$, since $2\sum_iF_i L_i^0=G_1\sum c_jT_j$.
The remaining term uses $|l_i|\le U_i=\sum_j|P_{ij}|D_j$ and
the absolute centered second difference $|\Delta_i^2 v_\lambda|$.

Let $K_2=\int_0^1 |P_0''|^2/I_0$ using the ordinary polynomial
derivative. Set $\theta_1=0$ and $\theta_i=\pi/(2w_i)$ otherwise.
With the continuous profile from the earlier proof, put
$$
 H_i'=\frac{u_i^2\sqrt{K_2}}{L^2}
       +2\frac{u_i\theta_i\sqrt{K_0}}{L}+\theta_i^2 .
$$
Here $L$ is the longitudinal length. Then
$$
 u_1\int V(x)|\Delta_i^2 V(x)|\,dx\le 2H_i'.
 \tag{3}
$$
The regular part of $\partial_i^2 V$ has $L^2$ norm at most
$H_i'/\sqrt{u_1}$ by the product rule and separability. Along every
coordinate line the derivative jumps at support endpoints are
nonnegative, since $V$ is nonnegative, continuous and zero outside
its support interval. Thus the negative part of the second difference
is bounded by the convolution of the absolute regular derivative
of order two with the unit triangle $(1-|t|)_+$ along that line.
Cauchy–Schwarz bounds the integral of this negative part times $V$
by $H_i'/u_1$. The signed integral of $V\Delta_i^2 V$ is nonpositive
by translation invariance and Cauchy–Schwarz, proving (3).

Consequently with $q$ from the matrix graph proof, averaging as
before gives
$$
 \mathbb E_*q\ge 2\sum_i F_i\left(1-e_i-\frac{\theta_i^2}2-
 \frac{|g_{i1}|(B+u_i/2)e_i/u_1+2H_i'U_i}{m}
 -\frac{Q_i'(v_i+1/2)+E_i\sqrt{v_i+1/2}+T_i'}{m^2}
 \right)-\frac{2|G_1|R_1}{m}.
$$
Here $v_i$ is again the coordinate variance. The new absolute moment
uses Cauchy–Schwarz on the edge overlap, which has mass at most one.
The estimate is uniform over all unit vectors before taking the
minimum and requires no regularity of minimizers as functions
of the rounding errors.

## 5. Check

Insert these new average bounds into (3) of the [matrix graph
inequality](matrix.md). The same tangent at $q=1-Z$ and monotonicity
of $n/m$ as in the earlier proof apply, with the radial term now
$1+\log((n+2)/2)-\log(1-.9^n)$. The last summand is decreasing.
[mixed.py](mixed.py) checks that the log of $2^{rn}\Delta_n$ has
upper bound below $-.05$ at $n_0$ and that the upper bound decreases
thereafter. The tuples in `cases_mix` supply
$n_0,p,r,L,(w_i)_{i\ge2},(R_j)_{j\ge1},(M_j)_{j\ge2}$. The
interlacing parameters are in [rows.txt](rows.txt). Replay with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 10 venv/bin/python -B sprint/a57/mixed.py
~~~
