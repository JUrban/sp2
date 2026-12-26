# The 0.60 bound from dimension 27936

For unrestricted Euclidean sphere packings,
$$
 \Delta_n<2^{-.60n}
 \begin{cases}
  e^{-.0004-.0018(n-27936)}, & 27936\le n<28050,\\
  e^{-.030-.00158(n-28050)},& n\ge28050.
 \end{cases}
$$
This strengthens the threshold in [the sine-vector proof](README.md).
The infinite range uses a **single translated vector** and eight simultaneous
bounds for the effects of rounding the representation parameters.
The finite range uses a two-dimensional radial estimate on the same
4119 vertices, of which 4118 receive positive weight in the infinite range.
Both arguments use the graph formulas linked in that proof.

## From 28050 onward

Use the notation of [the sine-vector proof](README.md), especially
(1) and the edge midpoint bound (2). Take $n_0=28050$, $m_0=n_0-5$,
$m=n-5$, $t=m_0/m$ and
$$
 y=(a,c,b)=(5091+3/2,43+1/2,563+1)/m_0.
$$
The offsets $(x,z)$, positive integer entries $v_{xz}$ and norm square
$N$ are the same in all dimensions. The vertex labels are
$(i,j,k)=my+(x-3/2,z-1/2,-1)+\theta$, where $\theta$ is the error
of rounding $my-(3/2,1/2,1)$ before adding the integer offsets. This
vector of errors is common to all vertices.
Write $\theta=\sum p_\sigma\sigma$ as any convex
combination of $\sigma\in\{-1/2,1/2\}^3$. The code checks the label
conditions on the whole interval $1/m\in[0,1/m_0]$.

### Lower bound for the graph quotient

For each edge write $V=F$ or $G$, $u$ as in (2), and
$$
 Y_*=y,\quad Y_0=y+u/m_0,\quad Y_\sigma=Y_0+\sigma/m_0.
$$
The argument of $V$ in (2) is $(1-t)Y_*+t\sum p_\sigma Y_\sigma$.
Write $V=\sqrt{B}/(L_1L_2L_3)$, where $B$ is a product of positive
affine factors and each $L_l$ is positive affine. Define
$$
 w=2v_{xz}v_{\rm next}V(Y_0)/N,
 \qquad \lambda_0=\sum_{\rm edges} w ,
$$
$$
 R_h=\sum_{\rm edges}w\left(1+\tfrac12\log\frac{B(Y_h)}{B(Y_0)}
 -\sum_{l=1}^3\left(\frac{L_l(Y_h)}{L_l(Y_0)}-1\right)\right)
 \qquad (h=*\text{ or }\sigma).
$$
By concavity of $\log B$, the tangent upper bounds for $\log L_l$
at $Y_0$ and $e^r\ge 1+r$, (2) yields
$$
 \lambda\ge (1-t)R_*+t\sum p_\sigma R_\sigma. \tag{5}
$$
Thus the tangent line to the angular log term at $\lambda_0$ can be
used at all eight corners, with the same weights $p_\sigma$ as below.

### Upper bound for the cost

Set $I=i/m$, $Z=j/m$, $K=k/m$ and $T=1/m$. For each vertex choose
$W$ to bound from above, uniformly in $T,\theta$, the expression
$$
 \frac{(1+2I)(1+I)^2(1+2Z)(1+I)(1+Z)}
 {(1+K)(1+2K/(1+2T))(1+K/(1+T))}
 \left(1-\frac{A(Z)}{(I+T)(I+1+2T)}\right)
 \sqrt{\frac{A(K)}{2\pi A(I)(1+Z)}}e^{(1+1/K)/(12m_0)}.
$$
Then the same Stirling estimate gives
$$
 D_{ij}/d\le W(mZ)^{-1/2}\exp(m(H(I)+H(Z)-H(K))).
$$
Here we have kept more of the exact factors. The rank $d$ is
$(1+2K/(1+2T))(1+K/(1+T))\binom{m+k}k$ and the two-row
correction is $1-Z(1+Z+T)/((I+T)(I+1+2T))$.

For each vertex set
$$
 I_0=a+(x-3/2)/m_0,\quad Z_0=c+(z-1/2)/m_0,
 \quad U=H(I_0)+H(Z_0)-H(b),
$$
$$
 h=H'(I_0),\quad l=H'(Z_0),\quad
 d_k=\frac{H(b-3/(2m_0))-H(b)}{3/(2m_0)} .
$$
Let $S$ bound the maximum over vertices of
$$
 U-\frac{h(x-3/2)+l(z-1/2)}{m_0}
 +\frac{\max(0,\log((Z_0+1/(2m_0))/c))}{2m_0}.
$$
Define the exponents and weighted sums
$$
 E_\sigma=m_0 U+h\sigma_1+l\sigma_2+d_k(\sigma_3-1)
 -\tfrac12\log(Z_0+\sigma_2/m_0),
 \qquad C_\sigma=\sum_{x,z}v_{xz}\sqrt W\,e^{E_\sigma/2}.
$$
Here $E_\sigma$ depends on the vertex. Then
$$
 \log P\le (n-n_0)S-\tfrac12\log m
 +\sum p_\sigma\log(C_\sigma^2/N). \tag{6}
$$
Indeed, upper bound the first two $H$ terms by tangents at $I_0,Z_0$,
and $-H(K)$ by its secant between $b-3/(2m_0)$ and $b$.
For the remaining $-\tfrac12\log Z$ use convexity at
$Z=(1-t)c+t\sum p_\sigma(Z_0+\sigma_2/m_0)$. Replacing $t$ by one
in the resulting average costs at most the last term of $S$ times
$n-n_0$, since $1-t\le(n-n_0)/m_0$. This gives
$\log(D_{ij}/d)\le\log W-\tfrac12\log m+(n-n_0)S+\sum p_\sigma E_\sigma$.
Hölder's inequality in the vertex sum gives (6).

### Combining the corners

Put $D=2(1-\lambda_0)$ and
$B_0=.6\log2+\tfrac12\log((1-\lambda_0)/2)$.
By (1), (5), (6), and
$n t=n_0-5(1-t)$, the log of $2^{.6n}\Delta_n$ is bounded above by
the $p_\sigma$-average of $A_\sigma+(n-n_0)B_\sigma$, where
$$
 A_\sigma=n_0(B_0-(R_\sigma-\lambda_0)/D)
 +\log(C_\sigma^2/N)+1+\log((n_0+2)/3.76)-\tfrac12\log m_0,
$$
$$
 B_\sigma=S+B_0+\frac1{n_0+2}-\frac{R_*-\lambda_0}D+
 \frac{5\max(0,R_\sigma-R_*)}{m_0D}.
$$
The last term absorbs the correction from $n t-n_0$.
[endpoint.py](endpoint.py) checks $A_\sigma<-.030$ and
$B_\sigma<-.00158$ for all eight corners. It generates an untrusted
proposal with [the rounded graph solver](../lead/paths/fast.py), then
uses only the resulting nonnegative integers. The graph at $n_0$ has $k=563$,
$24\le j\le62$, and in row $j$ the integers from $u_j-105$ to $u_j-r_j$,
where $u_j=33+\operatorname{round}(5238-3.5j)$ (ties to even). Take
$r_{24}=2$ and otherwise $r_j=1$ for $j\le28$, $j=62$, or $j\equiv3\pmod4$,
zero in the remaining rows. The solver uses shift $.62528$.
The reference quotient
$\lambda_0$ is about .62530678. The largest $A_\sigma$ is below
$-.03088$ in this run.

## A radial estimate for the finite interval

We use the full two-dimensional projection in [the radial proof](../a34/blocks.md)
with a checked componentwise inequality. For $0<s<1$, $v\ge0$, suppose
$Jv\ge sv$ and $\lambda\ge\lambda_- >s$. Let
$$
 m'=n/2,\quad t=\frac{m'(\lambda_--s)}{1-s},\quad
 \beta=(m'+1)\sqrt{m'}\,\frac{\Gamma(m'+1/2)\Gamma(3/2)}{\Gamma(m'+2)}.
$$
Then
$$
 \Delta_n\le P(m'+1)\left(\frac{1-s}{2}\right)^{m'}/\rho,\quad
 \rho=\frac{1+t+\sqrt{(1-t)^2+4t\beta^2}}2-(m'+1)s^{m'} \tag{7}
$$
when $\rho>0$. In fact the two constant terms of the radial proof apply
directly, since $Jv\ge sv$ and one may use the smaller
$\delta=\lambda_--s$. Project onto an arbitrary nonnegative unit vector
$(C,S)$, in place of equal components. The same proof gives
$\Delta_n\le P((1-s)/2)^{m'}/I$ with
$$
 I=n\int_{\sqrt s}^1\left(C\sqrt{\delta/(1-s)}\,u+
 S\sqrt{1-u^2}\right)^2u^{n-1}\,du .
$$
The integrand weight in parentheses squared is at most one by
Cauchy–Schwarz. Extending to zero costs at most $s^{m'}$. The extended
integral times $m'+1$ is the quadratic form with diagonal $(t,1)$ and
off-diagonal $\sqrt t\,\beta$, by the beta integral. Its largest
eigenvalue is attained on a nonnegative vector, proving (7).

[bridge.py](bridge.py) runs (7) for all 114 dimensions using the same
vertex labels as at $n_0$ and recomputing the graph in each dimension.
It forms an untrusted candidate with
a shifted linear solve, clips at zero and rounds to integers. Let $J_-$
have edge weights rounded down to multiples of $2^{-60}$ using integer
square roots. Take $s$ to be the minimum of $(J_-v)_i/v_i$ over positive
entries, rounded down to a multiple of $2^{-100}$, and
$\lambda_-=v^TJ_-v/N$. The verifier checks the hypotheses by integer and
outward-rounded arithmetic. The largest certified upper bound on
$\log(2^{.6n}\Delta_n)$ was below $-.000469$ at dimension 27936.

### Finding a useful residual

For a fixed shift $s$, choose a nonnegative vector $r$ supported on
the last two entries of each row. Solve $(J-sI)u=r$ and take $v=u_+$
coordinatewise. Then $(J-sI)v\ge0$ on positive entries since clipping
increases all neighboring values. The other inequalities hold automatically.
This permits direct optimization of (7) in only 78 variables. In the
numerical search [fit.py](fit.py) we form the inverse on those columns,
then minimize the log of the vector-dependent part of (7) with
$\beta$ replaced by $\sqrt{\pi}/2$ and the tiny annular correction
omitted. We round this residual once at dimension 27950 and reuse it
throughout the finite interval. The verifier takes the minimum component
ratio again after all numerical operations and uses the exact $\beta$
and correction. Its proof is independent of the quality of the fit.

## Replay

Run from the root with SciPy and python-flint. Numerical solves and
eigenvalues only suggest vectors. Both verifiers run with Arb at 128 bits.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 15 venv/bin/python -B sprint/a50/endpoint.py
taskset -c 15 venv/bin/python -B sprint/a50/bridge.py
~~~
