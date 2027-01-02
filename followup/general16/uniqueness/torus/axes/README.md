# Oriented contacts in the Euclidean fourth-order test

[Plan and first inequality](plan.md) · [Densities](joint.log) · [Center-only reference](center.log) · [Directional counts](directions.log) · [Spatial projections](spatial.log)

**[The all-range midpoint obstruction](halfway/README.md).** The spatial and joint experiments below, even with arbitrary dependence on the midpoint and radial length, use the angular degrees covered by this proof. A fixed orientation can fail while a uniform mixture of orientations passes every one of these tests and the six-point marked conditions.

**[A rigorous outcome](tenth/README.md).** Testing these ideas on the six-point example led to an obstruction for all endpoint degrees below ten, with unrestricted radial dependence and all the marked tests. On the example, two displacement shells at degree ten suffice. The angular truncation at a midpoint in this numerical probe differs from truncation at an endpoint.

**Numerical diagnostics only.** How much do squares of pair counts improve on squares of single-site counts at low degree? We use the center field and a second field of **oriented contacts**, assigning each unoriented contact to its midpoint and retaining its axis. Interactions between disjoint contacts enter explicitly. There is no assumed period, orientation or restriction on the other distances. We specify the mean number of exact contacts $m$ as a parameter. This probes only part of the Euclidean fourth-order hierarchy. A packing without exact contacts gets just the two-point test.

| Center, pair degrees | Centers only | Joint, $m=4320$ | Joint, $m=7000$ | Joint, $m=7800$ |
|---|---:|---:|---:|---:|
| 19, 9 | 1.75204 | 1.75183 | 1.75146 | 1.75127 |
| 25, 11 | 1.72624 | 1.72623 | 1.72618 | 1.72613 |
| 31, 15 | 1.71540 | 1.71540 | 1.71540 | 1.71539 |

Values are sampled objectives relative to Barnes–Wall. Each center-only comparison uses the same radial and frequency grids as the joint fit at final resolution. The small differences are sensitive to sampling. Signs between samples and in the tails have not been verified. In particular these numbers give no density theorem. The higher two columns for $m$ would be impossible for actual configurations by the [separate kissing argument](../../../angular/record/README.md), but are useful stress tests for a relaxation.

The simpler experiment on just the contact field estimates an upper bound on $16\rho\,m$ using the [criterion](plan.md) with $h_0=0$ and $\rho$ the number of centers per unit volume. Retaining the mutual angle (degrees 0 through 10) brings the sampled objective from 22259 down to 16516. Allowing projections on the midpoint displacement, even at degree two in each axis, gives about 15166 in the best of eight runs. At $16\rho=1.518$ this still allows about ten thousand contacts. Allowing the purely spherical term with $h_0<0$ recovers the spherical two-point bound and the first comparison shows no gain on it.

## Joint criterion

Let $A$ act on centers, $B/m$ between centers and oriented midpoints, and $C/m$ between oriented midpoints, with $m>0$. Use ordered interactions and unordered edges. For a displacement $w$ use $t=|w|^2$, projections $p=w\cdot u$, $q=w\cdot v$, and product $z=u\cdot v$ for the unit axes. Require positivity of the whole matrix kernel in Fourier space, with the angular variables retained. Require
* $A(t)\le0$ for $t\ge4$,
* $B(t,p)\le0$ for $t\ge3+2|p|$, and
* $C(t,z,p,q)\le0$ for $t\ge2+2|z|$, $|p\pm q|\le(t-2)/2\pm z$, $(p\pm q)^2\le2t(1\pm z)$.

In the last line the physical domain satisfies one further Gram constraint. Omitting that constraint is conservative. For $-1\le z\le1/2$ require

$$
 C(2-2z,z,1-z,z-1)+b(z)B(5-4z,1-2z)\le H(z)
$$

where $b=2$ except at $z=1/2$ where $b=1$. Here $H$ has nonpositive coefficients in normalized Gegenbauer polynomials in dimension sixteen, constant $h_0$ included.

The four endpoint constraints imply the disjoint sign domain above, with both individual projection inequalities by Cauchy. At a shared endpoint the geometry gives the displayed arguments. For each ordered contact pair the third site is tested against the midpoint of the first edge, and each such interaction occurs in both orders. That shared charge could be counted from both endpoints only on an equilateral triangle, explaining $b(1/2)$. The stars contribute at most $m h_0-H(1)$ per site after scaling. This uses the harmonic square and the affine variance at one mark. At zero frequency separate the constant angular component from its orthogonal complement. Thus

$$
 \rho\left(\widehat A(0)+\widehat B(0)+m\widehat C_{\rm av}(0)/4\right)
 \le A(0)+m A(4)+2B(1,1)+C(0,1,0,0)/2+m h_0-H(1).
$$

For periodic configurations this follows by Fourier series. For stationary fourth-order data use positivity with arbitrary pair counts and affine terms, restricting the two fields to a large cube. The diagonal and shared terms are controlled by the three-point measures. Distinct tuples in any four translated unit cubes have uniformly bounded mass by the small-cell square argument. Thus the boundary vanishes per unit volume for Schwartz kernels, and the zero-frequency lower estimate follows by subtracting the mean fields.

### Matrix computation

Use physical Gaussian exponents $k=2$ on the centers and $a=4$ on the two-contact kernel, and the harmonic mean of $a,k$ on the mixed term, so the Fourier Gaussians factor out by diagonal congruence. With exponent $a$, set $y=\sqrt{2a}\,w$, $\xi'=\sqrt{2/a}\,\pi\xi$ and use the Gaussian times polynomials in $|y|^2$ or $|\xi'|^2$, in normalized Laguerre basis of parameter seven. The transform alternates signs on the radial coefficients. Factors of $y$ act by $i$ times differentiation in $\xi'$. The mixed space uses $1,(y\cdot u)^2$. For the two-contact part write $p',q'$ for the projections of $\xi'$ on the two axes and $x=|\xi'|^2$. The transformed polynomial is

$$
 Q_0(x)+Q_1(x)(p'^2+q'^2)+Q_2(x)p'^2q'^2+Q_3(x)z p'q'+Q_4(x)z^2 .
$$

Decompose each axis into its component along the frequency and the transverse fifteen-space. The traceless quadratic and linear transverse blocks require $Q_4\ge0$ and $2Q_4+xQ_3\ge0$. The scalar block for basis $1,p'^2/x$ is

$$
 \begin{pmatrix}
 Q_0+Q_4/15 & xQ_1-Q_4/15\\
 xQ_1-Q_4/15 & x^2Q_2+xQ_3+16Q_4/15
 \end{pmatrix}.
$$

Append the center to this block for the joint test. In physical space, at fixed $t,z$, the disjoint condition reduces to maximizing an affine function plus a multiple of the square of a difference in variables $(p+q)^2,(p-q)^2$. On the rectangle it suffices to check edges and their stationary points.

## Repeating the experiments

Use Python with NumPy, SciPy and highspy, one BLAS thread. Timings, pivots, convergence and small residuals vary. The stored logs are research records. Some exploratory simplex runs reported unknown status, so the joint script retries after clearing the basis. The tabulated runs returned optimal status on their accumulated cuts. A residual in a log measures violation on a finer finite sample after row scaling.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B center.py
for pair in '9 19' '11 25' '15 31'
do
    set -- $pair
    for m in 4320 7000 7800
    do
        python3 -B joint.py --steps 90 --d "$1" --degree "$2" --m "$m"
    done
done
for l in 0 2 4 6 8 10
do
    python3 -B directions.py --a 4 --l "$l" --d 17 --q 18 --steps 35 --pure
    python3 -B directions.py --a 4 --l "$l" --d 17 --q 18 --steps 35 --rat 1.518044
done
for d in 9 15
do
    for a in 3 4 5 6
    do
        python3 -B spatial.py --steps 60 --d "$d" --a "$a"
    done
done
~~~
