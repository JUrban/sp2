# Referee audit of the seven-dimensional exterior estimate

I found **no remaining gap** in the [weighted proof](../a05/README.md) at `a9711e2` and `1f68aa5` or in the cited dihedral steps of [Astra 19](../a19/README.md) at `a0b8044`. I checked the constant multiplier corollary restated at `317d9ec` as well. I independently verified the global exterior fraction $7/10000$ at squared crop radius $R=81/50$. With the same external local and Fourier input, direct evaluation of the density quadratic gives the slightly stronger strict upper bound **0.316241600099887**.

The initial version of the [unweighted proof](../a05/dihedral.md) at `83f31fa` needed a qualification for $q\ge J$. Its $f(s_0,b,c,J)$ could have $c>J$ or even $c>2.01$ away from transitions. For nontransitions use $f(s_0,b_0,c_0,J)$ instead. This is the minimum tested by the code. Both proofs as of `1f68aa5` incorporate this fix.

## Arithmetic and replays

From the repository root with assertions enabled, run

```sh
venv/bin/python -B sprint/a29/check.py
venv/bin/python -B sprint/a29/compare.py
```

[The independent checker](check.py) uses the Python standard library alone. [Its log](check.log) covers both versions. [The optional comparison](compare.py) imports the production kernel and the alternate monomial implementation, requiring python-flint. [It matched](compare.log) all 779 positive-grid samples computed before the interpolation correction, both covered ranges of corrected samples and all five integration meshes.

I also reran the three original scripts. Here are counts of accepted short intervals and nonempty long boxes. The long columns specify the test region, so that “transition” includes tests on the enlarged candidate set.

| Script | Millionths | Short | Tail transition | Middle other | Middle transition |
|---|---:|---:|---:|---:|---:|
| [dihedral.py](../a05/dihedral.py) | 600 | 34 | 7 | 3 | 439 |
| Independent | 600 | 34 | 7 | 3 | 372 |
| [weighted.py](../a05/weighted.py) | 700 | 41 | 7 | 985 | 5314 |
| [audit.py](../a05/audit.py) | 700 | 45 | 7 | 984 | 3174 |
| Independent | 700 | 41 | 7 | 118 | 3751 |

## Regrouping and angles

I use the symbols of the weighted proof. Coning a face from a boundary pivot works up to null sets. Cones over facets containing the pivot have zero volume. For every fixed prefix through a two-face the remaining weights have a common nonnegative factor times $w$. For grouping across cells take translation classes of complete flags. Each class occurs exactly once with its site in the half-open period cube and exactly once with its final vertex there. This permits both summations even for simplices crossing the boundary.

At $q<2$ pairwise negative dot products of the site vectors preclude any affine dependence. Projection onto a subset's hull must use every member, since the dot product of the projection with any omitted member would be negative in coordinates about the vertex. Thus every subset has internal circumcentre, strictly closer to the members than to other sites by $4-s>s$ at squared radius $s$. These centres produce all flags of the simplex. The circumcentric subdivision gives the omission probabilities by comparing pyramids with an apex at the circumcentre. Conditional probabilities follow by cancelling the common heights of the already selected pyramids. No independence assumption is needed.

For a pair of omitted sites the two vectors from the hinge projected onto its orthogonal plane are the two outward directions normal to the Voronoi edges. Their angle is the exterior turn. Their dual basis in this plane consists of the two barycentric gradients. Thus their determinant has absolute value $1/(g_i g_j\sin\theta)$, and their angle has cosine $-G_i\cdot G_j/(g_i g_j)$. The flag volume for the pair is $|F_{ij}|(w_1+w_2)/42$, while the whole simplex volume is $|F_{ij}|/(42g_i g_j\sin\theta)$. This confirms the cancellation of $w_1+w_2$ with no factor of two. Both incidences at a short corner are right triangles with the right angle at the edge pivot. Their angles at the face pivot therefore sum to the exterior turn. The other triangles still contribute nonnegative angles to the $2\pi$ sum, including zero on degenerate pieces.

The convex combination with weights $4d,1-4d$ cancels the constant terms in $\psi$ and gives $-d\theta$. In a mixed polygon use two distinct transitions, even if they share an endpoint. Each short turn's extra $S(\theta_s)$ pays at most two half-discounts. The two long angles and the angles representing all short turns are disjoint contributions to the $2\pi$ sum, and $h(b)$ is common to the face. The positive part of the payment preserves this inequality. For an all-short polygon the two branches apply by the count of corners as stated.

## Short vertices

The weighted maximum norm with weights $\lambda_i$ gives $\|E\|<1$ from $E\lambda=\lambda-t\mathbf1$, proving entrywise nonnegativity of $B$. I checked $G=YB/2$ by applying $Y^T$ and using $B\mathbf1=\lambda/t$. Inverting the two-unit-normal Gram matrix gives $q-b\ge 2(\lambda_i/g_i)(\lambda_j/g_j)/(1-z)$ and then $z\le Z(q,b)$. The two trigonometric branches have the required directions. On the second, sine is increasing between the two relevant arguments even when the integral has reversed limits. On the first, $z-\sqrt{1-z^2}\arcsin z$ is increasing, with value zero at zero and upper bound $\gamma^3/(3(1-\gamma^2))$ for $z\le\sin\gamma$. The trace identity gives $D_g\ge49/(8q)$.

I checked the maximum-ratio argument for the inverse entries. Another derivation uses $X=\sqrt{B_{ii}B_{jj}}$, $Y'=B_{ij}$ and $p=Y'/X$. The Schur complement after deleting $j$ is the inverse of the corresponding principal submatrix of $I-E$, so $B_{ii}-Y'^2/B_{jj}\ge1$ by the Neumann series. Interchanging indices gives $X^2-Y'^2\ge X$. Since the row sums are $\lambda_i/t$,
$$
 \frac{t^2 B_{ij}}{\lambda_i\lambda_j}
 \le\frac{Y'}{(X+Y')^2}
 \le\frac{p(1-p)}{1+p}\le 3-2\sqrt2 .
$$
Thus for $r=5.82(1-y/2)$ the entrywise majorant $(\lambda_i\lambda_j/t-r B_{ij})/2$ is nonnegative and at least $g_i g_j z$. Summation uses $\sum_{i<j}\lambda_i\lambda_j\le7/16$ and $\sum_{i<j}g_i g_j z=D_g/2$. Replacing $q$ by $y$ in the cost with this **fixed** $r$ works because $1-7e-rM(y)>0$. For the unweighted proof use $r=0$.

For the hinge weight, the only subtle regime is $z>0$, $M(q)<1$. Then $q<q_1$, and $7(b-b_0)\le M(q)$ by the endpoint chord and the upper bound $U(U(q))$. This settles the case $M(q,b)=0$. Otherwise a short way to finish is to put $m=M(q,b)\in(0,1)$ and observe
$$
 M(q)-m=(b-b_0)\frac{K(1-z_0)-m}{q-b_0}
 \ge 7(b-b_0)(1-m)
$$
by $K(1-z_0)>\max(1,7(q_1-b_0))$. This proves precisely $1-h(b)+h(b)m\le M(q)$. The clipped region when $M(q)\ge1$ is covered since $0\le h\le1$ and $0\le M(q,b)\le M(q)$.

## Four radii and successive omissions

The [kernel](../a05/four.md) is a lower comparison for arbitrary flags by the pivot dot-product inequality, with constant density $7!$ in the ordered tail sums. Substitution of three tail ratios gives $r^3$, and changing the four remaining tail coordinates to differences of squares leaves $315(1-Z_4)\prod_{i=1}^3(1-Z_i)^{-1/2}$ before the $\prod p_i$ factor. Since $a_3<R$, the simplex substitution for positive $W-R$ is exact and the kernel vanishes below the crop. Truncating only the inverse roots is safe because $1-Z_4\ge0$.

For the interpolation proof, in logarithmic differentiation the unused mass in each $e_i$ has $p=0$. The derivative is the mean of $p(1-p)$ minus the variance of $p$, between $-1/4$ and $1/4$. Thus $0\le S\le4$ and $\dot S\le5/8$, giving $S^2-S+\dot S\le 12+5/8<13$. On each interval the upper bound for $K''$ controls the excess of the linear interpolant, with factor $1/8$ from the interpolation remainder. The sample correction for the interval on the left is at least as large as needed for the right. Through the first grid point above $R$ use zero. The checker verified convexity directly on the corrected grid without further lowering. Jensen applies to that interpolant and its affine-argument averages before any downward rounding of inputs or outputs.

To check the samples by a different recurrence, write $b_i=d p_i$ with common denominator $d$. For independent mean-one exponentials $z_i$, the moment generating function of $(d Z_1,d Z_2,d Z_3)$ is
$$
 \prod_{i=1}^3\left(1-b_i\sum_{j=i}^3 t_j\right)^{-1}.
$$
The checker multiplies by each factor using its linear denominator in increasing total degree. Let $g_{ijk}$ be a coefficient and $N=i+j+k$. The term entered in the degree-$N$ sum is
$$
 \prod_{l\in(i,j,k)}\binom{2l}l l!\,
 \big(((5+N)d-b_4)g_{ijk}-(k+1)g_{i,j,k+1}\big).
$$
Here the two subtractions account for $dZ_4=dZ_3+b_4z_4$. Divide by $(5+N)!\,d(4d)^N$ and multiply by $315\prod p_i$. The factorial denominator comes from integrating monomials on the four-dimensional simplex. The production array recurrence and the separate monomial expansion both give the same grid. In the integration mesh, sorting the three bin labels of a full cube counts each ordered piece $6/\prod n!$ times. The ordered tetrahedron has volume $1/6$, giving exactly the weights in the code. The squared-coordinate means use the stated beta moments.

For [successive omissions](../a05/transfers.md) the conditional variance gives the claimed pointwise lower bound. Before the positive part, concavity follows from $(u^3/(1-u)^2)''=6u/(1-u)^4$. Its chord extends nonpositively past the crossing, so summing the line over the barycentric weights is valid. The coefficient simplifies to
$$
 L_n(q)=(n+1)(2/q-1)(1-\sqrt{1-a_{n-1}/q}).
$$
Both factors depending on $q$ decrease. My checker rounds the radical up here. The production checker rounds it down in the unsimplified expression, where the derivative with respect to the radical at fixed $\tau$ has sign $1-n\tau\ge0$. Both choices give lower bounds.

## Midrange and tail

For $H\le q<J$ one can take $x=y=q$ in the theoretical assignment. Condition first on the two omissions to bound the $s$ contribution by Jensen. Conditional on the first omission the $\eta$ correction has nonpositive mean. The $\alpha$ correction has nonpositive mean over the vertex. These three steps cover the sum of assignments. Each checked box lower bounds that same assignment, eliminating any need to synchronize adaptive partitions. The independent program uses this formulation. Its minorant extends monotonically to the full product of coordinate intervals since $W$ is a convex combination. In particular a lower endpoint $x$ smaller than a possible $c$ causes no problem in that program.

The clipping of rectangles follows from $b\le U(c)$ and $c\le U(q)$, using the short endpoint for transitions in the tail. For the lower bound on $w^2$ both factors are positive and $c-U(c)$ is decreasing. For the angular bounds the long angle increases with $q$ and $b$ and decreases with $c$. On the short side the other edge radius is at least $4/(4-b)$, and $4/(4-b)-b$ decreases up to two. The two resulting upper bounds on short angles give a lower bound on $S$, as needed. For $q\ge J$ monotonicity on transitions permits testing $q=J$. The ordinary tail bound uses regular minima and $J$, requiring no simplicity there.

I checked the production recursion including the empty-box, parent retry and depth-limit paths. An undecided child never permits a parent to pass. The independent implementation bisects the widest of all three ranges. It uses integer square roots and three half-angle reductions followed by alternating arctangent sums. Machin's identity bounds $\pi$ between $3.141592653589793238$ and this number plus $10^{-18}$. The alternative [rational implementation](../a05/audit.md) uses the difference from $\pi/4$ with the alternating-series parity correctly reversed for negative arguments.

## Conversion to density

I checked the interface to the [external assembly](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/assembly.tex), the [tail formula](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/caps.tex) and the [coefficient data](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/cert/coeff.json). The local cropped-volume inequalities and Fourier signs remain external inputs. The project includes a [prior replay](../../flags/external/7/replay.log). I did not repeat the large external certificate.

Use the actual cropped volume in the local inequality, before the external paper applies its per-cell exterior bound. The triangle terms cancel over a period, by the three markings of each translation orbit, and Poisson summation leaves the zero frequency minus one self term per centre. Apply the new exterior bound **only after summing**. With $V=16\pi^3/105$, number density $\rho$, $p=P/10^6$, the resulting inequality is
$$
 \rho (V R^{7/2}-\theta-L-g_0)
 +\rho^2(4\pi/7)^{7/2} p^\sharp(0)\le 1-p .
$$
Here $\theta=10.6613798993$, $L=\binom{2000}3(2929/12907950)^5/2$, $g_0=2435455380809/125000000000000$ and $p^\sharp(0)=16803837047543/200000000000000$. I checked $\theta$ and both polynomial values at zero against the data, using the ordinary and alternating coefficient sums. The earlier conversion by scaling the reference point is valid. The independent checker also evaluates the quadratic directly, rounding positive coefficients down and using $\rho=D/V_+$ for candidate volume fraction $D$ and upper volume bound $V_+$. At $D=0.316241600099887$, $p=7/10000$, the certified excess is at least $1866/10^{18}$. Positive coefficients give a common root strictly below $D$.

Finally any cube of side $b>2$ can have its centres repeated with period $b+2$ and the resulting torus packing saturated by finitely many additions. The cube count bound loses a factor $(1+2/b)^7$ relative to the periodic bound. In ball windows the boundary enlargement is at most $1+\sqrt7 b$ in radius. First let the window radius tend to infinity and then let $b$ tend to infinity. Thus the same root bounds the unrestricted supremum, with the strict inequality to $D$ preserved.
