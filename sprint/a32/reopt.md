# Independent audit of the reoptimized dimension-five bound

See [the additional pair inequalities](FINAL.md) for a further improvement.

I checked [the first improvement](../a45/reopt/README.md) at `4baa3e1`, [the larger family](../a45/reopt/LARGER.md) at `68daf56`, [the 5602.47 calculation](../a45/reopt/LATEST.md) at `5418f1a`, and [the 5650.31 calculation](../a45/reopt/FINAL.md) at `6cf59e8`. All four pass. The table gives **strict upper bounds** rounded up at 15 decimal places. Gains are in millionths. An ellipsis indicates a truncated display of a rational minimum used in full in the density calculation.

| Input | Gain used | Crop alone | With the [a19 exterior estimate](../a19/README.md) |
|---|---:|---:|---:|
| Original reoptimization | 5300 | 0.504181221621776 | 0.504177188172003 |
| Original, full minimum | 5300.0098002533… | 0.504181221148503 | 0.504177187698734 |
| Larger family | 5500 | 0.504171563414197 | 0.504167530041690 |
| Larger, full minimum | 5502.4289275903… | 0.504171446121037 | 0.504167412749468 |
| Larger, free 44 tolerance .0035 | 5508.4261101279… | 0.504171156516717 | 0.504167123147464 |
| 43 more rows | 5602.47 | 0.504166615174901 | 0.504162581841980 |
| 43 more, full minimum | 5602.4770418185… | 0.504166614834858 | 0.504162581501939 |
| 43 more, sharper tolerances | 5608.1847030343… | 0.504166339216815 | 0.504162305886101 |
| Final 29 rows | 5650.31 | 0.504164305031836 | 0.504160271717396 |
| Final, full minimum | 5650.3183828613… | 0.504164304627039 | 0.504160271312602 |
| Final, sharper tolerances | **5653.1042184990…** | **0.504164170102631** | **0.504160136789270** |

## Replay and inputs

Run both commands from the repository root with assertions on. They require the same [pinned Li data](../a44/core.py) as the original checks, python-flint and NumPy.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 4 venv/bin/python -B sprint/a32/reopt_angular.py
taskset -c 4 venv/bin/python -B sprint/a32/reopt.py
~~~

[Angular code](reopt_angular.py) and [log](reopt_angular.log). [Radial, count and density code](reopt.py) and [log](reopt.log). These scripts use the raw certificates and my [earlier exact routines](local_counts.py). I used the [original charges and graph inequalities](../a44/d5/README.md), [regular-triple estimate](../a44/d5/METHOD.md), [cap inequalities](../a44/README.md) and [exterior bound](../a19/README.md) as reviewed in [the earlier audit](local.md). The scripts independently check the radial and signed angular comparisons, including the original radial rows and free angular trials used here. Every decision is by exact rational or integer arithmetic. For repeated uses of one angular witness I check the strongest requested tolerance once. The count checker verifies the direction of every later relaxation.

## Mark selection and accounting

The mark rows are ordered by length, assigning an interior cut to the row starting at that cut. When there are at most four middle sites, removing one occurrence of the chosen row leaves the exact multiset of remaining rows. For more than four sites, choose the farthest four and sort the resulting list in increasing order. Every unmarked row is at most the first selected row, even when radii tie. The extra rows zero through the first selected row are therefore sufficient. In particular with four marks in row seven the proof must allow the whole middle range. I checked that case in the larger family.

At each marked incidence the feasible trials all use the same coefficient one on the radial quadratic and the same available pair charges multiplied by the number of marks. Maximizing over the trials separately at each incidence and averaging is valid. Every pair of marked sites is charged twice, costing at most 120 extra per pair. For the special light trial on two marks in row zero and 43 near sites, both incidences use the light prices. Its additional 110 deduction covers the angular price of the middle pair. The maximum here is taken **between whole trials**. With one mark at 44 near sites in row zero or one, the same reserved prices as before apply to every eligible witness.

I integrated the one-dimensional cap expression explicitly and upper bounded its factor $\pi^2$ by rounding up a Machin-series enclosure. For each radial polynomial I checked positivity in the two variables radius and cosine by exact tensor Bernstein coefficients, with $2s+1$ initial radial pieces in place of the witness parameter $s$. Both arguments of the cosine-law upper bound can be replaced by their upper endpoints since $2.6^2<2^2+2^2$. Both adjoining pieces are included at each price jump. The computed upper cosine is strictly above every internal price cut in each marked comparison.

## Angular check

I built the homogeneous dimension-four kernels directly in three variables. With $U_0=1$, $U_1=2(z-xy)$, use
$$
 U_{j+1}=2(z-xy)U_j-(1-x^2)(1-y^2)U_{j-1}
$$
and divide $U_j$ by $j+1$. The ordered-pair products in the Chebyshev and Legendre bases then give the signed and Li kernels after cyclic averaging. The positive-definiteness checks include the prescribed whole shells only. Repetition and diagonal terms are evaluated directly from the polynomial.

On each price piece I expanded $(P-q)/(n-2)$ exactly in scaled Chebyshev polynomials through degree 28. The sum of the absolute coefficients above degree 14 bounds the uniform truncation error. I bisected until this error was at most $10^{-7}$, then converted the resulting upper polynomial to Bernstein form. The trivariate kernels are transformed exactly before rounding up to the $2^{-27}$ mesh. The sum of four upper arrays starts below $2^{60}$ in absolute value. Bisection uses integer matrices of row sum $2^{14}$ if every input has magnitude below $2^{48}$ and otherwise successive averages. Every rounding is upward.

To discard boxes I used an independent determinant test. The maximum of $1-x^2-y^2-z^2+2xyz$ on a product of closed subintervals of $[-1,1]$ is attained either at a vertex, a stationary point on an edge or face, or an interior stationary point. On edges one checks $x=yz$ and its permutations. On a face with fixed $x$, the stationary equations $y=xz,z=xy$ force both free variables to vanish, unless $x=\pm1$ where a stationary line reaches an edge. In the interior only the origin is possible. The checker retains boxes containing any of these possibilities, plus those with a nonnegative vertex. This preserves the determinant-zero boundary. At a shared price cut the cheaper adjoining interval can be chosen consistently for all equal coordinates of a sorted triple.

## Count minimum and density

For each number of marks I enumerated all unordered lists for every near count from zero to 46. The signs of the actual affine slopes extend 46 to all larger near counts and four marks to all larger middle counts. These signs are tested again from the raw radial witnesses. The 5300 calculation is tightest at 44 near sites and no middle sites. Rounding the angular gain to 1746 there would lose the required margin. The 5500 calculation is tightest at 44 near sites and three marks in rows $(0,6,7)$. The free 44-direction check at tolerance .0035 gives a gain above 364, replacing 357 and increasing the 45-direction scaled bound correspondingly. This moves the minimum to the four-mark lower comparison for rows $(0,3,3,7)$.

With 43 more trials, the limiting case uses a single mark in row four and 45 near directions. The three terms give
$$
 3154.5703909\ldots+862.6982953\ldots+1585.2083555\ldots
 =5602.4770418\ldots .
$$
I also checked the tolerances .0087 on the free 43 trial and .0017 on `newfirst2`. These give angular gains above 255 and 1592. Retaining the full values for the wide trial and the first shell at 44, and using the free 44 bound of 364 above, moves the minimum to four marks in rows $(0,0,5,7)$.

With the final 29 trials, the stated comparison is tightest at 44 near directions and no middle sites. It gives
$$
 3068.9634371\ldots+484.8769366\ldots+2096.4780090\ldots
 =5650.3183828\ldots .
$$
The angular witness matters here. For example, on $(x,y,z)=(-.769,-.769,29/80)$ the determinant is positive and the cap intersection vanishes. The **old** `first44` witness has residual greater than .00973 after including Li's polynomial. Its published tolerance .013 passes. For the final calculation I verified **new44** at .01775 and **both8** at .00184. These give more than 2099.789 and 4600.372 respectively. Using the full angular gains on 43 near directions and on the wide set of 45, I obtain the following minima with the same witnesses.

| Number of marks | Near count used | Mark rows | Gain exceeds |
|---:|---:|---|---:|
| 0 | 45 | | 5653.1565 |
| 1 | 44 | 0 | 5653.5266 |
| 2 | 43 | 0,1 | 5653.5116 |
| 3 | 42 | 0,4,5 | 5663.5306 |
| 4 | 0 | 7,7,7,7 | 5653.1042 |

The four-mark minimum is the rational gain of the unrestricted row-seven comparison in [the larger family](../a45/reopt/larger.json), less $6\cdot120$. The gain works for every near count and every number of middle sites at least four by the two slope signs.

In the notation of [the periodic reduction](local.md#passage-to-arbitrary-packings), the denominator is $C=(13/10)^5V-t_{\rm Li}/2+g/10^6$, with $V=8\pi^2/15$. The upper endpoint uses $(1-p)V_{\rm hi}/C_{\rm lo}$, taking $p=0$ or $1/125000$ after the finite crop inequality has been summed. I checked both sides of each 15-place rounding interval for the four published gains. In particular at 5650.31 the crop-alone bound begins $0.50416430503183598850\ldots$, within $1.2\cdot10^{-17}$ of the stated upper endpoint. The log gives the first 25 decimal places of each quotient by integer flooring of both enclosing rationals.
