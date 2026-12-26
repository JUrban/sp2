# Radial certificates in dimensions 49–279

[Strict endpoints and comparisons](results.csv) · [Rational certificates](certificates/) · [Proof checker](check.py) · [Replay log](replay.log)

The quantity bounded here is the fraction of space occupied by congruent balls in an arbitrary packing. Each comparison is against the corresponding decimal endpoint in the [baseline extract](baseline.csv) from project commit `cfdc8e5`. Comparisons between upper bounds do not determine the true densities or establish priority.

All 231 bounds strictly improve on the corresponding project endpoints. In dimensions 49–160, 112 compact certificates reuse the prior one-shell kernels, with two-shell kernels in dimensions 49, 50 and 72 and a power profile in dimension 51. The 119 certificates in dimensions 161–279 use only the Cohn–Elkies radial inequality. The smallest relative decrease is 0.196454 parts per million in dimension 51. The largest is 81.9430% in dimension 279. The [full table](results.csv) records the method and degree for each dimension.

## Selected results

The earlier and new endpoints are strict upper bounds. The percentage is the relative decrease of the bound, rounded to six significant digits.

| Dimension | Earlier upper bound | New upper bound | Decrease |
|---:|---:|---:|---:|
| 49 | 2.8164384829307E-7 | 2.816430780707203E-7 | 0.000273474% |
| 51 | 1.3700591277309E-7 | 1.370058858577721E-7 | 0.0000196454% |
| 96 | 6.6959895259123E-15 | 6.695637479965450E-15 | 0.00525756% |
| 128 | 3.2423246814554E-20 | 3.178276011322939E-20 | 1.97539% |
| 160 | 1.8475765818279E-25 | 1.405372918005994E-25 | 23.9343% |
| 161 | 1.4256304484760E-25 | 9.877855218624690E-26 | 30.7124% |
| 190 | 1.8713951493391E-30 | 1.131335002377641E-30 | 39.5459% |
| 235 | 9.9020714512E-38 | 2.123983970625002E-38 | 78.5501% |
| 279 | 2.9239057571E-45 | 5.279692453552221E-46 | 81.9430% |

## Proof

Use the Fourier convention with phase $-2\pi i x\cdot y$. For minimum separation $r_0$ put $s_0=2\pi r_0^2$, $s=2\pi|x|^2$ and $v=s/s_0$. Let $L_j$ be the Laguerre polynomial of parameter $n/2-1$ normalized to take value 1 at zero. From the rational entries $z_j$ stored in each file construct

$$
P(s)=\sum_j z_j L_j(s),\qquad H(s)=\sum_j(-1)^j z_j L_j(s).
$$

Then the Fourier transform of $f(x)=e^{-s/2}P(s)$ is $e^{-s/2}H(s)$ in the frequency variable by the Laguerre generating function. All witnesses have $H>0$ on $[0,\infty)$ and $P(0)>0$.

**Cohn–Elkies rows.** When $C=0$, the checker verifies $-P>0$ on $[s_0,\infty)$. These certificates need only the radial polynomials.

**Compact rows.** For $C>0$ we reuse the verified angular kernel from [high](../../high/README.md), [beyond](../../beyond/README.md) or [far](../../far/README.md), according to the dimension. The input hashes are checked against the corresponding results manifests and, where needed, the upstream two-shell certificate. See the [one-shell proof](../../external/alexlegeartis_SpherePackings/research/compact_profiles_20261212/PROOF.md) and [two-shell proof](../../external/alexlegeartis_SpherePackings/research/two_shells_20261225/PROOF.md) in the pinned SpherePackings checkout. These proofs establish a positive semidefinite rooted kernel $K$ with $K(0,0)=C$. The cyclic sum at three distinct centers is nonpositive.

Start with the unscaled angular kernel at the new positive charge $C$. For a new amplitude $t>0$, multiply every nonorigin feature vector by $t$. This preserves the Gram representation and scales every cyclic sum of distinct centers by $t^2$. The new condition on the support $1\le v\le 1+R$ is

$$
f(x)\le -2K(0,x)-K(x,x)
 = \frac C B g(v)(2a_i-b_i g(v)),\qquad g(v)=t e^{-\phi(v-1)} .
$$

Here $B$ is the sum of the angular coefficients and $(a_i,b_i)$ is $(1,1)$ for a short side or $(w_0,k^2)$ for a long side. On a segment of slope $m$ the derivative with respect to $v$ of the right side is $-2Cm g(v)(a_i-b_i g(v))/B$. Arb bounds the residual on each closed segment using the supplied derivative, testing both limits at a split. The checker verifies $-P>0$ on $[s_0(1+R),\infty)$.

In dimension 51 the checker instead uses the [power-profile kernel and exact origin Schur complement](../../high/README.md#dimension-51). The discovery algorithm scales the old origin vector by $X/C_{\rm old}$ and the nonorigin block by $Y/C_{\rm old}$, where $X=Ct$ and $Y=Ct^2$. The Schur expression becomes $X^2/Y$. The checker recomputes it from the supplied vector and block weight, checks the polynomial pair allowance throughout the support and uses the original ray isolation test.

**Summation.** In a periodic packing of number density $\rho$, Poisson summation bounds the mean displacement sum of $f$ from below by $\rho H(0)$. Add the mean rooted Gram sum of $K$ over ordered displacement pairs including zero, using $K=0$ in the Cohn–Elkies rows. This addition is nonnegative. Every distinct triple contributes twice its cyclic sum. Every pair of distinct centers is controlled by the verified pair inequality. Only $P(0)+C$ remains as an upper bound. To pass to arbitrary packings, take a cube of side $L$ and retain the centers at distance at least $r_0/2$ from its boundary. Periodic copies with periods $L$ in each coordinate still have minimum separation $r_0$. The occupied volume lost within the cube is $O(L^{n-1})$, since only a boundary layer of fixed width can change. Dividing by $L^n$ and taking the upper limit proves the same statement for upper densities. For ball windows one can first tile the interior by cubes of side $L$, take the window radius to infinity, and then let $L$ increase. Multiplying by the volume of a ball of radius $r_0/2$ gives

$$
\Delta_n\le\frac{(s_0/8)^{n/2}}{\Gamma(1+n/2)}\frac{P(0)+C}{H(0)}.
$$

The checker encloses this expression in Arb and proves it strictly below the printed decimal. Each comparison with the previous decimal endpoint uses exact rational arithmetic.

### A ray test using rational cuts

The optional cut lists are points at which to split a ray. Their quality affects only runtime. For consecutive endpoints $a<b$ and polynomial $p$ of degree $d$, put $q(u)=p(a+(b-a)u)$ and $q^*(x)=x^d q(1/x)$. Positivity of $q^*(1+x)$ for $x\ge0$, together with $p(a)>0$, proves positivity on $[a,b]$. After the last cut $a$, test $p(a+nx)$ on the positive ray.

For any resulting polynomial $h$, positivity of all coefficients suffices. Otherwise check the two polynomials $h(1+2x)$ and $h^*(1+2x)$ recursively. The first covers arguments at least 1 and the second covers $(0,1]$. At every node the constant and leading coefficients must be strictly positive. All translations and coefficient tests use rigorous balls starting from exact rational inputs. An unresolved interval or excessive recursion depth fails the check. This form of the test is particularly fast with cuts near almost-double roots.

## Discovery

The numerical search serves only to propose rational data. The proof uses none of the numerical optimizer's accuracy assumptions.

[fit.py](fit.py) chooses weighted interpolation points with a hard lower endpoint on the physical side. Up to constants the radial integration weight is $w(s)=s^{n/2-1}e^{-s/2}$. The grid approximately maximizes

$$
\prod_i w(s_i)\prod_{i<j}|s_i-s_j|.
$$

Without a wall the Laguerre zeros of parameter $n-3$ satisfy the stationarity equations. For a binding lower wall the first point is fixed and Newton iteration solves the remaining equations. For a free node $s_i$ the stationarity condition is $\sum_{j\ne i}1/(s_i-s_j)+(n/2-1)/s_i=1/2$. This follows by logarithmic differentiation, and the unconstrained case follows directly from the Laguerre differential equation evaluated at its roots. The combined physical and Fourier evaluation matrices include both origin moments. Random row combinations give a square matrix for an approximate high-precision change of coordinates, then a floating-point QR factorization rescales the columns. Weighted Lagrange interpolation evaluates new inequalities cheaply. Ill-conditioned extrapolations are evaluated directly.

The linear program normalizes $H(0)=1$. On the compact support use variables $X=Ct$ and $Y=Ct^2$ so that the pair allowance is linear. Tangent cuts $C\ge2uX-u^2Y$ approximate $C\ge X^2/Y$ for $Y>0$. After the search recover the charge and amplitude as the exact rationals $X^2/Y$ and $Y/X$. [search.py](search.py) checks the rounded certificates before saving any improvement.

[hermite.py](hermite.py) uses the near-active points of a radial linear program as interpolation nodes. Between two pilot dimensions we interpolate their positions and the contact scale. For odd degree $d$ the square system consists of the Fourier normalization, a slightly negative physical value at contact, and values of the desired sign with vanishing derivatives at $(d-1)/2$ trial double roots. Positive nodes label the physical polynomial and negative nodes the Fourier polynomial evaluated at the absolute value. A high-precision approximate solve gives dyadic Laguerre coefficients. Each candidate must independently pass the full ray proof.

## Replay

Run from the project root using SpherePackings commit `2c4de7105a1fe291f46628212d1147f56e9aba82` in `external/` and python-flint 0.9.0. Assertions must be enabled.

~~~sh
venv/bin/python sprint/a18/check.py
venv/bin/python sprint/a18/check.py --geometry --geometry-through 96 --reuse-51
venv/bin/python sprint/a18/check.py --geometry --reuse-51
venv/bin/python sprint/a18/check.py --geometry 51
~~~

Small regression tests in `venv/bin/python sprint/a18/test_ray.py` exercise the ray proof on strict minima, exact double roots, narrow negative intervals and endpoint failures.

The first command verifies the new radial data, the hashes in the results table and the strict endpoint comparisons, relying on the prior angular results identified by their hashes. The second additionally replays the angular inequalities through dimension 96 except in dimension 51. This is the scope of the attached log, collected in batches. For compact rows above dimension 96 it uses the unchanged angular data in the successful [beyond replay](../../beyond/replay.log) and [far replay](../../far/replay.log). The third command extends the replay to all angular inequalities outside dimension 51. The fourth command repeats the dimension 51 check including its angular proof. The latter uses a 53,227-leaf trace whose prior successful replay appears in [high/replay.log](../../high/replay.log). The checker verifies the hashes of both the frozen kernel and the trace even when using that prior result. It also pins the SHA-256 digest of the baseline file. The four columns of this file are an exact extract of the 231 corresponding rows of `results.csv` at commit `cfdc8e5`. The dimension 51 geometry replay also needs SymPy. None of these commands needs a linear-programming solver. Discovery uses NumPy, SciPy and HiGHS.

### Repeating numerical experiments

Use one thread for HiGHS and BLAS. The compact witnesses use degree 157 and the default search margin, except in dimension 51 where the degree is 149 and the margin is `2e-9`. The following commands try one compact fit and one pure radial fit. The compact search only saves a certificate if it improves the incumbent and passes its radial checks. The pure fit writes its trial output to the ignored `work` directory. Different numerical library versions can give different active sets.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
venv/bin/python sprint/a18/search.py --refine --degree 157 49
venv/bin/python sprint/a18/fit.py 279 319 197 --pure
~~~

The pilot files retain trial node positions, with no evidentiary role. To build such a file after running a pure LP fit, call `hermite.export(n, degree, scale)` from the directory containing the discovery scripts. This selects the near-active local maxima of the normalized constraints. The following command fits a fresh dimension using two stored sets of positions and checks the resulting inequalities. Omitting `--write` leaves the saved certificate unchanged.

~~~sh
venv/bin/python sprint/a18/hermite.py sprint/a18/pilot-235-319.json \
  --second sprint/a18/pilot-190-319.json 203
~~~

The matching takes place separately for physical and Fourier nodes, starting at the smallest radius. For unequal counts the common initial part suffices. For example, the 150D and 190D pilots each have 159 nodes, with opposite imbalances in their physical and Fourier counts. Matching leaves 158 nodes, giving degree 317. The optional `--extra` restores one trial position at a specified signed argument. Dimension 162 uses `--extra 1630`.

For the pure radial rows, dimension 235 uses the degree-415 LP directly with $s_0=168$. The other rows use Hermite fits. The 150D and 190D pilots supply the nodes through dimension 189. The 190D and 235D pilots supply them through dimension 234. Above dimension 235, the two pilots at 235 and 279 of the indicated degree provide the nodes. All pilot roots are trial data. The optional rational cuts in the saved certificates also record the positions used in the fits.

At a trial node $s$, the fit prescribes a small nonzero value of $w(s)P(s)$ or $w(s)H(s)$, taking the weight normalized by $2^{n/2}\Gamma(n/2)$ and imposing the appropriate sign. In the far tail this offset is further multiplied by
$\exp(-\max(0,s-4d-1.3n)/4)$.
This avoids prescribing enormous unweighted values at unusually remote nodes. The imposed zero derivative is that of the polynomial alone. The optimizer uses the identity $sL_j'(s)=j(L_j(s)-L_{j-1}(s))$ in the basis normalized at zero.
