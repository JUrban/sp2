# Radial Cohn–Elkies certificates in dimensions 280–1260

[Strict upper bounds](results.csv) · [Integer witnesses](certificates/) · [Standalone verifier](verify.py) · [Independent integer audit](../a30/high/README.md)

All 981 certificates improve the corresponding strict decimal endpoint in [a06](../a06/certificates.csv). The ratio of the earlier to the new bound ranges from 4.13678 in dimension 280 to 11.45049 in dimension 1031. These are upper bounds for the fraction of Euclidean space covered by equal balls in a packing.

| Dimension | Degree | Earlier bound | New bound | Earlier / new |
|---:|---:|---:|---:|---:|
| 280 | 639 | 1.45984670389E-45 | 3.528947613349813E-46 | 4.1368 |
| 400 | 639 | 2.32396867694E-66 | 4.281095019716586E-67 | 5.4284 |
| 512 | 639 | 6.32662219850E-86 | 9.358233460617901E-87 | 6.7605 |
| 600 | 799 | 2.15286544977E-101 | 2.779010008593523E-102 | 7.7469 |
| 700 | 799 | 5.17773974460E-119 | 5.891867504443421E-120 | 8.7879 |
| 800 | 799 | 1.02966322922E-136 | 1.191648782588242E-137 | 8.6407 |
| 900 | 799 | 2.17935809154E-154 | 2.425447688986661E-155 | 8.9854 |
| 1000 | 959 | 4.12560631809E-172 | 3.670616890550225E-173 | 11.2395 |
| 1024 | 959 | 2.28099950934E-176 | 2.010845236408773E-177 | 11.3435 |
| 1031 | 959 | 1.31686748010E-177 | 1.150053798953934E-178 | 11.4505 |
| 1080 | 959 | 2.30734901741E-186 | 2.323814547320590E-187 | 9.9291 |
| 1160 | 959 | 1.42598412450E-200 | 1.576078193425284E-201 | 9.0477 |
| 1200 | 1119 | 1.12172091138E-207 | 1.100766445509152E-208 | 10.1904 |
| 1260 | 1119 | 2.38117315493E-218 | 2.452109225776392E-219 | 9.7107 |

Each witness passed the standalone verifier’s mathematical checks before being saved. The verifier needs python-flint, the certificates, both CSV files and the Python standard library. The numerical search has no role in the proof.

## Proof

Use Fourier phase $-2\pi i x\cdot y$. Put $a=n/2$, $s=2\pi|x|^2$ and let $L_j$ denote the Laguerre polynomial of parameter $a-1$ normalized to take value 1 at zero. A certificate gives integer coefficients $z_j$ and a positive rational threshold $s_0$. Write

$$P(s)=\sum_j z_j L_j(s),\qquad H(s)=\sum_j(-1)^j z_j L_j(s).$$

The Fourier transform of $e^{-s/2}P(s)$ is $e^{-s/2}H(s)$ in the frequency variable. Indeed the generating function for $(a)_jL_j(s)/j!$ multiplied by the Gaussian is
$(1-t)^{-a}\exp[-\pi |x|^2(1+t)/(1-t)]$. Fourier transformation near $t=0$ replaces $t$ by $-t$. Here $(a)_j$ is the rising factorial.

The checker proves $P(0)>0$, $H>0$ on $[0,\infty)$ and $-P>0$ on $[s_0,\infty)$. Scale the minimum separation to $r=\sqrt{s_0/(2\pi)}$. For a periodic packing of number density $\rho$, Poisson summation of the Gaussian times $P$ over all ordered differences, averaged per center, gives at least $\rho H(0)$. Each frequency contributes the nonnegative Fourier transform times a nonnegative squared modulus, and the zero frequency gives the displayed lower bound. On the physical side only the diagonal terms can be positive, so this sum is at most $P(0)$. Passing from periodic packings to general packings costs a vanishing boundary fraction. In each cube of side $L$ remove centers within $r/2$ of its boundary, then repeat periodically. The affected volume of the original packing in the cube is $O(L^{n-1})$. For spherical averaging windows first tile their interiors by cubes, take the radius to infinity and then let $L$ grow. Multiplying the number density by the volume of a ball of radius $r/2$ yields

$$\Delta_n\le\frac{(s_0/8)^a}{\Gamma(a+1)}\frac{P(0)}{H(0)}.$$

The verifier encloses this expression in Arb and proves it strictly below the printed decimal. It checks the comparison of decimal upper bounds using exact rationals.

## Checking the polynomials

For $Z(t)=\sum_j z_j t^j$, construct $Z(1-t)$ and $Z(t-1)$ over the integers. Divide their coefficients at degree $k$ by $(a)_k$ with Arb enclosures. This gives $P$ and $H$ by the explicit expansion
$L_j(s)=\sum_{k=0}^j \binom{j}{k}(-s)^k/(a)_k$.

The interval positivity proof uses the [a18 ray test](../a18/README.md). Cuts are arbitrary rational hints. Given consecutive endpoints $u<v$ and polynomial $p$, set $q(t)=p(u+(v-u)t)$. If $q^*(1+x)$ is positive for all $x\ge0$, with $q^*(x)=x^d q(1/x)$, then $p$ is positive on $(u,v]$. The start point is checked separately. For the final ray we test $p(u+x)$. Each auxiliary ray polynomial $h$ with strictly positive coefficients passes. Otherwise the checker requires positive constant and leading coefficients, then recurses on $h(1+2x)$ and $h^*(1+2x)$. These cover $[1,\infty)$ and $(0,1]$. A failed coefficient test or excessive recursion depth rejects the certificate. For speed we first translate $p$ to the start of a batch of intervals at high precision, and translate within the batch at reduced precision. Both stages preserve Arb enclosures.

For each batch of intervals with endpoints $b<c$, write $p(b+(c-b)t)=\sum_j c_j t^j$. On $0\le t\le1$ it suffices to check a lower polynomial of much smaller degree. Indeed
$$\sum_{j\ge k} c_j t^j\ge -t^k\sum_{j\ge k}|c_j|.$$
The checker may replace the whole tail with this single lower term. The replacement is only used within the batch. The unbounded final ray always uses the original polynomial.

## Finding candidate witnesses

The pilot LP in [pilot.py](pilot.py) adapts [a18's fit routine](../a18/fit.py) to the new reference densities and degrees. The contact threshold and the nearly active constraints supply proposed positions. Points of positive sign refer to the physical polynomial and those of negative sign to its Fourier partner, evaluated at the absolute value. [search.py](search.py) interpolates the positions between pilots using [a18's matching](../a18/hermite.py). [nodes.py](nodes.py) then solves the Hermite system with one Fourier normalization, one physical contact value and a value and derivative at each proposed double root. The imposed values are displaced slightly into the required sign. Dyadic rounding and clearing the common denominator give integer coefficients.

An optional refinement needs no new linear program. Write $M$ for the square Hermite matrix with rows for $H(0)$, contact, and then pairs of rows $g(u)B(u),g(u)B'(u)$ where $B$ is a row of normalized Laguerre evaluations including the appropriate signs. The weight $g(u)$ is proportional to $u^{n/2-1}e^{-u/2}$. Solve $M^T y=\mathbf 1$ to express $P(0)$ in this basis. Ideally the derivative multipliers vanish. If the two multipliers for a node are $v,w$, put $\lambda=v-wg'/g$. Its contribution is
$$
v g B + w g B' = \lambda g B + w(g B)'.
$$
This is the linearization of a single weighted evaluation with multiplier $\lambda$ at $u+w/\lambda$. [refine.py](refine.py) shifts each node by this amount with a cap, recomputes the multipliers and repeats. The trial positions have no role in the proof beyond providing cuts. No claim of numerical convergence or optimality is needed.

## Verification

Run the following commands at the project root using python-flint 0.9.0. Assertions must be enabled. The last command checks a single dimension. For serial replay omit the `--jobs` argument.

~~~sh
venv/bin/python sprint/a56/test_verify.py
venv/bin/python sprint/a56/verify.py --jobs 4
venv/bin/python sprint/a56/verify.py 900
~~~

Each CSV row gives dimension, strict upper bound, [earlier strict endpoint](../a06/certificates.csv), the ratio of earlier to new endpoint rounded to ten significant digits, degree, and the witness SHA-256 digest. The ratio measures the change in the upper bound. It gives no comparison with the actual packing density.

## Repeating the search

The [generation log](generation.log) collects the successful search lines matching the final dimensions, degrees and endpoints. The fields after `PASS` give dimension, degree, endpoint, estimated new-to-earlier ratio, total ray leaves and elapsed seconds for the checks. The [separate replay log](replay.log) covers 22 selected rows using the standalone verifier.

The search also needs NumPy, SciPy, HiGHS and the upstream Python modules imported by [a18](../a18/README.md). Run from the project root with `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`. The pilots and rounded certificates are retained because search can vary between numerical library versions.

| Degree | Pilot dimension | Initial threshold | Source |
|---:|---:|---:|:---|
| 639 | 280 | 198 | LP |
| 639 | 400 | 277 | LP |
| 639 | 560 | 381 | Four Newton steps from 400 and 720 |
| 639 | 720 | 485 | LP |
| 799 | 580 | 394 | LP |
| 797 | 740 | 500 | Five Newton steps from 580 and 900 |
| 799 | 900 | 606 | LP |

An LP pilot is generated with, for example, `venv/bin/python sprint/a56/pilot.py 280 639 198`. It overwrites the corresponding pilot JSON file. For Newton refinement use the following commands. Add `--write` to replace the saved trials.

~~~sh
venv/bin/python sprint/a56/refine.py 560 639 400 720 --precision 256
venv/bin/python sprint/a56/refine.py 740 799 580 900 --steps 5
~~~

The two LP pilots at degree 799 have different counts of Fourier and physical nodes. Their matched initial portions give degree 797 for the pilot at dimension 740. A single extra point on the longer side of the other pilot restores degree 799 in the final fits. The following commands reproduce the fits through dimension 900. With `--write`, only witnesses improving the current stored endpoint are written.

~~~sh
venv/bin/python sprint/a56/search.py 639 280 400 $(seq 280 399) --precision 256
venv/bin/python sprint/a56/search.py 639 400 720 400
venv/bin/python sprint/a56/search.py 639 400 560 $(seq 401 560) --precision 256
venv/bin/python sprint/a56/search.py 639 560 720 $(seq 561 579) --precision 256
venv/bin/python sprint/a56/search.py 799 580 740 $(seq 580 739) --extra-second 4166 --bits 192
venv/bin/python sprint/a56/search.py 799 740 900 $(seq 740 899) --extra-first -4125 --bits 128
venv/bin/python sprint/a56/search.py 799 740 900 900 --extra-first -4125
~~~

### Extrapolating the root families above dimension 900

The pilots at $(n,d)=(720,639)$ and $(900,799)$ have the same $n/(d+1)=9/8$. The higher-degree fits in [transfer.py](transfer.py) need no further LP. For each pilot form two increasing arrays, one with the contact threshold and all physical nodes, and one with all Fourier arguments. On each side separately identify the indices of an array of length $L$ with the equally spaced points $i/(L-1)$ of $[0,1]$.

To predict at dimension $N=4.5m$ with degree $4m-1$, put $w=(m-160)/40$. With $X$ and $Y$ the corresponding arrays of the two pilots, the target length is $(1-w)|X|+w|Y|$ for the choices $m=240,280$. Evaluate both arrays on this new grid by shape-preserving cubic Hermite interpolation and take $(1-w)X+wY$ pointwise. This extrapolates the length and the positions together.

We move these nodes to a nearby dimension $n$ using a second estimate, this time of the displacements at fixed degree. Let $A,B,C$ be the corresponding arrays in degree 639 at dimensions 400, 560 and 720. They have equal lengths. For $r=N/720$ and $u=(n-N)/(160r)$ form

$$D=r\left(u(C-B)+\frac{u(u+1)}2(C-2B+A)\right).$$

Interpolate $D$ onto the predicted grid by the same cubic rule. Add the result to the predicted positions, with the linear correction $(1-t)(c(n-N)-D(0))$ at normalized index $t$. Here $c=0.65$ on the physical side and $c=0.648$ on the Fourier side. These coefficients approximate the observed rate of motion near contact. In particular the leftmost node now moves by $c(n-N)$. Every part of this node prediction is heuristic. The rational polynomials are independently checked in full.

~~~sh
venv/bin/python sprint/a56/transfer.py 240 $(seq 901 1079)
venv/bin/python sprint/a56/transfer.py 240 1080 --bits 96
venv/bin/python sprint/a56/transfer.py 240 $(seq 1081 1160)
venv/bin/python sprint/a56/transfer.py 280 $(seq 1161 1259)
venv/bin/python sprint/a56/transfer.py 280 1260 --precision 448
~~~
