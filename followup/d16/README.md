# A tighter unrestricted bound in dimension 16

[Two-page note](note.pdf) · [Verification script](check.py) · [Refit script](refit.py)

**26 December 2026.** The new [certificate](refined.json) gives

$$
\Delta_{16}<0.022860998147921.
$$

Here $\Delta_{16}$ denotes the supremum of the volume fraction occupied by disjoint congruent balls in Euclidean 16-space. The argument applies to arbitrary packings. The optimal density remains unknown. The numerical inequalities passed two implementations. The analytic argument is open for independent review.

| Step | Strict upper bound | Evidence |
|---|---:|---|
| Sprint at `fcd7f65` | 0.023275950043737 | [Original witness](../../sprint/a19/bv3/certificates/d16.json) |
| Opus, three degree-18 caps | 0.022866251089497 | [Witness](opus.json) · [Independent replay](record/opus-independent.log) |
| Refine the common shift | 0.022866198889871 | [Witness](common.json) |
| Choose a shift and tangent for each cap | 0.022865379351704 | [Witness](separate.json) |
| Rescale the matrices and use a common shift and tangent | 0.022861743845790 | [Original file format](dropin.json) · [Primary](record/dropin-primary.log) · [Independent](record/dropin-independent.log) |
| Rescale and use separate shifts and tangents | **0.022860998147921** | [Witness](refined.json) · [Primary](record/refined-primary.log) · [Independent](record/refined-independent.log) |

The two rescaled rows use the same three cap data sets. The penultimate row can be used as a direct replacement for the original 16D file in a copy of the sprint. The last row uses the existing weighted-record format supported by the [independent checker](../../sprint/a28/bv3/independent.py). The [primary replay](check.py) calls the original cap checks separately and converts each allowance exactly to unit tangent. All sprint files are unchanged.

## Comparison and attribution

* The [supplied Opus archive](https://drive.google.com/file/d/16O4wBSq-x8oUw_5m3nGx_ErK7onfxBPv/view) has SHA-256 `4920adeb2f21f5ecda0d2a553ad0a00840451446ceb8ded505cdb209b92e1baf`. Its certificate is preserved byte for byte as [opus.json](opus.json). The archive notes describe the multiple-cap construction, stronger projected blocks and improvement of the shift. They suggest trying independent shifts. The subsequent calculations here use the supplied numerical witness. They do not depend on the search logs or a transcript.
* At about 18:25 UTC [Cohn's unrestricted table, reference 38](https://cohn.mit.edu/sphere-packing/#38) cited [J. Urban, Congruent ball packings](https://github.com/JUrban/sp2) in 31 rows, including 16D. All 31 matched the sprint values to the displayed precision. Opus improves the 16D value by 1.760181%. The last row improves it by **1.782750%**, or **0.022972%** relative to Opus.
* Against the [25 December upper bound](https://github.com/alexlegeartis/SpherePackings/blob/f9bbca3fdd4734ee73628494690a8cec1e111622/research/weighted_stars_20261225/BOUNDS.md) of 0.024777733677955 the reduction is 7.735718%. Each percentage is $100(1-U_{\rm new}/U_{\rm old})$. These comparisons refer to stated bounds, without asserting priority.

## Argument

Use minimum center separation one. The [BV3 moment argument](../../sprint/a09/strong/README.md) and its [weighted form](../../sprint/a19/bv3/README.md) give a separate average degree inequality for each cap. For squared distance $v<T=1/(2(1-c))$, set $q=v^{-k}$ and set $q=0$ outside. The corrected inequality with root shift $\lambda$ and tangent $r>1/2$ bounds the mean sum per site of

$$
\frac{q\big(2r-1+\gamma(1-q)\big)}{r^2 N},
\qquad \gamma=\frac{1+\sum_j a_j+(2\lambda-\lambda^2)F(1,1,1)}{N}
$$

by one. Here $N$ is the upward-rounded count bound. To see the role of $r$, put $W=\sum q$ and $V=\sum q(1-q)$ at a vertex. The cyclic triangle and missing-edge checks give $\mathbb E[W^2-NW+N\gamma V]\le0$ over sites. Substitute $W^2\ge 2rNW-r^2N^2$ and divide by $r^2N^2$. The averages are taken over the same sites. Nonnegative linear combinations therefore allow a different $\lambda,r$ in each summand, with no independence assumption between the three graphs.

For verification set $N'=Nr^2/(2r-1)$ and $\gamma'=\gamma/(2r-1)$. The same expression is exactly $q(1+\gamma'(1-q))/N'$. This identity lets the primary replay use the original unit-tangent radial checker. The [packing argument](../../sprint/a09/README.md) then applies with the three costs in the witness.

| Cap $c$ as displayed | Power $k$ | Shift $\lambda$ | Tangent $r$ | Rounded $N$ after rescaling |
|---:|---:|---:|---:|---:|
| 0.625 | 15 | 0.2317572 | 1 | 7355.221639 |
| 0.65 | 15 | 0.2666228 | 0.99791 | 7394.250283 |
| 0.66 | 16 | 0.2434155 | 0.99715 | 7406.907217 |

The last two cutoffs use the exact binary fractions in the files. Each inequality is checked on its own domain with the associated cost. The radial verifier splits at every cutoff.

### A limit on the suggested shifts

For the three original Opus Gram matrices [check.py](check.py) proves the stated shifts are the largest multiples of $10^{-7}$ meeting the positive diagonal test. It checks $f_\lambda(x)=F(x,x,1)+2\lambda F(1,x,x)>0$ on $[-1,c]$. At the next larger multiple it exhibits a negative value, respectively at $0.333835,-0.583466,-0.572831$. Since $f_\lambda$ is affine in $\lambda$, every larger shift fails there too. In particular for the third supplied matrix

$$
-0.170<f_{0.27}(-0.572831)<-0.169.
$$

This corrects the suggested 0.27 in the archive notes. The submitted Opus certificate uses 0.23 and passes. The obstruction applies to this sufficient positivity test on the supplied data.

### Rescaling the two-by-two matrix

Let $B=(b_{ij})$ be the original auxiliary matrix. Put $z=1+2b_{01}+b_{11}$ and $L=\sum a_j+F(1,1,1)$. Increase the trial triple constant to $\rho$ and multiply all $G_k$ and $a_j$ by $s>0$. Choose

$$
b'_{11}=s\rho,\qquad b'_{01}=\frac{s(z-\rho)-1}{2},\qquad
b'_{00}=\frac{(b'_{01})^2}{b'_{11}}+\varepsilon .
$$

In exact arithmetic the pair polynomial scales by $s$. The triple inequality now needs the stronger sign $S+3\rho\le0$. We searched by bracketing the triple sign test and used $\rho/b_{11}=1.0249,1.1870,1.6889$ respectively. For fixed $\rho$ the new count objective before rounding is

$$
1+sL+\frac{(s(z-\rho)-1)^2}{4s\rho}+\varepsilon.
$$

Differentiating gives the minimizing $s=((z-\rho)^2+4\rho L)^{-1/2}$. The sprint already used this minimization when fitting a new cap. The extra gain comes from rechecking how much triple slack each *finished* matrix allows. [refit.py](refit.py) encodes the result in pairs of binary fractions with small guards and refits the radial linear program. Both checkers test the actual rounded matrices and polynomials from scratch.

### Final arithmetic

For the normalized Laguerre coefficients $z_j$ in the file, the zero values are $P(0)=\sum_j z_j$ and $H(0)=\sum_j(-1)^jz_j$. With the radial parameter $s_0$ and costs $C,D_i$, the [exact rational check](check.py) gives

$$
0.0228609981479206957248\le
\frac{(s_0/8)^8(P(0)+C+\sum_iD_i)}{8!\,H(0)}
<0.0228609981479206957249.
$$

This interval measures the certificate value. The sign and positivity checks are needed to bound the packing density.

## Reproduction

Run at the repository root with Python 3.12, python-flint 0.9.0, a C11 compiler and a C++20 compiler. See [the sprint guide](../../sprint/REPRODUCE.md). For a fresh Git checkout unpack the frozen inputs once.

~~~sh
unzip -nq deliverables/replay-inputs.zip
sha256sum --quiet -c deliverables/INPUTS.sha256
python -B followup/d16/check.py --case opus
python -B followup/d16/check.py --case refined
~~~

Omit the case to check all five files, or choose `--method independent` for the separate integer and interval implementation. The recorded runs are in [record/](record/). The checker uses temporary directories and leaves the original certificates alone.

The optional numerical refit uses NumPy 2.5.5, SciPy 1.18.1 and highspy 1.16.1 in the tested environment. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B followup/d16/refit.py` to reconstruct both rescaled files from the supplied Opus data. Floating-point solver results may differ on another machine. The exact and interval replay does not run the solver.
