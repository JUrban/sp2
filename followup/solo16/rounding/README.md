# Candidate proof of the lattice packing theorem in dimension sixteen

**Research draft for checking.** Among all lattices in $\mathbb R^{16}$, the Barnes–Wall lattice is the unique densest packing lattice up to similarity. The proposed density is
\[
 \Delta_{16}^{\rm lat}=\frac{\pi^8}{8!\,16}.
\]
The case of arbitrary packings remains open. Here are the argument, coefficients and proof checks. The main new components are the cyclic sum over triangles of unequal lengths and a passage from approximately integral pairings to one even quadratic form.

## Structure of the argument

Take a densest lattice $L$ normalized to minimum squared length four. Such a lattice exists by Mahler compactness, by rescaling a minimizing sequence of bounded covolume to unit covolume. Its shortest vectors determine the metric, as shown at the end of the [rounding lemma](lemma.md). Barnes–Wall has covolume 16 in this normalization, so $D=\operatorname{covol}(L)\le16$.

1. The [cyclic bound](../cyclic/README.md) shows that $D>15.95$ for these lattices. It uses no gap at the shortest length. Indeed $\pi^8/(8!\,15.95)>0.014743902978020$.
2. The four tests below give the hypotheses (1) of the [rounding lemma](lemma.md). Hence $L$ is even.
3. For an even lattice the proof in Sections 7 and 8 of [the earlier paper](../five/five.pdf) applies verbatim. It needs only [one additional polynomial](../even.json) and its [short verifier](../even_check.py). In brief, for an even lattice $M$ with $r(M)$ vectors of squared length two the polynomial gives $\operatorname{covol}(M)(1+r(M)/32)>\sqrt{255}$. Applied to $L$, it forces the integer $D^2$ to equal 256. The discriminant group gives an even index-two extension. Its 32 roots are a full orthogonal frame. The binary code of the extension in these coordinates is the length-16 first order Reed–Muller code, and coordinate sign changes identify the index-two sublattice without roots. This gives exactly Barnes–Wall. The cited sections contain the details, including the converse construction.

This proves the assertion subject to the mathematical and computational checks in this draft.

## Four tests using the same triangles

Use the notation of the [rounding lemma](lemma.md). Apply the [cyclic argument](../cyclic/argument.md) to $L/2$, of minimum one. Write $r=s_x=|x|^2/4$, $s=s_y=|y|^2/4$ for the squared lengths after scaling. The smaller output of the pair has squared length $a$ and the original absolute inner product is $d=|x\cdot y|=2(r+s-a)$. Put
\[
 W(r)=(1-(r-1)/h)_+,\qquad h=3/16,\qquad
 T(q)=\frac{q(q-1)(q-4)}{4096}-\frac1{3072}.
\]
The polynomial $T(16t^2)$ is exactly $\sum_{j=2,4,6}\alpha_j P_j(t)$, verified in [projection.py](projection.py). In particular $T(16)=2159/3072$ and $Z=\sum_{x,y}w_xw_y T((x\cdot y)^2/(rs))$. The taper $(2-r)$ in $V(r)$, angular blocks, width $\tau=29/100$, class weights and radial basis are as in the cyclic bound. Use the separate coefficient lists below. In each list divide z, b, G and price by scale. Write $\lambda$ for the resulting price. Each $\lambda$ is positive.

In (2) of the cyclic argument replace $J(r)$ by $J(r)+\lambda L(r)$. In (3) and each of the three summands in (4) replace $A(r,s,a)$ by $A(r,s,a)+\lambda U(r,s,a)$. Use the following functions.

| Record | $L(r)$ | $U(r,s,a)$ | Quantity bounded |
|---|---|---|---|
| [n](n.json) | $-W(r)$ | 0 | $-n$ |
| [r](r.json) | $W(r)(r-1)$ | 0 | $R$ |
| [e](e.json) | 0 | $U_0$ | $E-E_{\rm diag}$ |
| [z](z.json) | $6000 W(r)^2 T(16)$ | $U_{6000}$ | $E-E_{\rm diag}+6000 Z$ |

Here
\[
 U_\kappa=2 W(r)W(s)\big[1-\cos(2\pi d)+\kappa T(d^2/(rs))\big].
\]
The factor two converts from unordered to ordered pairs. The diagonal $E_{\rm diag}$ is common to the last two estimates and obeys
\[
 E_{\rm diag}=\sum_x w_x^2(1-\cos(8\pi u_x))
 \le32\pi^2\sum_x w_x^2 u_x^2\le32\pi^2(h/4)R<100
\]
once $R\le9/2$, since $w_x u_x\le h/4$. Denote the entry in the last column by $S$. The sum of $L$ over short lines and $U$ over unordered pairs of distinct short lines is $S$ since the weights vanish above $1+h$. The positive-semidefinite inequality (1) of the cyclic argument is unchanged. The entire sum of additional terms is $\lambda S$ and appears on the left of the class budget. Poisson summation on $L/2$ bounds the original Gaussian sum below by $(\pi/2)^8 Q(0)/D$. Thus
\[
 S\ \le\ \frac{N}{\lambda}
 \left(P(0)+B+\frac{g}{2N}-\frac{(\pi/2)^8}{16}Q(0)\right),\qquad N=65535.
\]
Exact checks put these right sides below $-2138.923,\ 3.382,\ 188960.522,\ 282309.827$ respectively. Even allowing 100 in each energy test, these are sufficient for (1) of the rounding lemma.

## Reproduction

From this directory with NumPy and python-flint run

~~~sh
python -B ../cyclic/verify.py
python -B weighted.py
python -B projection.py
python -B shift.py
python -B ../even_check.py
~~~

[weighted.py](weighted.py) also accepts any of n, r, e, z as arguments. The outputs were recorded separately for [n](n.log), [r](r.log), [e](e.log) and [z](z.log). Search software is unnecessary for verification.

The arithmetic follows the [cyclic verification guide](../cyclic/README.md) with these changes.

* Split the radial interval at $1+h$. For the pair condition (3) check the regions where both inputs are below this threshold and where at least one is above, using symmetry. Clear denominators as before. In the first region $0\le d\le 4h$. An upper Taylor bound for $1-\cos(2\pi d)$ through degree 26 suffices. The series remainder after this positive term is nonpositive by alternation. Outside the active region of $W(r)W(s)$ there is no extra charge.
* In the triangle check, $1+h$ is a grid boundary. The additional pair terms are polynomials after clearing $(rsa)^6$ and replacing the cosine cost by an upper bound. On a cell with $d=d_0+(3/16)v$, $|v|\le1$, use a Taylor polynomial through degree 14 in $v$. Reduce $d_0$ modulo one to $[-1/2,1/2]$. For the center coefficients compute sine and cosine to degree 32 at $2\pi_0 d_0$, $\pi_0=3.14159265358979$. The error in the degree-14 polynomial including truncation, rounding each coefficient down in absolute value to multiples of $10^{-18}$, and the change in $\pi$, is below $10^{-10}$. The check uses $(3\pi_0/8)^{15}/15!$ for the Taylor remainder and $4\cdot4^{33}/33!$ for the center errors. The degree-26 bound likewise includes rational allowances. The value used for $\pi$ is certified with Machin's identity.
* The extra rounded Bernstein array in (4) has magnitude strictly below $2^{60}$. With up to four such arrays, their sums have magnitude strictly below $2^{62}$ and the required pairwise differences and sums fit signed 64-bit arithmetic. Subdivision uses downward rounding throughout.
## Second arithmetic verification

I implemented a second set of checks and ran them on every record. For this path also install SymPy and run

~~~sh
python -B ../cyclic/cross.py
python -B weighted_cross.py
python -B estimates_cross.py
python -B ../even_cross.py
~~~

[weighted_cross.py](weighted_cross.py) uses the explicit Laguerre coefficients, Schur complements, a binomial formula for the spherical harmonics, and exact rational substitutions throughout. It uses a partition at the twelfths plus one additional breakpoint at $19/16$, giving 455 boxes. It approximates the cosine after translating the argument by a nearby multiple of $1/2$ and accounting for its sign. It uses degree 22 for a lower cosine polynomial and degree 20 for an upper one, on arguments of magnitude at most $\pi$. The allowance $10^{-12}$ covers coefficient rounding to multiples of $10^{-16}$ and the use of rational $\pi$ with error less than $10^{-14}$. See the logs for [n](n-cross.log), [r](r-cross.log), [e](e-cross.log) and [z](z-cross.log).

[estimates_cross.py](estimates_cross.py) uses the standard library only. It starts with an explicit triangular matrix for the projections, verifies it against the binomial formula, and checks all the polynomial estimates directly with rational substitutions. It also checks the shifted and unshifted Poisson data, using exponential enclosures on the physical side. See the [projection and shift record](estimates-cross.log) and [even-lattice record](even-cross.log). These are independent implementations of the computations with the same mathematical argument and coefficients. They do not replace independent review of the proof.
