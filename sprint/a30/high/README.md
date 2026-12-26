# Integer audit of high-degree unrestricted sphere-packing bounds

[Checked endpoints](verified.csv) · [Independent verifier](check.py) · [Integer subdivision](dyadic.cpp) · [Original witnesses](../../a56/certificates)

This table covers all 981 dimensions from 280 through 1260. It checks the certificates and results table at a56 commit `9f8ee39`. The full integer proof accepted 14,235,355 finite subintervals, reached a maximum depth of 62 and checked both unbounded tails in every dimension.

For example, the tightened upper endpoint in 1260 dimensions is \(2.45210922577634015535061145072247684\cdot10^{-219}\).

The [a56 Cohn–Elkies construction](../../a56/README.md) passes an independent check using only integers and rational arithmetic. The witnesses apply to all packings of congruent balls. I found no gap in the new batch, truncation or sign logic. This directory also gives a small further improvement without changing the polynomial coefficients.

Each row records three **strict upper bounds** from one radial polynomial. They bound occupied volume fraction.

* The column **a56_upper** reproduces the decimal endpoint in the witness. The earlier reference endpoint **a06_upper** comes from the [a06 table](../../a06/certificates.csv), pinned by its SHA-256 digest.
* **strict_upper** rounds the same Cohn–Elkies expression upward to 36 significant digits. The verifier checks the preceding decimal grid point is no larger than the exact expression. This checks both accuracy and direction of rounding.
* **reduced_upper** uses the smaller contact parameter **reduced_s0**. I prove the physical sign also holds with the start of the ray moved left by \(2^{-45}\). Thus the same witness gives a decrease of more than \(2\cdot 10^{-14}\) relative to **strict_upper**, tested exactly in every row. The same strict relative gain holds comparing the unrounded expressions. This is a minor strengthening of the bounds. It gives no estimate of their distance from the true packing densities.

## Reproduction

Run at repository root with Python 3, G++ and the GMP C++ development files. The independent verification has no other dependencies. I used Python 3.12.3, G++ 13.3 and GMP 6.3.0. Assertions are required. The CPU number below is specific to the audit run.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
taskset -c 17 venv/bin/python sprint/a30/high/test_dyadic.py
taskset -c 17 venv/bin/python sprint/a30/high/check.py --through 1260 > sprint/a30/high/repeat.tmp
diff -u sprint/a30/high/verified.csv sprint/a30/high/repeat.tmp
taskset -c 17 venv/bin/python sprint/a30/high/check.py --match
~~~

The option **--match** defaults to all rows in the published audit table and ignores additional a56 files. A list of positional dimensions selects a subset, with or without **--match**. For example, `check.py --match 280 400 900` checks three table entries. The option **--through** selects a consecutive range starting at 280. The full command rebuilds both polynomial sign proofs. The option **--match** recomputes the identity and density fields and compares the published a56 table if present. It skips the rays. The log records the number of accepted finite subintervals and maximum depth on each ray. Each also has one exact polynomial test on its unbounded part. Rerunning the sign checks should give identical counts. The proof does not read the suggested cut lists.

## Review of the density inequality

Write \(a=n/2,\ s=2\pi |x|^2\), and normalize the Laguerre polynomials of parameter \(a-1\) to \(L_j(0)=1\). For the given integer list \(z_j\) let

\[
 P(s)=\sum_j z_jL_j(s),\qquad H(s)=\sum_j(-1)^jz_jL_j(s).
\]

The Gaussian times \(P\) has Fourier transform the Gaussian times \(H\) for phase \(-2\pi i x\cdot y\), both Gaussians written as \(e^{-s/2}\) in their respective variables. The [generating function and periodic summation argument](../EUCLIDEAN.md#fourier-convention-and-summation) applies with the entire kernel and all neighbor costs zero. In particular, if \(H>0\) on the positive ray including zero, \(P(0)>0\) and \(P<0\) for \(s\ge b>0\), then

\[
 \Delta_n\le R_n(b)=\frac{P(0)}{H(0)}
                 \frac{(b/8)^a}{\Gamma(1+a)}.
\]

Indeed the minimum separation is scaled to \(\sqrt{b/(2\pi)}\). At each nonzero displacement the Gaussian times \(P\) is nonpositive. Averaging the displacement sum per root bounds it above by \(P(0)\), and Poisson summation with nonnegative spectral weights bounds it below by the number density times \(H(0)\). Multiplying by the volume of a ball of half the minimum separation gives the displayed factor. Taking translates of increasingly large cubes, leaving a fixed guard strip and repeating periodically, loses at most a vanishing fraction of volume uniformly in the translate. Tiling a large ball by cubes small relative to its radius gives the same conclusion for upper ball densities. The strict comparison of \(R_n(b)\) itself to a fixed decimal survives passage to the supremum of densities.

A sign proof starting at \(b=s_0-2^{-45}\) implies the original sign at \(s_0\) as well. The exponent \(n/2\) is positive. Both bounds are therefore valid with the same coefficients, with exact ratio \((1-2^{-45}/s_0)^{n/2}\).

## Review of the a56 checker

I checked [verify.py](../../a56/verify.py) including the changes to the earlier [a18 ray test](../../a18/README.md). Write \(Z(t)=\sum z_jt^j\). Since

\[
 L_j(s)=\sum_{k=0}^j {j\choose k}\frac{(-s)^k}{(a)_k},
\]

the two transforms are \(Z(1-t),Z(t-1)\) followed by coefficientwise multiplication by \(1/(a)_k\). The high-precision integer translations and Arb rising-factorial reciprocals implement exactly this normalization. At the origin the sums are respectively \(\sum z_j\) and \(\sum(-1)^jz_j\).

The first Fourier segment starts at zero. On each later batch the original polynomial is retranslated at high precision to a full unit interval before any truncation. For \(0\le x\le1\) the terms of degrees \(j\ge k\) contribute at least \(-x^k\sum_{j\ge k}|c_j|\). The Arb enclosure contains this particular lower polynomial, including the negative sum coefficient. A successful strict interval sign test therefore proves the true sign. The choice of \(k\) need not be justified by an estimate of convergence. Every cut is tested in increasing order and gives coordinates inside the batch. The last infinite interval uses the original polynomial with no truncation.

For \(q\) on a bounded unit interval, the reversed polynomial evaluated at \(1+t\) tests \(q(1/(1+t))\) multiplied by a positive power of \(1+t\). The omitted left endpoint is included in the preceding segment or checked explicitly at the ray start. On an unbounded interval the two recursive changes of coordinates \(1+2t\) and \(1/(1+2t)\) cover the positive ray, and the constant test covers zero. Positive constant and leading coefficients by themselves do not certify a node. Acceptance needs all coefficient signs or both recursive children. The recursion depth limit rejects unresolved cases.

The Hermite interpolation, Newton update, approximate linear solves, sign margin and rounding affect discovery only. In particular the derivative of a normalized Laguerre polynomial obeys \(sL'_j=j(L_j-L_{j-1})\), explaining the odd-parity sign adjustment in [nodes.py](../../a56/nodes.py). None of the discovery assumptions enters the independent proof. The reference table is used for an exact decimal comparison only. Its validity is unnecessary for the new density inequality.

## Integer subdivision

Let \(d\) be the actual degree, \(L\) the least power of two at least \(6d+2n\), and \(D=\prod_{i=0}^{d-1}(n+2i)>0\). The C++ program constructs the two integer polynomials

\[
 D H(LX),\qquad -D P(LX).
\]

It shifts the alternating and ordinary coefficient lists by \(+1\) using nested multiplication, obtaining binomial transforms. In degree \(k\) the multiplier for \(H\) is
\[
 (-1)^k(2L)^k\prod_{i=k}^{d-1}(n+2i).
\]
The multiplier for \(-P\) has the opposite sign. These follow from \(1/(a)_k=2^k/\prod_{i<k}(n+2i)\). Both constant terms are checked against the exact sums.

Shifting by \(+1\) a second time and finding every coefficient positive proves the sign for \(s\ge L\), independently on each ray. The power-of-two choice of \(L\) is a heuristic for obtaining this certificate. A failure is fatal.

For the compact remainder, map each closed interval affinely to a parameter \(0\le x\le1\). Maintain an integer polynomial \(A(x)\) bounded above by a positive multiple of the desired polynomial in that parameter. Initially each of the two integer polynomials above gives equality. The test

\[
 A_0+\sum_{j\ge1}\min(A_j,0)>0
\]

certifies an entire box. Otherwise the checker splits it. Each of the following operations maintains the lower-bound property.

1. Divide the coefficients by a common power of two, rounding each toward minus infinity. The multiplier relating the bound to the target is reduced by the same positive factor. The shift size only controls the amount of information retained. No assumption on cancellation or on a numerical precision threshold is required.
2. Remove trailing coefficients in \(\{-1,0,1\}\), decreasing the constant by one for each removed negative term. This uses \(0\le x^j\le1\) on the current interval.
3. For the left child substitute \(x=y/2\), rounding the resulting coefficients downward. For the right child substitute \(x=(1+y)/2\). If the current degree is \(m\), first multiply coefficient \(j\) by \(2^{m-j}\), shift the whole polynomial by \(+1\) exactly, then divide by \(2^m\) with downward rounding. This treats the children separately. All pruning is in the applicable local interval, before the split or after the child translations.

The two closed children cover their parent. Coordinates use multiples of \(2^{-140}\) in the \(s\) variable. Physical coverage starts at \(\lfloor 2^{140}b\rfloor/2^{140}\le b\). Only intervals whose right endpoints are strictly below that threshold are skipped. The Fourier threshold is zero. Every midpoint is checked for exactness. Depth 140, the work limit and any unresolved sign stop the proof with a failure.

The coefficients, shifts of polynomials, sums and coordinates use GMP integers. Native integers index bounded loops and hold small bit counts. For example, \(d\le4095\), \(n\le100000\), \(\log_2 L\le18\), and input coefficient lengths are at most 65536 bits. A translation increases the maximum coefficient length by at most \(d+1\) bits by the binomial column sums. The initial scaling adds at most \(19d\) bits. Even allowing \(2d+32\) extra bits per subdivision before any rounding, at depth 140 all sizes remain below two million bits. The running shift budget therefore fits signed 32-bit arithmetic. These deliberately loose bounds suffice for the native operations.

## Exact strict endpoints

Use the positive integer origin values \(p=P(0),h=H(0)\). For even \(n\), \(R_n(b)^2=(p/h)^2(b/8)^n/((n/2)!)^2\). For odd \(n\), the corresponding formula is

\[
 R_n(b)^2=(p/h)^2(b/8)^n
          \frac{2^{n+1}}{\pi(1\cdot3\cdots n)^2}.
\]

The identity \(\pi=16\arctan(1/5)-4\arctan(1/239)\) follows by doubling twice to get \(\tan(4\arctan(1/5))=120/119\), then subtracting \(\arctan(1/239)\) to obtain tangent one in the first quadrant. The alternating arctangent series with an even number of terms is a lower bound and with an odd number an upper bound. [check.py](check.py) uses 48 and 49 terms for \(1/5\), 14 and 15 for \(1/239\), interchanging the directions for the subtracted term. Division by these rational bounds in the correct direction brackets the square of the density expression.

After multiplying the upper square by a suitable even power of ten, floor division and the integer square root give a trial decimal. The proof checks the lower and upper squares against adjacent decimal grid points by exact comparison. It also checks the stated improvement at the reduced threshold and the two earlier decimal endpoints. No rounded approximation to \(\Gamma\), \(\pi\), a square root or a density enters acceptance.

## Separate recurrence and replay

In addition to the full integer proof, I checked each Arb polynomial coefficient returned by a56 against an independent three-term recurrence in the 652 dimensions recorded in [crosscheck.log](crosscheck.log). These include every dimension from 280 through 900 and a sample of higher dimensions. This [secondary check](crosscheck.py) uses python-flint 0.9.0. Let \(D_j=\prod_{i<j}(n+2i)\) and \(T_j=D_j L_j\). With \(T_0=1\) and \(T_{-1}=0\), the normalized Laguerre recurrence is

\[
 T_{j+1}=(4j+n-2s)T_j-2j(n+2j-2)T_{j-1}.
\]

The first term gives \(T_1=n-2s\). Each step updates the scaled partial sums by multiplying the previous sum by \(n+2j\) and adding \(z_{j+1}T_{j+1}\) or its parity-signed version. Thus all arithmetic producing the comparison polynomials is integral. I checked the coefficient intervals by converting the lower and upper Arb endpoints to exact rationals, multiplying by \(D_d\) and comparing with those integer coefficients.

The recurrence log records dimension, degree and witness digest. I also ran a56's original Arb ray and endpoint proof on the 583 rows listed in [arb.log](arb.log). The latter log adds the number of pieces accepted by the original verifier on the two rays together before the digest. This replay uses the original threshold and both given lists of cuts. The piece counts agreed with the original [generation log](../../a56/generation.log) in all 583 cases. I checked every dimension, degree and upper endpoint in the 981 generation records and the 14 comparison rows in the original README. The following commands repeat the two supplemental checks with the same coverage.

~~~sh
H=sprint/a30/high
taskset -c 17 venv/bin/python $H/crosscheck.py $(cut -d' ' -f1 $H/crosscheck.log) > $H/cross.tmp
diff -u $H/crosscheck.log $H/cross.tmp
taskset -c 17 venv/bin/python $H/crosscheck.py --rays $(cut -d' ' -f1 $H/arb.log) > $H/arb.tmp
diff -u $H/arb.log $H/arb.tmp
~~~

As an additional check, I substituted **reduced_s0** into the original evaluator in dimensions 280 and 1260. With the original cut lists, Arb also verified both **reduced_upper** endpoints. The main integer verification and the further decrease at the reduced threshold are independent of these secondary tests.
