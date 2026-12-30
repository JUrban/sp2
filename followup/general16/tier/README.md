# An unrestricted upper bound using five short-distance counts

[Seven-page draft](tier.pdf) · [LaTeX](tier.tex) · [Proof of the transfer](criterion.md) · [Underlying inequality](../../solo16/universal/criterion.md) · [Previous bound](../flat/README.md) · [Individual spheres](../angular/soft/shell/README.md) · [Mixed radii](../angular/soft/grouped/README.md)

**For every packing of equal balls in $\mathbb R^{16}$ the upper ball density is at most**

$$
\frac{2314526289602501488366702349}{103218727734258885385446485025}
 < 0.022423511124468.
$$

At minimum distance two, all centers can be assigned disjoint
measurable regions within distance $\sqrt 3$ of their respective centers
of volume greater than **10.4948018754402** each. The two results use
different radial certificates with the same local constraints. These
are internally checked research drafts.

Barnes–Wall has density $\pi^8/(16\,8!)$ and volume 16 per site. This
upper bound is about 1.52456 times that density. The improvement over
the previous unrestricted upper bound is about 0.0216%. Optimality
for general packings is open.

## What changes in the proof

At each center, subtract five nonnegative multiples of the observed
neighbor counts from the local diagonal and add the corresponding
upper allowances to the constant. The following limits apply at each
site, for the squared distances $s$ from the site.

| Score | Limit | Approximate multiplier |
|:---|---:|---:|
| Indicator through $s=4.002$ | 7031 | 0.05953744 |
| Indicator through $s=4.010$ | 7161 | 0.21506719 |
| Indicator through $s=4.040$ | 7670 | $1.67\cdot10^{-9}$ |
| First three groups, weighted | 7220 | 0.21829764 |
| First four groups, weighted | 7244 | 0.10859252 |

The upper endpoints of the successive groups are $4(16384/z)^2$
for $z=16370,16357,16345,16335$. Their scores are $1,.985,.971,.958$.
The group containing the endpoint includes it. Every score vanishes
past the end of its support. The exact multipliers are in
[claim.json](claim.json), key `short_counts`, in units of $10^{-22}$.

The use of short intervals and mixed groups permits counting neighbors
that move slightly off the contact sphere. A cap on exact contacts
alone could be evaded by an arbitrarily small dilation. The proof
uses the full local and Fourier inequalities. None of the five
counts alone implies the stated density bound.

## What has been checked

* The three individual counts and both mixed counts have angular proofs
  with [single-radius](../angular/soft/shell/proof.md) and
  [mixed](../angular/soft/grouped/proof.md) sign checks. Two programs
  compute the integer coefficient arrays, then one C++ subdivision
  program checks their signs.
* The [interval proof](verify.log) and [separate integer replay](crosscheck.log)
  both give $0.022423582872737$ before radial comparison. The input
  SHA-256 is `607abd27eeb2ab26bf3556369ab37aa3daed01e11988bddea8ef31d0c6700a05`.
  Both use the [two-sided trace estimate](../flat/criterion.md) and
  [four-point correction](../diamond/README.md).
* [Rational subdivision](checkrad.log) and [root isolation](cross.log)
  both pass for the density [replacement](z.json) and the [finite
  replacement](finite.json). The latter gives a quotient below
  $0.022423541973633$ and also satisfies the multiplier comparison
  in the [volume argument](../volume/README.md).
* [Regression tests](regression.py) check the added prices including
  discontinuities, and compatibility with inputs without the new terms.
  Verification is internal. The two implementations share the
  mathematical assumptions in each case.

## Reproduction

Use Python 3.10+ with NumPy and python-flint, C11, C++20 with 128-bit
integers and OpenMP, and standard Linux tools. The interval path uses
little-endian IEEE binary64 with gradual underflow and correctly
rounded arithmetic including square root. See the [underlying verifier
notes](../../solo16/universal/README.md).

From the repository root, extract the pinned verifier if necessary
with `unzip -nq deliverables/replay-inputs.zip`. The standalone archive
already includes this dependency. Run from this directory with
assertions enabled.

~~~sh
bash verify.sh 8
~~~

The first argument selects the worker count. Optional second arguments
run just one stage.

| Stage | What it checks |
|:---|:---|
| angles | Both polynomial expansions, all three spheres and all twenty mixed triples |
| constants | Trace and overlap data, four-point table reconstruction, regression tests |
| local | Both implementations on the full domain, including the sorted triangle inequalities |
| radial | Both sign proofs for both replacements, finite multiplier and final quotients |

The full runs are substantial. A successful stage ends with its own
pass marker. To build the standalone copy from a local commit use

~~~sh
python -B ../overlap/bundle.py /tmp/d16-tier.zip tier
~~~

## Optional numerical work

[profile.py](profile.py) compares the sampled multipliers before and after the
five prices. The [output](profile.log) identifies the first two new masses
at squared distances 4.002000000010 and 4.010000000010, just beyond
two cutoffs. The mass at the exact contact remains about 7031 and
would still violate the separate kissing bound of 6999. To reproduce
the table use `python -IB profile.py`. These sampled data enter
only the diagnostic in the paper.

[fit.npz](fit.npz) contains the final sampled problem.
[repeat.sh](repeat.sh) rebuilds the optimizer with [this patch](fit.patch).
The [repeated last solve](repeat.log) reproduced the integer local input
byte for byte here. The numerical stages require additional solver
dependencies and can depend on the machine. None are needed for
verification.

~~~sh
bash repeat.sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B splice.py .
~~~

Use `ALL=1 bash repeat.sh` for a longer search starting at the previous
fit. The [search record](fit.log) and logs of checks serve different
purposes. A good sampled objective is only a way to find an input
for verification.
