# Can the sites share a projection with prescribed diagonal?

**[Six-page proof](translates.pdf) · [LaTeX](translates.tex)**

Suppose a packing with number density above $a^d$ exists in
$\mathbb C^d$. For upper bounds one can take a generic packing
with large cubic periods $L$ and integral $aL^2$. Theorem 1
gives an orthogonal projection $B$ indexed by the sites,
with constant diagonal $p=a^d/\delta$ for number density $\delta$.
The construction uses theta functions and a real optimization
in one variable per site in a period cell.

* At each site $x$ use the weights $|B_{xy}|^2/p$. They sum to
  one, give $p$ to the site itself, and average every holomorphic
  polynomial exactly to its value at $x$.
* For oriented differences sampled this way, the averaged real
  covariance is exactly $I/(2\pi a)$. The Fourier transform of
  their probability law is at least that of the centered Gaussian
  with this covariance. A logarithmic inequality on the relative
  positions of two subspaces is exact for small shifts.
* The projection has additional structure. Formula (1.1) couples
  every two rows. In (7.2), the signed symplectic area sum for
  every pair equals half its squared distance times its squared
  entry. In (7.3) Bessel's inequality is used in each of two
  complementary spaces.

**Limitation.** The linear inequalities from Section 6, using the
averaged covariance, Fourier comparison and separation, give
exactly the strength of ordinary linear programming when varying
$a$. In particular the second moment calculation alone gives
the Blichfeldt bound. The paper does not derive a better upper
bound from the matrix identities.

## Reproduction and review

The proof is analytic. Review the exceptional set in Lemma 2
including singular zeros, the signs of the phases in (2.3), the
factor two in the real covariance calculation, and the conjugate
argument in the polarized determinant.

For supplementary numerical tests use Python with NumPy. Both
programs check tolerances internally. The last digits are
platform dependent.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B check.py
python -B two.py
~~~

[First test](check.py) · [Log](check.log) ·
[Two complex coordinates](two.py) · [Log](two.log).
In one complex dimension the coefficient tests of the area
formula are within $10^{-17}$ in the recorded run. With two
complex dimensions the largest error in the degree-one theta
test falls from $1.8\cdot10^{-4}$ to $1.3\cdot10^{-8}$ under
grid refinement. The examples test the identities independently of
the separation hypothesis. The larger test used about 1.7 GiB.

[Plan](plan.md) · [Spectral test](../kernel/README.md)
## A pointwise estimate that looks false

[Code](nearest.py) · [Log](nearest.log). Test the guess that
$|B_{xy}|^2/p^2\le\exp(-\pi a|x-y|^2)$ even just at a pair of
minimum distance. The three plane lists give ratios from 1.0018 to
1.0037, persisting with the grid increased from 16 to 137. They
are numerical counterexamples to guide the next tests. This uses
small squared arguments and says little by itself about the range
of arguments useful for packing in greater dimension.
