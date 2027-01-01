# The reader's class star and its equality law

[Four-page proof](shelllaw.pdf) · [LaTeX source](shelllaw.tex) · [Plan](plan.md)

Conjecture S of the third January 1 memo fails. Eight inner sites and 400 outer sites have weight **33/32**, as in the earlier [two-shell paper](../../sparsegrid/mixed/README.md). Two inner and 481 outer sites already suffice. Averaging over the symmetries from [Lemma 6 of the wall paper](../walls/walls.pdf#page=4) rules out any sharp weighted window of squared radius at most three. This does not rule out a redistribution, or larger windows.

**Every shell at every vacancy.** Let $X$ be any periodic packing of center density $1/16$ in the reciprocal grid $G$ with all squared distances even. Count sites $m_j$ at squared distance $j$ from any grid vacancy. Then
$$
 \frac{m_2}{32}+\frac{m_3}{512}=1,\qquad
 m_4=120m_2,\qquad m_5=36m_3.
$$
The *entire* theta series is the convex combination of the two Barnes–Wall coset types in the proportions $m_2/32,m_3/512$. Thus the reader's proposed test on all known periodic even examples succeeds at every vacancy for any calibrated radial window. It cannot certify validity elsewhere. In particular this covers the rotated stacks and the example with no density-one base. The signed band kernel needed here is [Theorem 3 in the banded paper](../../../solo16/modular.pdf).

**Beyond the grid.** The interpolation lemma matches just five data of a theta series and its Poisson transform. For an even optimum as above, any probe with integral squared distances, including one off the grid, satisfies $512m_0+116m_1+16m_2+m_3=512$. This explains the coefficient 116 that appeared on the two-layer product grid.

**Later results.** [The array theorem](radius/scan/README.md) sharpens the necessary contact fraction to 315/848 with a fifth shell. [The complementary masks](radius/scan/split/README.md) exclude all tests through radius two without a fifth shell. The earlier necessary tests are recorded below.

**Next windows.** For arbitrary sharp nonnegative radial weights through squared norm five, calibrated as in equation (3.1), at least $3915/14176$ of the total unit charge at an occupied Barnes–Wall site must come from the contact shell. With no fifth shell the fraction is at least $45/152$. These restrictions leave an open region. The [earlier numerical Fourier trial](../../sparsegrid/kiss/search/README.md) considered the same two-parameter weights for a different test.

## Replay

The proof uses elementary theta transformations. In this directory with Python 3.10 or later, the two checks below verify the initial counts and the enlarged counterexamples with integers. Rebuild the PDF with two passes of pdflatex.

~~~sh
python3 -ISB series.py | diff -u series.log -
python3 -ISB examples.py | diff -u examples.log -
~~~

The other two scripts describe discovery. The [Fourier test](fourier.cpp) first found the identity by checking normalized classes from the [two-translate paper](../rotated/README.md). Build with a C++20 compiler and run with standard input from the sibling file `../rotated/orbits.log`. The [exploratory growth script](grow.py) uses NumPy and the earlier two-shell generators. Give it a scratch directory as its sole argument. It counts candidates at squared length four, before enforcing all constraints between those candidates. Neither exploration is needed to verify the proofs.
