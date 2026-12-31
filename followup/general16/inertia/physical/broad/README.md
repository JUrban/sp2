# Which spectral changes defeat the wider test?

[Wave paper](../profilewave.pdf) · [Earlier witness on these same nodes](../lens/undo.log) · [General bound](../../../tapered/README.md)

Consider spectra with a unit atom at zero at normalized density $b=1$. Write $m_+$ for the rest. The model from the paper has 716 positive nodes at squared frequencies in $(0,32.4185)$ with masses specified by [model.txt](../lens/model.txt). Compare other positive spectra using the moments

$$
 \int s^j e^{-\pi^2s/2}\,dm_+(s).
$$

The following two statements isolate the effect of fixing those locations. This is a question about necessary conditions on intensities. Realizability, the full equations of the optimization and the general density problem are separate questions.

**Theorem.** On the same 716 positive locations, even allowing zero weights, no assignment with the same moments $j=0,\ldots,79$ as the model can be packing data. The same holds for the limits in Section 6 of the paper. If positive locations may change then there is a positive 42-node measure matching even the moments $j=0,\ldots,83$ that satisfies both the old and new wave inequalities.

One can add any common tail above squared frequency 32.42, with finite moments as needed, to all the data in this statement.

## First assertion

In [equation (4.4)](../profilewave.pdf) enlarge the interval to $[q-.2,q+.2]$ and take the smooth cutoff equal to one for $|s-q|\le.199$. Use $\delta=.0461$, total degree cutoff $L=70$, angular degrees through 190 and 258 exponential terms in place of 224. Keep the four physical kernels, all other spatial and spectral functions, constants, and the same recipes for the sampling, pivot and cost calculations. In particular evaluate the reference moments $h_i$ on the original list with the wider wave and then fix them.

The physical check is unchanged. For the other steps the identical bounds on the omitted terms hold. The code checks the shifts, tail and absolute series and bounds the total angular penalty on the model by $57M$ in place of $49M$. In the proof of Lemma 5 use the new $K_d$ integers computed by the same rule, including $K_0=23373$ for the scalar bound. No numerical estimate from that lemma is needed in place of the recomputation.

At $b=1$ the new test has the form $c+\int Y\,dm_+$. Its formula in [robust.py](robust.py) is obtained by collecting terms in (4.4). The unit atom cancels the explicit corrections to the integrals. The program also compares with the direct sum used in the paper. The coefficients in [minor.json](minor.json) specify
$$
 P(s)=\sum_{j=0}^{79} c_j L_j^7(\pi^2s)/\binom{7+j}{7},
$$
where $L_j^7$ is the associated Laguerre polynomial. They are read as exact decimal rationals. At each of the 716 nodes the program checks

$$
  e^{-\pi^2s/2}P(s)<Y(s).
$$

The [checked value](robust.log) of $c+\int e^{-\pi^2s/2}P(s)\,dm_+$ on the model exceeds **189000**, and that value is fixed by the 80 moments. This contradicts the wave inequality for every proposed assignment. Even a decrease of 189000 in the displayed polynomial integral can be allowed.

## Second assertion

Form the finite positive measure $d\nu(s)=e^{-\pi^2s/2}dm_+(s)$ on the listed nodes and take its monic orthogonal polynomial $p$ of degree 42. The Hankel system for the lower coefficients is positive definite since a nonzero polynomial of degree at most 41 cannot vanish at all 716 nodes. The [quadrature check](escape.py) encloses all 42 roots in disjoint subintervals of $(0,31)$. The [initial guesses](roots.txt) are only used to find those intervals. Sign changes at their endpoints certify them.

For a root $x$ put $\ell_x(s)=p(s)/((s-x)p'(x))$. Use the mass
$$
 e^{\pi^2 x/2}\int\ell_x\,d\nu
$$
at $x$. To prove exactness, divide any polynomial of degree at most 83 by $p$. Orthogonality cancels the integral of the multiple of $p$ since the quotient has degree at most 41. Interpolation gives the integral of the remainder of degree at most 41. This proves matching of all 84 moments. Applied to $\ell_x^2$ it also gives $\int\ell_x\,d\nu=\int\ell_x^2\,d\nu>0$.

After adding back the common unit atom, the resulting spectrum gives an affine value below **−2000000** in each test. See the [wide](escape.log) and [narrow](narrow.log) interval calculations. Thus neither test, nor any nonnegative combination of these two and tests passed by the common moment vector, yields the same exclusion with arbitrary support.

## Replay

Run each command as a fresh process, with python-flint 0.9.0. The sibling directory [lens](../lens) is required.

    python -B ../lens/physical.py
    python -B robust.py
    python -B escape.py
    python -B escape.py --narrow
