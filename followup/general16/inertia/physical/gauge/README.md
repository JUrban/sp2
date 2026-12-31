# Quadratic weights in harmonic sampling

The main peak of the high density pair models is very narrow. The earlier wave proof has a substantial penalty even for that small width. This directory tests whether the restriction survives broadening.

## Sampling lemma

Use the notation of [the profile proof](../profilewave.pdf), equations in the proof of its harmonic sampling lemma, with the same $I,q,\delta,r$. On this band one may use
\[
  K_9=8.952,\qquad K_{10}=9.399,\qquad
  K_d\le12.385\quad(5\le d\le192).
\]
The bounds at degrees 9 and 10 in [the previous calculation](../genuine/test_inputs.py) were 237 and 238.

To verify, replace the unit ball in the proof by the weight $(1-y^2/2)_+$ at distance $y$. Its sum over every packing is at most one by the elementary squared-distance sum in [the low frequency note](../levels/levels.pdf). Integrate up to $\sqrt2$, using degrees $0\le i\le22$ in physical space. Include the factor $r$ in $C_{jd}$, so the resulting bound is $h/l^2$. Changes of normalization cancel if made in both the Cauchy estimate and the integral.

In [sampling16.py](sampling16.py), $y=\sqrt2\,u$ gives a volume factor $256$ and the changed moment at order $2a$ is
\[
 16\int_0^1 u^{15+2a}(1-u^2)\,du=\frac{8}{(8+a)(9+a)}.
\]
Use the first 64 Bessel terms. The ratio of successive absolute terms past that truncation is below one half. Each exact spherical coefficient has absolute value at most one, so two truncated series in a product cost at most $\tau(2+\tau)$ if each tail is bounded by $\tau$. The sum of the absolute nonconstant coefficients bounds the polynomial variation for $|x_s|\le 1$. The search over the shift $j$ needs just one successful choice for each $d$. For any $d$ the scalar bound also applies coordinate by coordinate.

Recheck with assertions and python-flint 0.9.0, using the [previous data](../genuine) and [recurrences](../lens).

    python -B sampling16.py | diff -u sampling16.log -

[Log](sampling16.log). Entries are integer thousandths rounded up, followed by the auxiliary degree.
## A spectral concentration bound

[Five-page paper](spread.pdf) · [LaTeX](spread.tex) · [Preceding comparison](../levels/README.md)

At every separation-two packing with number density at most $r=.09487804109699087$, put $b=\rho/r$. Use $\beta$ for the radial diffraction per site with the density atom removed, $s$ for squared frequency and $D=s-2.22443812$. Then

$$
 \int_{|D|\le.015}\big(8105+5925(1-b)-58000D-6500000D^2\big)\,d\beta
       <5328914+L,
$$

where $L$ is the signed integral off the band in equation (1.1). This works for arbitrary packings with the limiting conventions in the paper. The [general density bound](../../../tapered/tapered.pdf) provides the required $r$.

If the peak has mass at least 700.5 and $L\le180000$, the root mean square offset must exceed .003. If the mean offset is at most .00005, it must exceed .006. For comparison, all three positive Fourier pair examples in the preceding note have peak mass above 700.58, absolute mean offset below .000002 and root mean square offset below .000392. Even when the peak is broadened by a factor of fifteen preserving mass and mean within the band, one can change the low frequencies through 1.5 to any nonnegative measure of mass at most $7\cdot10^{-7}$ and the example is still impossible. An open issue is how much the remaining frequencies can change.

### Check the rest of the proof

Run the earlier checks linked above, then

    python -B budget.py | diff -u budget.log -
    python -B peak.py | diff -u peak.log -
    python -B models.py | diff -u models.log -

* [Angular estimate](budget.py) · [log](budget.log). For each of 17 input degrees use the cost of one sampling inequality to pay for all of its output harmonic degrees together. The affine input weights come from a numerical semidefinite test on the first two powers, followed by minimizing the apparent curvature. Only their displayed rational values enter the proof.
* [Quadratic price](peak.py) · [log](peak.log). Uniform polynomial and remainder bounds over the full interval.
* [Models](models.py) · [log](models.log). Uses the full checked spectral integral above 1.5 from the earlier note and removes the two atoms of the peak.
