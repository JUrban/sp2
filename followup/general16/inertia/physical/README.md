**[A new example passes the comparisons below](floor/README.md)** · [Nine-page proof](floor/background.pdf). It has a small continuous spectral background and represents a density above the current general packing bound. The obstruction includes every radial packing gauge on the enlarged band and the unit-ball and Blichfeldt gauges at all frequencies.

**[Wider frequency band](arc/README.md)** · [Full proof](arc/wider.pdf) · [Earlier obstruction](gaps/README.md) · [Peak concentration](gauge/README.md). A common inequality now handles all four examples in this series, even with arbitrary changes on five intervals subject to explicit costs. Use `bash arc/verify.sh --all` for the whole replay.

**[A revised inequality controls perturbations across a whole interval](levels/README.md)**. The example escaping the two tests below is now excluded even with arbitrary replacement of up to $10^{-5}$ in low spectral mass.

# Gaussian polynomial tests beyond the ordinary pair conditions

**[Two inequalities and their limits](onepair.pdf)** · [Source](onepair.tex) · [First test](genuine/README.md) · [Second test](filtered/README.md) · [Earlier check on the model](continuum/README.md)

Each inequality uses one polynomial times a Gaussian in squared frequency. Both reject an explicit positive Fourier pair at number density .09484. Another pair at the same density passes both even after optimizing the two amplitudes in the wave test. Run `bash verify_pairs.sh` here for all checks in the new paper. The density problem remains open.

# A wave inequality and a perturbation that preserves 80 moments

**[Proof draft](profilewave.pdf)** · [Source](profilewave.tex) · [Earlier spectrum with fewer atoms](../thick/limits/README.md) · [Numerical density problem](../../tapered/README.md)
**[Follow-up on changing the locations](broad/README.md)**. A wider wave rules out every redistribution with the same 80 moments on the same 716 nodes. A quadrature with 42 new nodes matches 84 moments and passes both tests.


**What it rules out.** The approximate dual of the current numerical density calculation suggests [716 positive intensities](lens/model.txt) at low frequencies, with number density $r=0.09487804109699087$. Take these decimal inputs exactly. No packing can have these intensities, even allowing arbitrary intensities above the cutoff and even in limits of growing windows or mixtures. The test only uses squared frequencies through 32.42. Its affine value is positive by more than 673000, in the units of equation (4.4). The proof uses all the listed masses. The earlier separation test needed idealized gaps to give a useful numerical margin.

**How the proof works.** Start with a wave supported near squared frequency 2.2244. Estimate an integral of its square in two ways. The estimate from below uses angular harmonics with a sampling inequality on separated sites. The estimate from above needs control even of rare peaks of the wave. We clip the wave twice and compare it with a fixed radial profile in the disjoint balls. Four Fourier pairs give both spatial bounds and affine estimates of the errors. The test is linear in measured intensities after adding a constant and a linear density term.

**Why this has not yet improved the general density bound.** There is another positive spectrum on the same nodes satisfying the test. The sum of absolute changes to the masses is below one eighth. The two spectra agree exactly against *every* polynomial of degree at most 79 times $\exp(-\pi^2s/2)$ in squared frequency $s$. These are the radial frequency moments in the numerical fit. The perturbation comes from [rational steps](lens/steps.json) and exact Lagrange interpolation. Neither spectrum is asserted to be feasible for every constraint of the infinite problem. In particular there is no packing construction here.

## Verification

Run the following inside `lens` with assertions enabled and python-flint 0.9.0. No external files or optimizer are needed.

    python -B physical.py
    python -B score.py
    python -B undo.py

* [Physical envelopes](lens/physical.py) and [log](lens/physical.log) check all distances using interval arithmetic, disjoint ball gauges and Gaussian tails.
* [Score](lens/score.py) and [log](lens/score.log) use [sampling](lens/sampling.py), the [radial series](lens/origin.py) and the [angular estimate](lens/angular.py). The tests use the full spectral errors after clipping, including a bound to infinity. See [derivation](score.md) for a failed preliminary attempt.
* [Perturbation](lens/undo.py) and [log](lens/undo.log) use the identical affine test with both spectra. The first clipping error grows from .00761 to .01572, enough to reverse the comparison in conjunction with the other changes.
* All three logs reproduced from the Git archive of 5f028f59 in a clean directory. The dispersion bounds, normalization and physical inputs use [common.py](lens/common.py) and [kernels.json](lens/kernels.json). The only floating conversions in the checks are for display.

The optional [search for gauge weights](lens/findweights.py) uses SciPy. [Input conversion](lens/prepare.py) uses NumPy, the three saved coefficient arrays in [search](search) and [the numerical spectrum extraction](../spectrum.py) from the larger research tree. These files explain where some inputs came from. The proofs use the decimal inputs directly.
