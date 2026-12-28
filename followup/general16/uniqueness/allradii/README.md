# A uniform gap at every radius

[Seven-page draft with the full rational tables](allradii.pdf) · [LaTeX](allradii.tex) · [initial plan](plan.md)

In dimension 16 with minimum distance 2, the center density output of [Cohn, de Laat and Salmon, Theorem 1.1](https://arxiv.org/abs/2206.15373) is **at least 0.064** for every choice of truncation radius, including infinity. This is 1.024 times the Barnes–Wall target of 0.0625. It is a limitation of a method. No claim follows here about the density of actual packings.

The [previous obstruction](../ranges/README.md) applies to a wider class of bounds at each fixed radius but has no uniform gap estimate. The new proof uses that the sign on $K(x,y)$ holds separately at one vertex of every triangle. A bound that sums over three vertices, as in the [unrestricted criterion](../../../solo16/universal/criterion.md), needs a different argument.

**Update.** The [symmetric witness](../cyclic/README.md) now gives a 3.2% gap including the cyclic condition in Cohn, de Laat and Salmon, Definition 2.2. The shorter proof here can be read separately.

## Reproduce

From this directory, run the following with assertions enabled.

~~~sh
python3 check.py
python3 audit.py
~~~

The first script only needs Python 3.10+ and the two files [angles.txt](angles.txt) and [levels.txt](levels.txt). The second requires python-flint and uses a separate calculation on the same data. The expected output of the first is in [proof.log](proof.log). The two calculations take a few seconds. No floating-point optimization enters either check. Both use the bound in [Cohn and Triantafillou, Theorem 1.1](https://arxiv.org/abs/1909.04772) for the continuous part of the proof.

* In angles.txt the first column selects shell pairs 11, 12, 22 by the indices 0, 1, 2. Each row gives the rational cosine and the probability multiplied by $10^9$.
* In levels.txt the first line gives the probability $p$ of choosing the two-sphere component. The remaining lines give the radius multiplied by 40 and the new height times the unit ball volume and $10^{16}$. The final height continues to infinity.
* The checks use different formulas for spherical harmonic moments and their tails, different Taylor degrees, enclosures and cutoffs for the Bessel functions, and different polynomial sign checks. The first uses exact rational bounds for $\pi$ and the second uses interval arithmetic for it.

## Main idea

Convert a uniform background with density up to the two-point obstruction into a test against arbitrary positive kernels by integrating an autocorrelation. Mix this with a measure on two spheres satisfying a simultaneous spherical code relaxation in every harmonic degree. Beyond the second sphere by at least two both components can have the full background. Optimize the resulting radial profile so that adding the origin gives a positive Fourier transform. The proof works with arbitrary kernels even if they are discontinuous. It uses finite sampling at slightly expanded positions.
## Optional numerical discovery

Copy [discover.py](discover.py), [extract.py](extract.py), [check.py](check.py) and [audit.py](audit.py) to an empty scratch directory. Run **python discover.py** there with NumPy and SciPy installed, then verify the resulting tables as above. Solver versions and rounding can change the support and the weights. Only the exact checks decide success. The search imposes diagonal dominance in degrees 1 through 35 after scaling by the square roots of the shell masses. The Fourier optimization maximizes slack at sampled frequencies with tail density 0.064001 and radii on a grid with spacing 1/40.
