# A stochastic comparison on the imaginary axis

[Five-page draft](law.pdf) · [TeX](law.tex) · [Interval checker](audit.py) · [Log](audit.log) · [Finer run](strict.log) · [Initial question](plan.md)

Normalize the banded modular function $M=2f/\pi$ to value one at zero. Write $C$ for the [signed cardinal function](../../cardinal.pdf). At every squared radius $4+u\ge4$,
$$
  |C|\le c_*\,\left|\frac{\sin(\pi u/2)}{\pi u/2}\right|\, |M|,
       \qquad 0.263<c_*<0.265 .
$$
The optimal constant is the ratio of slopes at contact. Inequality is strict between the zeros. After dividing out the explicit trigonometric factors, the two expressions are Laplace transforms of probability distributions. Theorem 1 compares their cumulative probabilities at every positive argument.

For a packing in the original bands, meaning squared distances in $[4m,4m+2]$ for $m\ge1$, this proves the [interpolation mean test](../README.md) with extra room. Corollary 2 also gives a signed pair allowance on arbitrary periodic packings. We have no general estimate covering the positive terms.

For the compact interval in the proof, run the following from this directory with python-flint and assertions.

~~~sh
python3 -B audit.py
python3 -B audit.py --strict
~~~

Both runs use monotonicity of the nonsingular angular factor on page four. The calculations cover the compact interval only. Check also the hand estimates at zero and infinity, and the normalization inherited from the earlier papers. Independent review remains needed.
