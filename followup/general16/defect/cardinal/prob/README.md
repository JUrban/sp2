# The modular pair sum and the signed field

[Nine-page proof draft](prob.pdf) · [LaTeX](prob.tex) · [Initial plan](plan.md) · [Signed field](../cardinal.pdf) · [Marked packings](../../color/color.pdf)

An estimate for **arbitrary packings** of minimum separation two in dimension sixteen. Write $V(x)=\sum_{y\in Y}C(x-y)$ with the signed interpolation function and let $B$ be the sum of the normalized modular function $16F$ over distinct ordered pairs in a radius-$R$ ball. It counts positive contributions exactly for squared distances in $(6,8),(10,12),\ldots$ and retains the negative contributions. If $N$ counts centers in the ball, then
$$
 16N + \sum_{j=0}^{32}
        \frac{\binom{32}j}{(40\pi^2)^j}
           \int_{\rm ball} |\nabla^{\otimes j}(V-1)|^2
       \le \operatorname{vol}(\text{ball})+16 B+O(R^{15}) .
$$
No boundary cost on a period torus. This holds also after optimizing the signed cost over vector marks, with $60\pi^2$ replacing $40\pi^2$. The new ingredient is the explicit integral. It is zero on the known periodic even equality patterns. Density greater than the Barnes–Wall value would force the positives to pay for this cost in addition to the negative pairs and the density excess. We have no general means of excluding that.

## What underlies the estimate

* The three transforms from the two modular pairs and the signed interpolation function become completely monotone in squared frequency after dividing out the explicit trigonometric factors. Their inverse Laplace transforms are strictly positive probability densities.
* Theorem 3 gives explicit lower bounds for the ratios of the two modular spectra to the square of the interpolation spectrum. They agree with the ratios in value and slope at the origin and are asymptotic equivalents at infinity, including the leading constant. The derivative estimate is a weaker, local form of that comparison.
* Equation (3.1) identifies the entire difference between the unmarked pair sum and the density term with a norm of the signed field. A universal upper estimate on the positive pairs using only a Fourier comparison would still face the two-point obstruction.

## Verification

Run from this directory using Python 3.10+ and python-flint. The optional numerical diagnostic also uses mpmath.

~~~sh
python -B check.py
python -B check.py --strict
python -B sample.py
~~~

[Checker](check.py) · [Log](check.log) · [Alternate grid](strict.log) · [Numerical test](sample.py) · [Test log](sample.log)

Both interval calculations use the same code. The exact series, normalization of the two expansions, uniform tails, inequalities on Laplace transforms, and moment enclosures are detailed in Sections 5–9. The moment comparison separates the two signs before removing the last exponential within each bin. The diagnostic recomputes 39 distribution and density pairs through direct numerical differentiation of the original theta sums. No proof depends on this last test. All checks are internal. Independent review is needed.
## Sampling as an alternative to the integral

The [sampling estimate](sites/README.md) instead controls the values on an arbitrary two-separated set by an inverse matrix. Evaluating at packing centers gives a nonnegative series involving all lengths of chains and the explicit first charge $\tfrac43\sum(1-V(p))^2$.
