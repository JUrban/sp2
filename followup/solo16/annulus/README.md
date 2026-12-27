# Two diameters in dimension sixteen

Read [annulus.pdf](annulus.pdf) for the argument and [annulus.tex](annulus.tex) for the source. This is a research draft for independent review. It does not settle unrestricted optimality.

At minimum distance two, all squared distances **below 16** must lie sufficiently close to even integers. There is no condition on larger distances. The allowed error is existential. With zero error, every finite patch has an explicit estimate on the total weight of violations beyond the cutoff. The estimate and the resulting density theorem for zero error are self-contained apart from standard background. The extension to positive error and the equality statement also use [the modular paper](../modular.pdf). The equality families are described there and in [the paper on layers](../layers/layers.pdf).

Run in this directory.

~~~sh
python cross.py
python verify.py
~~~

Both scripts use [coefficients.json](coefficients.json). The first uses Python integers and fractions alone. The second uses python-flint 0.9.0. The expected outputs are [cross.log](cross.log) and [verify.log](verify.log). The checkers cover the numerical comparisons in the proof. Neither is a formal verification of the mathematics.

[search.py](search.py) is optional. Its sampled linear programs suggest the coefficients of the polynomials P and W in the reflection inequality and T in the angular majorant. The last line of [search.log](search.log) reproduces the JSON input with Python 3.12, NumPy 2.5.5 and SciPy 1.18.1. Other solver versions may select different optima. The acceptance tests use the printed integers independently of the search.

The earlier [notes](plan.md) describe the path to the angular argument. The draft supersedes the pilot estimates.
## Correction, 27 December 2026

Use the revised draft. The first PDF had a sign error in the formula for incoming weights in the reflection argument. For a reversed step $s$ at the current origin and $z=s\cdot y/|y|$, the previous origin $js$ has distance $|y-js|$ with square $|y|^2-2jz|y|+4j^2$. The new coefficients and both checkers use this formula, with a tighter radial estimate. The statement of the density bound and the factor 0.83 are unchanged. The additional script `coordinates.py` tests the geometry on actual vectors numerically and is separate from the rigorous checks.

The later [four-distance paper](twelve/twelve.pdf) combines the contact estimates with a signed reflection argument to give a candidate sharp density bound with squared cutoff 12.
