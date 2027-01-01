# Large-order tests on E8

[Thirteen-page proof](circle.pdf) · [LaTeX](circle.tex) · [Exact rerun](check.sh) · [First ideas](plan.md)

* **Theorem 1 in dimension sixteen.** Suppose a packing of unit balls has an even-distance subset of mass at least 14.48. Here even means all pairwise squared distances are even integers and mass is 256 times upper uniform center density. If a point sees that subset under either common sign of the sine of half pi times squared distance, then it is on a fixed rational grid. The choice of sign may vary with the point. All such points together have pairwise squared distances of reduced denominator below $2^{128}$. This lowers the threshold for rationality to 90.5% of Barnes–Wall. At 97.5% the [earlier result](../../README.md) already gives integrality.
* **Theorem 2 in dimension eight.** A subset of $E_8$ with minimum distance two occupies at most $1/16$ of the lattice. Under the semicircle constraint in the paper with a single character of order at least 65,536, including infinite order, this drops strictly below $0.905/16$. An additive phase is allowed. No periodicity of the subset is needed.
* Neither statement proves unrestricted optimality. A main application to try is the [one-shift reduction](../../../digits/graph/quarter/README.md). If there is a residual exterior shift, the main group has mass above 15.982 and occupies at most half of each phase class up to a tiny error. A guarantee that one can remove at most three units of mass from its periodic completion to leave even squared distances would now suffice to force a common rational grid.

## Exact checks

Run `bash check.sh` with Python 3.9 or later. These files use standard-library integer or rational arithmetic.

* [arithmetic.py](arithmetic.py) · [log](arithmetic.log) independently expands the root moments and verifies the arithmetic of the determinant and order thresholds.
* [long.py](long.py) · [log](long.log) checks the long-shift simplex by bisections. Pairing large and small projections, sometimes using one of two binary linear functionals, gives 27 extra units of charge on occupied sites up to endpoint corrections.
* [verify.py](verify.py) · [log](verify.log) checks the 26 arrays in [weights.json](weights.json) for short shifts. This includes all projected root and coverage inequalities on continuous intervals.

For discovery, [collect.py](collect.py) and [solve.py](solve.py) use NumPy and SciPy, with a ten-process pool in the first script. [collect.log](collect.log) records the numerical optima in interval order. The other scripts are exploratory. Set PYTHONPATH to include the parent directory for these experiments. For [chamber.cpp](chamber.cpp), use the output of the function chamber_inputs in [cover.py](cover.py) as standard input and run with arguments 38, 0.72 and 3. See [chamber.log](chamber.log). The exact subdivision makes its own tie choices.

All arguments remain research drafts for independent review.
