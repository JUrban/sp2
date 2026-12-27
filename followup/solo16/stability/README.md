# Quantitative stability in dimension sixteen

[Seven-page draft](stability.pdf) · [LaTeX source](stability.tex) · [Companion lattice argument](../lattice/lattice.pdf)

For the stronger bounded-displacement result with cutoff 0.029 and the perfect lattice gap through 16.11 see the [new proof](../sparse/README.md).

For unit balls, suppose every center is within 0.01 of some site of a lattice of covolume greater than 8. The proposed bound is the Barnes–Wall density even with vacancies and with no periodicity requirement. Theorem 1 allows displacements of sublinear growth if the change of displacement along every lattice step of length at most 2.1 is at most 0.02. The periodic equality statement requires the occupied labels and the displacements to have a common lattice of periods.

Two further consequences are useful for ongoing work.

* Every perfect lattice of minimum length 2 and covolume at most 16.013 is isometric to Barnes–Wall.
* If the centers are the union of a lattice and its translate by $t$, and twice $t$ is within 0.04 of the lattice, the optimum is Barnes–Wall, uniquely up to isometry.

The proof still assumes a relation to a lattice. General optimality is open. This is a research draft for independent review. The extra arithmetic was checked by two programs from this project.

## Verification

Install the dependencies and run the [lattice checks](../lattice/README.md) first. Use this directory for the commands below. The first pair of programs verifies the additional record e with the same cyclic criterion as in the lattice proof. The second pair checks the modified thresholds, scores and moment estimates.

~~~sh
sha256sum -c INPUTS.sha256
python -B ../rounding/weighted.py e
python -B ../rounding/weighted_cross.py e
python -B check.py
python -B crosscheck.py
~~~

For the optional check of the typeset coefficients install pdftotext and run `python -B tables.py`. The [appendix check](tables.log) matches all 222 integers. See the [first](e.log) and [second](e-cross.log) record checks and [two](check.log) [calculation logs](crosscheck.log).
