# The lift to dimension 24 and its obstructions

[Research draft](lift.pdf) · [LaTeX](lift.tex) · [Exact two-shell enumeration](strain.py) · [Output](strain.log) · [Independent count](cross.py) · [Output](cross.log)

* **Two positive semidefinite tests** on the centers in each finite patch with two distance thresholds suffice for the sharp density bound in dimension sixteen. The proof uses the [sharp dimension-24 function](https://arxiv.org/abs/1603.06518) and the quadratic space $E_8/2E_8$. A trace estimate forces any periodic equality case passing the tests to be a lattice.
* **Averaging before the tests** allows a family of nonlattice packings at the conjectured optimum. A valence argument gives uniqueness of the radial splitting at equality. A sparse periodic simplex already defeats universal feasibility.
* **The weaker scalar inequality** in Section 8 would still give the bound. Section 9 disproves the inequality even among lattices approaching equality and gives a nonlattice family as well. The weight jumps at squared length six.
* **Continuity alone is insufficient.** Section 10 disproves the proposed taper of the jump. Any bound that charges nonnegative costs per neighbor at the two shortest shells must respect a joint constraint on their rates of increase. A deformation contracts 8880 vectors on the second shell and preserves separation. The proposed rates give an exact first-order excess of $1/52$.

Run from this directory

~~~sh
python -B strain.py
python -B cross.py
~~~

The first uses only the Python standard library. The second uses NumPy, reads the matrix directly from the paper and obtains the two shells independently by combining projections onto eight coordinates.

## Numerical discovery

These calculations play no role in the proofs. In [experiments](experiments/) the [24-dimensional function](experiments/cmv.py) uses the expansions in Sections 2–4 of Cohn, Kumar, Miller, Radchenko and Viazovska. It evaluates at squared radii using the theta coefficients through a finite power, a Gauss quadrature below parameter one and integrated series above it. For the lifted alternatives the shell averages are from the theta series of $E_8$. The [stretch test](experiments/bwstretch.py) uses a spline for each alternative separately, and enumerates vectors by the length of their projection onto a coordinate block. Sampled diagonal stretches initially gave positive values or numerical zero. Decreasing a squared length across six exposes a discontinuity.

[The directional search](experiments/press.py) optimizes a symmetric matrix of trace one subject to the 2160 contact line inequalities. Repeated linear programs use the negative part of the second-shell derivatives from the preceding solution. The example in the paper was found with seed 2 and the first start. The script saves the best numerical matrix and log data. Its output can depend on the LP solver. There is no claim of global maximization.

~~~sh
cd experiments
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -B cmv.py
python -B bwstretch.py
python -B press.py 2 1
~~~
