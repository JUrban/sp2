# Packing by rows without periods

[Seven-page proof](rows16.pdf) · [LaTeX](rows16.tex) · [Weighted estimate](../roots/README.md) · [Initial question and experiments](plan.md)

For a packing in eight plus eight dimensions, require integer squared distances only on the vertical projection initially. At each vertical position take its horizontal points and the horizontal points at unit vertical steps. One of the following tests suffices, chosen separately at each position.

* All these points are on a copy of $E=E_8/\sqrt2$. After one shift, every position on the neighboring rows has odd squared norm or is zero modulo $2E$. The current row's own residues are arbitrary.
* The same grid condition holds and the neighboring rows together use at most eight residues modulo $2E$. With no horizontal repetitions among them, twelve suffice.
* All the horizontal positions under consideration lie on a copy of $E_8$.
* There are no neighboring rows at unit distance.

Then the number density at separation two is at most $1/16$, sharp. There is no common orientation required among the horizontal tests and no periods are needed. Section 4 gives a finite graph criterion for other sets of residues. Proposition 2 allows positive excess at some positions if compensated in the weighted average.

The new geometric input is an elementary trace inequality. It gives the precise factor of two between two kinds of shell positions. A vector-valued use of a positive root operator handles the complementary even case. The finite calculations used in the proof are those of the [weighted estimate](../roots/README.md), with two standard-library implementations. No solver is required.

The [odd-position spectral experiment](odd.py) and [outer-shell relaxation](joint.py) are independent numerical diagnostics. Run with the environment below for the two logs. The latter requires CVXPY and SciPy in addition to NumPy.

~~~sh
export OPENBLAS_NUM_THREADS=1
PYTHONPATH=../torus python3 -B odd.py
PYTHONPATH=../../outer python3 -B joint.py
~~~

Neither experiment is used as a proof. A mixed set of labels need not pass the residue test and these arguments do not give general optimality.
