# How far do four-center tests take the two-shell count?

[Five-page proof](barrier/barrier.pdf) · [LaTeX](barrier/barrier.tex) · [Initial plan](plan.md) · [Earlier tests](../../solo16/four/README.md)

## Answer to the reader's proposed test

With separation two, write $X_4,X_6$ for mean neighbor counts at squared distances four and six. The reference has 4320 and 61440. At weights $(41.599,1)$, **the four-center constraints in the proof allow more than 1.347988 times the reference count**. This holds with real distance indices, full relabeling of all recorded triangles and tetrahedra, and **every harmonic degree**. A different rational witness gives **more than 1.084624 times the reference for every nonzero pair of nonnegative weights**. All displayed digits in these strict lower bounds were checked by exact arithmetic.

This answers a question about a method. Feasible arrays of masses need not be realized by points. These results leave the geometric weighted neighbor bound open. They also leave open the problem of using such a bound to prove density, which requires control of other distances.

## Verify the obstruction

The arrays have finite support. Assign zero at every other index. The tests include common neighbors on the two shells about all marked edges and the whole contact shell at each end of a marked contact. In the scripts this is mode 3. See Section 1 of the paper for the exact equations. All computations are local to the directory.

~~~sh
cd barrier
for s in balanced weighted contact second
do
    python3 -ISB test.py "$s.json" 3
    python3 -B cross.py "$s.json" 3
done
~~~

The [primary checker](barrier/test.py) uses standard Python integer arithmetic. The [second checker](barrier/cross.py) needs python-flint. It integrates the zonal polynomial and uses a different bound for the infinite tail. Assertions must be enabled.

| Data | Result | Recurrence | Integral |
|---|---|---|---|
| [balanced](barrier/balanced.json) | $X_4>4978$, $X_6>66639$ | [log](barrier/balanced.log) | [log](barrier/balanced-cross.log) |
| [weighted](barrier/weighted.json) | ratio above 1.347988 | [log](barrier/weighted.log) | [log](barrier/weighted-cross.log) |
| [contact](barrier/contact.json) | $X_4>6443$ | [log](barrier/contact.log) | [log](barrier/contact-cross.log) |
| [second](barrier/second.json) | $X_4>6243$, $X_6>61440$ | [log](barrier/second.log) | [log](barrier/second-cross.log) |

The four search commands below reproduced these inputs byte for byte. The two checkers reproduced all eight logs from a clean archive at `c0d3cf7`. For the relation to density see the subsequent [fixed-radius gap theorem](../uniqueness/README.md).

## Numerical comparisons

These [experiment logs](experiments/) are exploratory. The finite grids omit admissible distances. The solver tolerances affect the values. Use the exact tests above to draw conclusions about the strength of the continuous relaxation.

The table divides the weighted count at $(41.599,1)$ by its reference value. Each row uses the same squared-distance spacing throughout. Degree 27 is used at the center and degree nine at marked edges.

| Spacing | Center and triangle symmetry | All edges, common neighbors | Add contacts at one endpoint of a contact | Both endpoints |
|---|---:|---:|---:|---:|
| 1 | 1.457062 | 1.387648 | 1.352154 | 1.351973 |
| 1/2 | 1.494412 | 1.423570 | 1.397844 | 1.397713* |
| 1/3 | | | 1.414769 | |
| 1/4 | 1.506054 | 1.461889 | | |
| 1/6 | 1.520017 | 1.491610 | | |
| 1/8 | 1.534327 | | | |
| 1/12 | 1.559069 | | | |

The starred run ended with a solver accuracy warning. Its log shows a line of source changed during the solve. The code used is the script at commit `43050a4`. On the 1/6 grid adding all common-neighbor constraints removes about 5.46% of the excess over one. A coincidental ratio close to the unrestricted density bound at that resolution does not persist on finer grids. At spacing 1/2 the increase from edge degree nine to fifteen in the second numerical column changes 1.423570 to 1.423359.

## Reproduce the search

Use [sample.py](sample.py) from this directory. It imports the recurrence from [shellmix.py](../../solo16/four/shellmix.py). The environment used NumPy 2.5.5, SciPy 1.18.1, CVXPY 1.10.0, Clarabel 0.11.1 and python-flint 0.9.0. Use a single thread for the numerical libraries. With no environment options the squared-distance grid starts at four and no interval above four is excluded. Mode 1 adds common neighbors only. Modes 2 and 3 include contacts at one or both ends of a marked contact. Files named `sM-H-J.log` use the command below with grid frequency M, edge degree H and mode J. A negative H disables marked edges.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B sample.py 2 6 27 -1 41.599 1 1
python3 -B sample.py 2 6 27 9 41.599 1 1
python3 -B sample.py 2 1 27 9 41.599 3 1
~~~

The [original](../../solo16/four/edge_moments.py) results of 1.12712 and 1.09961 with even squared distances below ten were reproduced in [mode 1](experiments/original-1.log) and [mode 2](experiments/original-2.log). For the new script the option `CUT=10` restores this grid. With the new, tighter solver tolerances the answers move to [1.12781](experiments/cut10-1.log) and [1.10013](experiments/cut10-2.log). For the unrestricted tests it is important to allow the other endpoint distance to be strictly between four and six. Merely moving the cutoff in the old script would miss those types.

For the rational arrays, the optional search drops collinearities, omits projected cosines with absolute value above .95, requests slack and rounds to a denominator of ten million. The objectives below are respectively the weighted sum, minimum of the two ratios, contact count, and contact count with a lower bound on the second shell. Recheck all new results. Success in a numerical solve alone is insufficient.

~~~sh
SAVE=/tmp/weighted.json python3 -B sample.py 2 1 32 12 41.599 3 2
SAVE=/tmp/balanced.json python3 -B sample.py 2 1 32 14 -3 3 2
SAVE=/tmp/contact.json python3 -B sample.py 2 1 32 14 -1 3 2
SAVE=/tmp/second.json python3 -B sample.py 2 1 32 14 -4 3 2
~~~
