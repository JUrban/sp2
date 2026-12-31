# One distance test on even unimodular grids

[Six-page proof](onepoint.pdf) · [LaTeX](onepoint.tex) · [Plan and correction](plan.md)

Use separation at least two and write $L$ for either even unimodular lattice in dimension sixteen. Consider a packing on $L$ and a single point $t$ with $8t\in L$, $2t\notin L$. Assume that $\sin(\pi|x-t|^2/2)$ has one weak sign over the packing. The point need not be a packing site. The upper fraction of the grid occupied is

* **below $1/20$ on $E_8\oplus E_8$**. On a single copy of $E_8$ the same conclusion holds, even allowing an arbitrary additive constant in the squared distances to the test point.
* **below $1/21$ on $D_{16}^+$**. The two endpoints of the semicircle matter in the checkerboard comparison.

In dimension sixteen these are respectively below 80% and 76.2% of Barnes–Wall density. The result is a statement about one qualifying point and the portion of a packing on the specified grid.

## Exact checks

Run in this directory with assertions enabled. Both [primary](verify8.py) [calculations](verify16.py) use standard Python 3.10 or later. The [independent program](audit.py) also uses NumPy for small integer arrays. It lifts the binary classes to actual vectors and counts the slots of the checkerboard by a subset transform. All comparisons are exact.

~~~sh
set -eo pipefail
python -ISB verify8.py | diff -u verify8.log -
python -ISB verify16.py | diff -u verify16.log -
python -B audit.py | diff -u audit.log -
~~~

The two compressed JSON files are integer certificates. The 5270 weighted inequalities on one factor use only projections and the linear independence of a set of pairwise nonpositive vectors in an open half-space. There is no assumption of equal coefficients in a linear dependence. The checkerboard uses 1729 multiplicity profiles. Its dual inequalities for all nonnegative phase distributions follow from 1,156,782 checks on subsets.

## Discovery

The numerical programs require NumPy and SciPy. Their solutions need not be unique. For a fresh run, keep the checked inputs in place and use temporary outputs.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
work=$(mktemp -d)
python search8.py "$work/eight.json"
python search16.py "$work/sixteen.json.xz"
xz "$work/eight.json"
cp verify8.py verify16.py audit.py "$work"
(cd "$work" && python -ISB verify8.py && python -ISB verify16.py && python -B audit.py)
~~~

The search for one factor selects violated inequalities from a finite pool of directions. In the checkerboard search the variables are the weights of the vacancy phase classes. The mathematical argument uses only the integer instances supplied here.
**[Application to arbitrary quarter squared distances](quarter/README.md)**. The $1/20$ criterion on a subset with even squared distances now works without assuming either particular grid.

**[Improvement on even unimodular grids](coupled/README.md)**. The upper fraction in dimension sixteen is now below $39/800$ under the same sign condition, by coupling the two factors in one exceptional case.
