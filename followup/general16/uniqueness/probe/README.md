# Can an allocation rule out the three-point witness?

[Ten-page proof](probe.pdf) · [LaTeX](probe.tex) · [Plan](plan.md) · [Replay](replay.py) · [Full log](replay.log)

**Yes for the original witness.** Take any real test field obtained by summing translates of a Schwartz function over a stationary packing and subtracting the mean. Allocate volume around each center with weight $(1-\lvert x\rvert^2/2)_+$. The sum of the weights at any location is at most one by separation. The mean square of the field integrated against these weights cannot exceed its full spatial mean square, with corresponding normalization. This gives an upper bound on a sum of squares around a typical center. It uses only pair and triangle statistics.

The [original data](../cyclic/README.md) passed positive kernel tests centered at each point, with full compensation between vertices allowed. They violate this new inequality by a factor above 1.065 for the single smooth function
$$
   (4\lvert x\rvert^4-33\lvert x\rvert^2+56)e^{-\lvert x\rvert^2}.
$$
The violation exceeds 1.495 for another radial function with $1<2\pi\lvert\xi\rvert<8$ on its Fourier support. These are factors in the **test**, with no direct interpretation as density ratios.

**A second set of data** keeps the entire pair distribution, including center density above $129/2000=1.032/16$. It passes the earlier checks and a family of projections of the new inequality onto centered radial neighbor counts at distances below 3.2. Theorem 2 allows arbitrary test fields of the indicated form, spatially varying coefficients on those counts, and even every allocation profile $0\le h\le1$ of mass at most 16. The inequality holds with a factor 0.83 on its right.

The projected tests discard the conditional mean, angular information, and counts at greater distances. The proof leaves the full inequality open for the second model. Both models contradict the [determinant bound](../minor/README.md) for actual configurations. Nothing here proves or disproves the sharp packing bound.

## Reproduce

Run with Python 3.10 or later and python-flint. Keep assertions enabled.

~~~sh
python replay.py
python replay.py --earlier --workers 4
~~~

The second command includes the first and needs NumPy. It also checks the previous determinant test and all three previous scalar and operator programs with both sets of data in temporary directories. It reads the sibling directories cyclic, allradii and minor. All new checks run with two sets of parameters.

* [gauss.py](gauss.py) integrates directly in physical space. It uses angular moments and the divergence theorem.
* [moment.py](moment.py) integrates in frequency. It computes the moments by a recurrence in squared distance.
* [upper.py](upper.py) uses the same moment routine to verify a single matrix inequality for [adjusted.txt](adjusted.txt). Read pages 8–10 of the paper for the reductions and error estimates.

## Optional search

[search.py](search.py) uses NumPy, SciPy, CVXPY and Clarabel. Run from a scratch directory. The first fit uses a fixed allocation and constant coefficients for the seven counts. The second uses a broader frequency weight and a factor of two for slack. Both runs also target radial test functions in a small Gaussian polynomial space. The optimizations need only supply suggestions. There can be solver accuracy warnings. The two fits reproduced the integer data in adjusted.txt here, with dependence on the order of floating point operations. Replays use only the saved integers, never the numerical optimizer or its estimates.
