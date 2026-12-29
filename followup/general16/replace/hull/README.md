# Confinement for any number of changes

[Six-page proof](hull.pdf) · [TeX](hull.tex) · [First plan](plan.md) · [Earlier finite-count theorem](../README.md)

Let $X$ be Barnes–Wall at minimum distance two or any periodic reference with the same density and even squared distances. Let $x$ be any point outside $X$ and $\delta$ its distance to $X$. The old centers at squared distance **strictly below** $4-\delta/100$ from $x$ have a convex hull containing the closed ball of radius $\delta/100$ about $x$ in its interior.

* Every genuine new center must be inside the hull of the removed centers within two, with that margin. There is no limit on how many centers change.
* The removed centers within two must span more than 0.03 in every direction. If they fit into a slab that thin around each insertion and the retained centers move by at most $\eta<1/400$, each inserted center is within $400\eta$ of a distinct deleted site. These packings have upper number density at most $1/16$, also for infinite changes.
* The proof puts no restrictions on where one might try to insert a center. It does use a full reference to define the displaced sites. Confinement alone gives no counting bound on replacements with a thick interior.

## How to check it

The arithmetic uses the [data file](data.jsonl), one line per parameter rectangle. In order, the two commands below use python-flint and the Python 3.12 standard library. The second accepts an optional process count. Assertions must be enabled.

~~~sh
python -B check.py
python3 -IS independent.py 8
~~~

[First program](check.py) · [domain construction](cover.py) · [first output](check.log) · [second program](independent.py) · [second output](independent.log)

The first checks 1,212,600 signs on trapezoids and the Laplacians of the harmonic basis. The second reconstructs the polynomials via closed formulas and bisects rectangles without using the trapezoids. It visits 4,033,743 rectangles. An exploratory replay using a weaker bound on the perpendicular component of the unit direction was inconclusive. The final replay uses the maximum on the given angular interval, as in the proof. No certificate coefficients changed.

The parts requiring mathematical review are the [modular description](../../../solo16/modular.pdf) and [covering argument](../../../solo16/stars/stars.pdf) for the references, the shell relations in Lemma 3 and the reduction to the planar domains. Neither implementation certifies those steps.

For an optional refit use the numerical [search program](search.py) with NumPy and SciPy. Set the numerical libraries to one thread per process.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B search.py 8 /tmp/refit.jsonl
cmp data.jsonl /tmp/refit.jsonl
~~~

The refit reproduced the stored data in the research environment. Solver versions may change the output. The proof uses no floating-point results.
