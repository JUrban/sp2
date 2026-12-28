# How many deleted balls must touch?

[Seven-page draft](edgecost.pdf) · [LaTeX](edgecost.tex) · [Plan](plan.md) · [Reference geometry](../replace.pdf)

Remove balls from Barnes–Wall to make room for a finite packing of $n$ unit balls at new positions. The deleted balls must include at least $100.35n$ **unordered touching pairs**. This works at every size and for every periodic packing of number density $1/16$ in $D_{16}^+$ or $E_8\oplus E_8$. Nothing is assumed about the arithmetic of the insertions.

Two consequences for infinite packings are on pages 1–2.

* The sharp density bound holds when deleted sites in a fixed reference have at most 200.7 deleted contact neighbors on average, in the precise asymptotic sense on page 1.
* Mark a reference site if it has no new center within 0.001. If each marked site has at most 200 marked contact neighbors, the sharp bound holds. In the counting inequality there is a further loss of at least $7/2007$ for every site with no center within $1/2$.

Neither condition is known to follow from density. Page 7 gives a limit of 480 on the ordered-pair coefficient with this particular use of a midpoint weight, versus 4320 needed to conclude from the maximum degree alone.

## Verification

From this directory with the parent directory in place, the following use Python's standard library. The projections use [weight.py](../weight.py) and [kernel.py](../kernel.py) for exact arithmetic. Keep assertions enabled.

~~~sh
python -ISB check.py | diff - check.log
python -ISB project_edge.py | diff - project.log
python -ISB project_edge.py --short | diff - short/check.log
~~~

[check.py](check.py) reads [factors.json](factors.json) and checks 15 positive definite matrices, the scalar costs, and 6428 Bernstein coefficients. The two runs of [project_edge.py](project_edge.py) check [37 rows](moments.txt) for the full radius and [48 rows](short/moments.txt) for the smaller radius. Both give a lower bound of 806 with the same polynomial.

An independent [audit.py](audit.py) uses python-flint, checks all three inputs, and shares no proof code with those programs. It uses exact interpolation over the boxes and counts real roots for the one-variable projection tests.

~~~sh
python audit.py | diff - audit.log
~~~

The optional [semidefinite search](search/README.md) regenerates the pair of systems from numerical input matrices. To regenerate the two projection tables with SciPy, use one BLAS thread and run the following. Numerical search is optional.

~~~sh
python project_edge.py --find | diff - moments.txt
python project_edge.py --find --short | diff - short/moments.txt
~~~

These checks cover the finite computations in the draft. The mathematical arguments still need independent review.
