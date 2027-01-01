# Can extra phases lower the cost of a domain wall?

[Seven-page proof](walls.pdf) · [LaTeX source](walls.tex) · [Independent integer check](check.py) · [Log](check.log) · [Initial plan](plan.md)

The result concerns the grid reciprocal to Barnes–Wall. We use the reader's integral scale of minimum squared separation eight and the 256 translates of one reference lattice inside this grid. We measure the number of missing sites per tangential area, converted to a width. An interface must agree with the prescribed phases outside some slab of finite but arbitrary thickness. Its geometry within the slab can be arbitrary.

* **Two or three phases.** In any direction, the minimum lost width is the largest projection of a forbidden offset between the two prescribed end phases. A flat wall is optimal even if a third phase is allowed. In every widest-layer direction this proves the reader's full table. Without intermediate phases, Proposition 7 also gives a linear stability bound allowing all periodic switches with no density loss.
* **Four phases in a hyperbolic plane.** Local inequalities on sixteen positions give the sharp density bound and guarantee at least half the two-phase price for singular end difference and at least $5/12$ for nonsingular. Under a tie for the dominant axis the first of these bounds improves to the full price. Each formula charges pairs at some positions and returns the charge at others. This is the first test here of a transport depending on joint occupancies on overlapping windows.
* **A cheaper wall.** For one nonsingular direction the exact two-phase price is three layers. A transition with one row of free columns costs at least $13/5$ layers, attained. A four-row example costs $11/5$. The minimum over all thicknesses lies in $[5/4,11/5]$. All these claims refer to the specified four phases. No positive lower bound for unrestricted transitions among all 256 phases follows.

## Checks and discovery

The proof can be read independently. For a finite check of the short inequalities and constructions, run `python -ISB check.py | diff -u check.log -` with Python 3.10 or later. This checks all 65,536 subsets, including 231 independent ones. It also checks the translation cancellations, moment coefficients for both directions, five-cycle and the displacement lists. Rebuild the PDF with two passes of `pdflatex walls.tex`.

Section 6 of the paper describes the search abstractly. The [numerical discovery script](dual.py) starts from four copies of the cube. It solves the dual and simplifies a solution. The [result](dual.log) lists each nonzero coefficient followed by the indices in its monomial. The two sets of four polynomials simplify to the two formulas on page 5. The proof uses the formulas directly.

A [larger numerical test](windows.py) also compares windows in other orientations. The [last objective](windows.log) for the nonsingular case, about 2.6474 in units of scalar product with the end displacement, would give a coefficient about 0.441 if certified. This is only a solver value. The proved coefficient is $5/12$. The two exploratory scripts use SciPy, NumPy and the HiGHS solver.
