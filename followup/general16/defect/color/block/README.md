# Arbitrary extra sites around a structured subset

[Eight-page paper](block.pdf) · [LaTeX](block.tex) · [Input](data.json) · [Checker](check.py) · [Original plan](plan.md)

In a ball of radius $R$ in **any** unit-ball packing in dimension sixteen, select $m$ centers and let $u$ count all other centers. The bound is
$$
                 16(m+\eta u)\le \mathrm{vol}(B_R)+O(R^{15}).
$$
The selection can change with the ball. There are no restrictions on interactions with the $u$ other centers beyond separation two.

* If the selected centers have even squared distances, take $\eta=1/4$.
* If they belong to a translate of any integral lattice, take $\eta=1/6$.
* If each selected center carries the 4320 Barnes–Wall contacts anywhere in the packing, take $\eta=1/20$. This uses the [two elementary compatibility lemmas](../../../localcell/first/first.pdf) and improves the payment to 0.8 volume units per extra site.
* Theorem 2 gives the interval versions and includes all five [short-edge tests](../cross/README.md) with their deletion options. In particular at cutoff six a subset whose mean weighted degree is at most 4220 earns full weight, with every other center earning $1/53$.

These are uniform finite-window estimates with a surface error. They do not force the existence of a large selection with any of the stated properties. The unrestricted problem is open.

## Argument and replay

Page 3 gives the matrix argument. The estimate on the selected sites is on the first diagonal. The off-diagonal Fourier entry can have simple zeros where the first entry has double zeros. The second diagonal does not need these zeros. Both additional physical entries are strictly negative at all allowed distances. Testing against uniform Lebesgue measure on the ball in the first component gives the result.

Run these from this directory using Python and python-flint. Both verification runs use the same analytic reduction. No numerical fitting is required.

~~~sh
python -B ../cross/audit.py --strict
python -B check.py
python -B check.py --strict
~~~

[Scalar checks](previous.log) · [Matrix checks](check.log) · [Changed subdivision, Taylor order, precision and quadrature](strict.log). The inputs to review first are the analytic [modular inequalities](../README.md), the lower estimate on page 4 and the signs and normalizations of the Fourier formulas on page 5. Pages 6–8 specify the verification. The checker uses the scalar definitions and two interval routines from [audit.py](../cross/audit.py).

Optional checks with NumPy and SciPy use the direct [Bessel integral test](radial.py) and the [numerical fitting program](fit.py). The first compares two integrations in double precision for all eight rows. The second reconstructs candidate JSON using linear programs. In this environment a fresh run reproduced all 312 stored integers byte for byte. Numerical choices can depend on the machine.

~~~sh
OPENBLAS_NUM_THREADS=1 python -B radial.py
OPENBLAS_NUM_THREADS=1 python -B fit.py > /tmp/extra-sites.json
cmp data.json /tmp/extra-sites.json
~~~

[Numerical comparisons](radial.log) · [Refit log](fit.log).
