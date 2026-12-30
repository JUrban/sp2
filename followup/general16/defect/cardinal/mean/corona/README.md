# Testing the positive partition as a fractional volume

[Four-page proof](corona.pdf) · [LaTeX](corona.tex) · [Plan](plan.md) · [288-center theorem](../../../../angular/bases/README.md)

The [positive kernel](../README.md) sums to one on every translate of Barnes–Wall. Could the same sum be at most one everywhere on any packing? **No for any $a$ from $3/5$ to the positivity threshold.** The same set of 588480 points violates it at every such parameter. At the threshold the sum already exceeds 1.172 at the centroid of the 288 points alone. All four blocks give over 1.203. The maximum over positions is monotone in the parameter by positive convolution.

The observation point here is in a gap. This leaves the actual autocorrelation and logarithmic tests at a packing center open. It also leaves all parameters below $3/5$ open. These are restrictions on a proposed proof strategy.

## Reproduce

~~~sh
python3 -ISB shells.py | diff -u shells.log -
python3 -B test_weight.py | diff -u test.log -
python3 -B test_weight.py --strict | diff -u strict.log -
~~~

[Geometry and sizes](shells.py) require standard Python 3.10 or later. [The integral calculations](test_weight.py) use python-flint and import [the earlier routine](../check.py) and [the cusp series calculation](../../prob/check.py). The integral checks use two sets of parameters. The printed last digits can vary across versions. Keep assertions enabled.
