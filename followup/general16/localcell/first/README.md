# Counting centers with just the first Barnes–Wall shell

[Five-page paper](first.pdf) · [LaTeX](first.tex) · [Angular check](angle.py) · [Output](angle.log) · [Plan](plan.md)

In any packing of unit balls in sixteen dimensions mark all centers carrying a rotated copy of the 4320 Barnes–Wall contacts. No test on the second shell. Count each marked center as one and all others as **one fiftieth** each. The upper number density with these weights is at most $1/16$, attained in Barnes–Wall. This gives credit of 16 volume units per mark and 0.32 per other center. The latter exceeds the volume of a unit ball. The conclusion is an average estimate.

Pages 1–2 show that two touching marked sites have the same lattice, and that every other squared distance out of a marked site is at least $16/3$. Thus the marked sites alone obey the sharp bound by the [short-edge theorem](../../defect/color/cross/README.md). The hard case for the credit is a site receiving a large number of contacts from different marked components. A seven-degree polynomial and a correction restricted to individual components leave at most 2631 contacts from outside the largest such component. Five more polynomials pay for interactions among the unmarked sites.

A [matrix Fourier argument](../../defect/color/block/README.md) now gives 0.8 per other center. It uses only the first two pages from here, so one can skip the angular computations for that result.

The first two pages are elementary. For pages 3 and 4 run the following from this directory with Python and SymPy. The last two pages also use the first case of the short-edge Fourier estimates, checked with Python-FLINT. Keep assertions enabled.

~~~sh
python -B angle.py
python -B ../../defect/color/cross/audit.py
~~~

For the method this replaces the second shell assumption at a price. The earlier [two-shell version](../together/README.md) provides actual disjoint cells. That special allocation fails with just the first shell. Even the stronger new average credit leaves a large deficit at unrecognized sites. The general problem stays open.
