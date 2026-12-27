# Finite unions of balls in dimension sixteen

At mutual distances at least two, expand every ball to radius $\sqrt3$. The draft gives a lower bound of **10.4800094644878 per center** for the volume of the union, with no error term at the boundary. The goal is 16. The same lower bound applies to each of any collection of disjoint regions assigned to the centers by the construction in the proof. Each assigned region lies within distance $\sqrt3$ of its own center.

The argument extends the previous [density certificate](../../solo16/universal/README.md). Run the checks in that directory with the default input. In the present directory run

~~~sh
python3 -ISB check.py
python -B cross.py
~~~

Both tests read [radius3.json](radius3.json) and the existing [weighted9 input](../../solo16/universal/weighted9/claim.json). The first uses integer arithmetic and rational comparisons with no external packages. The second uses python-flint and certifies the signs via rigorous complex root isolation. See [check.log](check.log) and [cross.log](cross.log). These are additional checks for the finite theorem. Neither program repeats the verification of the density certificate.
