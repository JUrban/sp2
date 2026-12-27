# Finite unions of balls in dimension sixteen

At mutual distances at least two, expand every ball to radius $\sqrt3$. The draft gives a lower bound of **10.4800094644878 per center** for the volume of the union, with no error term at the boundary. The goal is 16. The same lower bound applies to each of any collection of disjoint regions assigned to the centers by the construction in the proof. Each assigned region lies within distance $\sqrt3$ of its own center.

The argument extends the previous [density certificate](../../solo16/universal/README.md). Run the checks in that directory with the default input. In the present directory run

~~~sh
python3 -ISB check.py
python -B cross.py
~~~

Both tests read [radius3.json](radius3.json) and the existing [weighted9 input](../../solo16/universal/weighted9/claim.json). The first uses integer arithmetic and rational comparisons with no external packages. The second uses python-flint and certifies the signs via rigorous complex root isolation. See [check.log](check.log) and [cross.log](cross.log). These are additional checks for the finite theorem. Neither program repeats the verification of the density certificate.

[Proof](volume.pdf) and [source](volume.tex). Theorem 2 gives the mixed bound, including upper density at most $\Delta_B/(1-(1-m/16)\epsilon)$ if the exceptional fraction is at most $\epsilon$. Theorem 3 uses a smaller neighborhood and gives adjustable constants. The sharp coefficient 16 comes from the [local theorem and covering result](../../solo16/stars/stars.pdf). Its hypotheses on local agreement matter.

The optional [search](search.py) uses SciPy and NumPy to find the multiplier. It starts with a grid including real parts of near-real roots of the Fourier polynomial, and adds points where one of the estimated signs is worst. Run with one BLAS thread. On the development machine it reproduced the 38 integers. See [search.log](search.log). Rounding the search differently requires redoing the two sign checks.
