# Sharp analytic interactions with arbitrarily distant exceptions

[Fifteen-page proof](smooth.pdf) · [LaTeX](smooth.tex) · [Plan](plan.md) · [Four-shell counterexample](check.py) · [First log](check.log) · [Repeat](strict.log)

For **any periodic nonnegative measure** of mass $m$ in a cell of volume $V$ in sixteen dimensions, certain entire interactions give
$$
   \int_{\text{cell}}\int_{\mathbb R^{16}} H(x-y)\,d\mu(y)\,d\mu(x)\ \ge\ 16m^2/V .
$$
No separation is assumed. The interaction equals one at the origin and vanishes at every even squared distance from four on. Except for the zero measure, equality means unit counting measure on a periodic even optimum, up to a common rescaling of the masses.

* At distances at least two the sign is nonpositive **outside a bounded number of balls of bounded radius**. Centers of these balls can be sent arbitrarily far away on any ray and its opposite. The height is bounded independently of this choice.
* Averaging gives radial kernels whose positive exceptions are restricted to thin annuli, each with height at most $O(R^{-15})$. With annuli of width comparable to distance, the exponent is sixteen. All examples can converge smoothly on compact sets to the same explicit interaction $F_B$ from page two.
* The ordinary conjecture remains open. The positive exceptions can still cost a constant in the limit. [Proposition 9](smooth.pdf#page=13) calculates the exact cost for every fixed periodic measure. It is the full average if even one entry of the period Gram matrix is irrational.
* The best normalized grand count for the uncorrected $F_B$ decreases to the true optimum as $B\to\infty$, within a factor $1+O((\log B)/B)$. [Proposition 10](smooth.pdf#page=14) places the question of sharpness at a **finite** exponent between positivity on all [balanced measures](../../../../../localize/signed/relative/README.md) and periodic stability. At exponents through $0.0565$ the uncorrected bound fails by an explicit overlapping configuration on the last page.

## Proof checks

1. A fixed density bound for arbitrary masses follows by merging close sites, since the interaction exceeds its diagonal value on a sufficiently large ball about zero. The remaining sets allow both stretches and compressions at contact.
2. The pressure slope $-1/2160$ is forced by the first variation. Second order costs at the contacts and the quadratic losses in the masses make localization work even on almost-violating sequences with arbitrarily sparse defects.
3. For the limiting measure, retain sites of zero weight for volume and discard them for the [cross-row congruences](../../../../../distant/steps/README.md). Formula (5.7) and the spatial comparison following it are important for interpreting limits of infinite mass.
4. The energy theorem is analytic and uses results in the earlier drafts. The four-shell example is checked by Python with python-flint. Run both precision settings with assertions enabled.

~~~sh
python3 -IB check.py
python3 -IB check.py --strict
~~~

The constants in the existence theorem are unspecified. These arguments and their dependencies need independent review.
