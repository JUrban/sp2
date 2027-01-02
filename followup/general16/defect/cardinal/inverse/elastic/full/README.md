# Endpoint stability at every periodic even optimum

[Nine-page draft](full.pdf) · [TeX](full.tex) · [Plan](plan.md) · [Curvature check](route.py) · [Log](audit.log) · [Finer run](strict.log)

The [sharp soft interaction bound](../README.md) holds near **each** periodic packing of minimum two, center density $1/16$, and even squared distances, including all the nonlattices. On a period cell of volume $V$ the bound is
$$
   \sum_x b_x^2+\frac{128}{45}\sum_x\sum_{y\ne x} b_x b_y C(y-x)
          \ \ge\ \frac{16}{V}\left(\sum_x b_x\right)^2 .
$$
Here $x$ runs over the deformed sites of that cell and $y$ over the whole deformed configuration. The weights can be real with either sign. Each original contact vector must change only a little in the polar alignment. The new sites need no separation. Theorem 2 gives the version without periods and without an absolute bound on displacements.

For arbitrary packings at unit weights the inequality would imply optimality. That extension remains open. The assumptions here require a specific labeling near an optimum, and the tolerance is existential.

## Why nonlattices work

1. The [triangle identity](../star/README.md) supplies a moment estimate on all contacts without a lattice hypothesis.
2. The [shell theorem](../../../../../uniqueness/lines/shear/README.md) supplies uniform moments at every radius. To estimate motion on a longer pair, choose a first contact by a degree-six distribution of its projection on the pair. Every step decreases squared length, and the first contact is uniform after averaging over the longer pairs.
3. Reverse the first contact and repeat the count at the new root. For small squared lengths the calculation keeps track of longitudinal projections as well. The remaining distance beyond the last shell tested explicitly is paid for by a bound on the number of types and exponential radial decay.
4. The nonlinear remainder is uniform in the period and in the weights. The stationary argument uses one anchor per cell to handle displacements with no periodicity.

## Verification

Run the following with python-flint and assertions enabled, preserving the directory layout for the [probability distribution checker](../../audit.py).

~~~sh
python3 -B route.py
python3 -B route.py --strict
~~~

Both runs check the moment polynomials and transport recursion exactly. The second repeats the radial estimates with a different mesh and higher precision. The bound required in Lemma 3 is $0.00018$. The two upper enclosures with the infinite tail were below $0.000164$ and $0.000163$. These are internal checks on a research argument still needing independent review.
