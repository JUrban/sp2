# How much radial information to keep in an angular fit?

[Plan](../plan.md) · [A continuous sufficient condition](../divide.md) · [All four outputs](fit.log) · [Full triples](poly.py) · [Allocations at each root](split.py)

These are numerical comparisons, using only small sets of radii and angles. They cannot certify either bounds or lower obstructions. We use $p(x)=(1-x/h)_+^4$, writing the radius as $\sqrt{4+x}$. The first two comparisons take $h=2$ and the next two $h=1.8$. The objective would equal $M=\sum_i p_i$ in a real star.

| Values of $x$ | Treatment of root labels in projected kernels | Sampled estimate |
|---|---|---:|
| 0, .5 | separate | 6975.96 |
| 0, .5 | ignore | 7258.63 |
| 0, .5 | separate only above product .4 | 6961.07 |
| 0, .1, .9 | separate, angular triples alone shared | 6984.78 |

For the first two comparisons we impose the [three exact linear tapers](../../mean280/taper/total/README.md) multiplied by each population in turn. We omit this in the third to probe the kernel itself, and use one fewer projected degree. The last includes the tapers. At all three settings of the first program the angular support is the thirteen products of [the 6910 example](../../angular/atoms/planes/full.json) and the upper limits determined by separation at all the pairs of radii. Use only feasible products and only triples of nonnegative Gram determinant up to rounding.

In the first program use the variables of [the plan](../plan.md), storing one variable for the entire orbit under permutations. Ordered tuples count distinct neighbours. Include the degree zero central matrix **without** its rank constraint, and the degree zero projected matrices with the additional row for the constant. In the third experiment each projected matrix is indexed by the root radius and incident angle, identifying equal angles at or below .4 across the root radii, and sharing one constant across the radii. Thus the feature vectors can depend on the root label only above .4.

In the second program use one variable for each orbit of angular triples without radii. At each position of an orbit split this mass freely among the feasible root radii, with the same assignment in positions related by an automorphism. The assigned masses suffice to compute the projected matrices, and for each marked pair product the total in each directional inequality. The two other radii are ignored in these triple terms. The pair variables retain both radii. This allows different assignments on opposite ends of an edge, hence the angular test with a maximum over labels individually. For the logged run we omit even the marginal constraints matching the split masses to the pair counts. These could be imposed if $M$ were fixed.

Neither approach samples every possible angle, nor requires full consistency, even of the label counts, with any one integer-sized configuration. The fourth row motivates trying [the angular test](../divide.md) with the full angular continuum. It gives little information about how hard the proof will be.

## Reproduction

Use NumPy, SciPy and Clarabel, with the [existing fit utilities](../../angular/atoms/search/fit.py) available in the tree. Times and solver digits may vary.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
COMMON=1 IG=1 DEG=8 python -B poly.py 0,.5
COMMON=1 IG=1 DEG=8 SINGLE=1 python -B poly.py 0,.5
COMMON=1 IG=1 WIDTH=1.8 DEG=7 NOTAP=1 PRIVATE=.4 python -B poly.py 0,.5
WIDTH=1.8 POWER=4 STEPS=16 python -B split.py 0,.1,.9
~~~
