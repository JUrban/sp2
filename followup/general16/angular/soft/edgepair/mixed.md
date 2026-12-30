# How far out must the angular test reach?

[Edge tests](README.md) · [Radial and triangle data](mixcost.py) · [Two radii](twocolors.py)

These are numerical screens. Both the radial and angular supports were chosen by hand. Several solves report reduced accuracy. All the counts below refer to fractional moment solutions. They provide no bound for real packings.

## Seven possible short distances

Use squared radii $s=4+r$ with $r=0,.05,.1,.15,.2,.3,.5$. The [transfer LP](../transfer.py), run with $c=5550$, $U=7120$ and degree 83, has a sampled objective of 1.51446 times Barnes–Wall. Use as the weight at $s$ the value of its radial function divided by the coefficient of the local test. This gives
$$
     1,\quad .87497,\quad .76423,\quad .66628,\quad .57978,\quad .43635,\quad .24060
$$
to the precision shown. This profiles the cost to the radial proof of leaving some distances untreated.

Use mean populations at each radius and mean numbers of ordered triangles, indexed by two such legs and a third squared length. The third length either belongs to the list or lies on a uniform grid of 99 points from six to the maximum possible value. Impose symmetry wherever a triangle has more than one choice of root in the short-leg model. Require angular positivity through degree 14 on the seven radii, including the mean column at degree zero. Use both [common neighbor estimates](../wedge/README.md) on every short pair. For each cutoff $h$ also suppose a **hypothetical** upper bound of 7000 at each center on the sum of weights through $4+h$. Include this condition both in the mean and after multiplying by the population at each possible radius and averaging.

| $h$ | None | 0 | .05 | .10 | .15 | .20 | .30 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full objective | 7849 | 7845 | 7825 | 7796 | 7771 | 7679 | 7480 |

In the last column the [solver](m4.log) puts about 7000 at four and 1996 at 4.5. Even a strong enough near-contact theorem on a short interval would still need other information to price simultaneous populations on different radii in this model.

## Three leaves at one root

Now take only four and $4+r$, for $r=.1,.5$. Use the actual mixture of radii in the angular inequalities for three distinct leaves. Include positive zonal matrices through degree 24, and for each type of leaf used as pole, positive matrices in the orthogonal complement through degree 8 indexed by both the height and the type of the remaining leaf. At degree zero include the corresponding Schur complements from the populations. Add the [bisector and integer charges](../weighted.md) and three ramps supported where the sum of the two heights at a fixed pair is close to one. The ramp budgets just count possible contributors by obtuse projection and the squared norm of their sum.

Take the same twelve numbers $a$ as in the [contact run](m0.log) and $q_i=4/s_i$. Write $B=(1-(1-q_i)(1-q_j))/2$. On each pair of labels use the following three *alternative* supports for the inverted product.

1. Translate by $B-1/2$.
2. Multiply by $\sqrt{q_iq_j}$ and replace the largest element by $B$.
3. Preserve the squared chord $8-8a$ by using $(q_i+q_j)/2-q_i q_j(1-a)$, capped at $B$.

Drop products at or too close to the negative endpoint, and triples failing the Gram determinant test. All six optimizations gave 6800.61 to two decimals, essentially the one-radius answer, with fewer than 0.03 points at the second radius. This suggests pursuing joint angular inequalities. Omitting other angles can account for the low optimum. In particular these data cannot distinguish a potential bound of 7000 from one of 7200 on the actual continuous domain.

## Reproduction

Use the packages in the [edge test guide](README.md) plus mpmath. The angular computations use the two weights rounded as above.

~~~sh
BINS=99 python -B mixcost.py 4 7120 5550 0
python -B twocolors.py 4 1 0 8 0
for m in 0 1 2
do
  python -B twocolors.py 4 1 "$m" 8 .1 .76423
  python -B twocolors.py 4 1 "$m" 8 .5 .2406
done
~~~
