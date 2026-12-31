# Spherical bounds with weights decreasing in squared length

**[A sharp weighted projection bound for neighbors in a sphere packing](direction.pdf)** · [Source](direction.tex)

**[Weighted kissing bounds in sixteen dimensions](total/tapers.pdf)** · [Two arithmetic checks](total/README.md)

[Mean touching degree](../README.md) · [Plan](../plan.md)

At one site, count the other sites with weight $(1-x/h)_+$ at
squared distance $4+x$. Their directions can approach more closely
than directions to exact contacts. The aim is to carry strong spherical
bounds out to a useful value of $h$.

* **[Sharp cap bound](common/README.md)** for any squared radius up to $30/7$ in dimension sixteen. Also determines the largest weight at every squared distance given full weight at contact and allowance one.
* **[Total weight bounds](total/README.md)** for any packing site in dimension sixteen. At $h=1/8,3/20,1/5$ the sums are strictly below $7040,7045,7070$ respectively. All three use the following directional estimate.
* **[Recover diagonal weight](cost/recover.md)** on the part of the angular interval above product $1/2$. This uses the 576 cap below and an optimal single-pair estimate for any decreasing convex weight.
* **[Longer directional estimates](cost/longer.md)** up to width $2/3$, using a trace inequality. At width $1/3$ the allowance is 1.023.
* **[Both cap thresholds at width $4/15$](joint.md)**. For the wider cap, a matching of nearly opposite projections rules out the last possible violations. Includes the [first proof through $1/5$](wide.md).
* **[Sharp directional allowance](rank.md)** through $h=4/15$ in dimension 16 and through $h=4/(d-1)$ in every dimension $d\ge8$. A [three-angle test](directions.md) applies it to the weighted kissing problem.
* **[Increasing weights under projection](chain/boost.md)** gives
  $h=1/3$. The sum of weights at angle at most sixty degrees from
  **any one neighbor direction in the list**, excluding that neighbor,
  is strictly below 576. It drops further for stretched legs. The sum
  over the entire list is below 8313.780841. Both bounds are proved
  together by repeated projection in dimensions 11 through 16.
  [First version and polynomials](chain/README.md).
* **[Projection on two directions](cap.md)** gives a piecewise bound
  with $h=.15$ on the weight within sixty degrees of both directions,
  as a function of their mutual angle.
* [Cyclic criterion](criterion.md) combines such estimates with
  positive semidefinite kernels to test a weighted mean degree.
  [Twelve density fits](density/README.md) compare **hypothetical**
  limits on that statistic. No change to the unrestricted density bound
  follows here.

The weights refer to neighbors of the chosen site. In particular
the other endpoint of a sixty-degree arc need not be at distance two
from the chosen neighbor.
