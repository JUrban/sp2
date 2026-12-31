# A mixed angular test for the fourth power

The [sensitivity experiment](../mean280/taper/cost/transfer/README.md) suggests paying special attention to
$$
 M=\sum_i p_i,\qquad p_i=(1-x_i/2)_+^4,\qquad |y_i|^2=4+x_i.
$$
Here $y_i$ are the neighbours of a packing site at the origin. A bound near 7100 might change the density bound by about one percent. The [earlier formal obstruction](../angular/atoms/README.md) to 7258 omits the directions in the plane of a marked pair. They matter. Adding them on a single radius in a numerical trial appears to make the maximum weighted count decrease with the radius.

## A direction estimate without averaging radial labels

Put $u_i=y_i/|y_i|,\ \xi_i=x_i/4$ and $t_{ij}=u_i\cdot u_j$. Take $\xi_i<1$. Then for every unit vector $e$,
$$
  \sum_i \frac{(2(e\cdot u_i)_+^2-1-\xi_i)_+}{1-\xi_i}\le 1.
$$
Indeed $2t_{ij}\le(1+\xi_i+\xi_j)/\sqrt{(1+\xi_i)(1+\xi_j)}\le b_i b_j$ for $i\ne j$ and $b_i=\sqrt{1+\xi_i}$. Keep only contributors. The vector with entries $z_i=\sqrt2\,e\cdot u_i$ obeys
$$
   (\sum c_i z_i)^2\le2|\sum c_i u_i|^2\le(\sum c_i b_i)^2+\sum(1-\xi_i)c_i^2
$$
for $c_i\ge0$. Use $c_i=z_i/(1-\xi_i)$ and Cauchy. The varying cutoff should be compared to the [fixed weighted allowance](../mean280/taper/cost/longer.md).

## Proposed test

Fix finite sets of radii and angles. Keep the angular products $t_{ij}$ and $p_i$ as separate labels. Sum over ordered tuples of distinct neighbours. Use variables $f_i$ for the mass in each radial group, pair masses $G_{ij}(t)$, and triangle masses $Z_{ijk}(t,u,v)$. The contribution to each mass is the product of weights divided by $M$. The total of $p_i f_i$ and all $G$ is $M$. Test every harmonic at the central site by a matrix on radii. Then fix a root, project perpendicular to the corresponding unit vector and make matrices on angles, or on pairs of angles and radial groups. The diagonal terms for the projected matrices are $p_j G_{ij}(t)$. Also include the mean column in degree zero. Average these inequalities **separately for each root radius**. Finally impose the directional inequalities above for the marked plane of each pair. The two endpoints are included in these tests. The three proved weighted bounds can additionally be imposed after multiplying by any radial population.

Compare results at fixed and varying root radii, and test the sensitivity to how the other radii enter the projection. A realistic continuous verification should limit how many features depend on radius. The sampled results alone say nothing about true packing bounds.
