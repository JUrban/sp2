# Finding the witnesses

The proof needs the rational witnesses and their checks only. This note describes the numerical search for anyone changing the thresholds or adapting the method. Its floating-point observations are not inputs to the theorem.

## Why these cases?

In [Li's data](common.py), the quadratic $Q_0$ of [the count proof](COUNTS.md) has its minimum at $\Phi_*=-A_0^{-1}z$. In the four radial segments I obtained approximately
$$
 \Phi_*=\left(44.87219(1,-1,1,-1),
 0.64481(1,-1,1),0.56338(1,1,1),0(1,1,1)\right).
$$
This points to about 45 neighbors at distance two, and fractional counts concentrated on segment endpoints. The one-variable loss $-D$ is small at these endpoints. Simply rounding each count to an integer leaves other combinations with very small computed loss, including mixtures around both sides of $2.14$.

The missing constraint is seen in the pair slack $-P$. With two neighbors at two the slack near cosine $0.425$ is about $0.00076$. In contrast the angle close to $0.535$ between a neighbor at two and one at $2.14$ can have negligible slack. These are approximately the angles in the *same* triangle with side lengths $2,2,2.14$. This suggested transferring enough to give a fixed amount per incidence over a range of lengths. It leads to the simple conditions on a single marked neighbor. The second use of integrality was prompted by a relaxation of the 45-neighbor angular count. After replacing the distribution of pair cosines by a nonnegative measure with harmonic moment constraints, its optimizer preferred about $14.2$ neighbors near cosine $1/2$ per anchor.

## Fitting the count inequalities

The constraints in [tangent.py](tangent.py) are linear in the witness coefficients. To fit them, use the same subboxes and replace each polynomial inequality by nonnegativity of its tensor Bernstein coefficients, with a small buffer (typically $5\cdot10^{-9}$). Maximize the concave intercept by quadratic programming. The variables are the entries of $c_l$ and the scalar price. For conditioning I used
$$
 c_l=10^{-3}L_l y_l,\qquad A_l=L_lL_l^T.
$$
Here $L_l$ denotes a Cholesky factor. In units of $10^{-6}$ this makes the quadratic penalty $\tfrac12\sum_l\|y_l\|^2$. The remaining term in $C(c_0)$ is a constant plus $z^T A_0^{-1}c_0$. Optimize on each mark interval separately. The same program with only degree zero and a linear payment for $w_l$ gives the frame witnesses.

For [rowcheck.py](rowcheck.py), optimize a common lower bound for both rows. Use an epigraph constraint for each squared norm in the two intercepts and the six common shifts. In particular $f\ge\|y\|^2/(2r)$ is equivalent to $\|(2y,f-2r)\|\le f+2r$ for $r>0$. This gives a second-order cone program. The common shifts enter **both** sets of Bernstein constraints. Rescale their vectors as above and the row-specific vectors using the Cholesky factors of $(1-\theta)s_l A_l$ and $n B_j/3$. The warm-up solves used one near radial box, four per far interval, twelve angular boxes on $[-1,0.245]$ in the near interval and five angular boxes for each far interval. Split additionally at the step discontinuities, $0.42$ and $0.5$. These splits are encoded in the verifier.

I used Clarabel in double precision. Some cone solves ended with numerical errors. I retained useful iterates as candidates, rounded coefficients to multiples of $10^{-14}$, and increased the last common-shift penalty slightly to cover rounding. All tests are redone from the rounded coefficients with exact matrices, independently of solver status. In particular a candidate is discarded if its intercept alone passes but a single box fails.

## Fitting the graph inequalities

For a fixed dimension $d$, trial real population $m$, upper cosine $s$, and threshold $h<s$, choose a nonnegative Gegenbauer expansion $f$ maximizing
$$
 m c_0-f(1)
$$
subject to $f(t)\le0$ on $[-1,h]$ and $f(t)\le1$ on $[h,s]$. This is an ordinary linear program after sampling. For the three clique comparisons I used degrees through 14, with dimensions, thresholds and upper cosines as in [the clique proof](CLIQUES.md#three-clique-comparisons), using the ideal projected upper cosines. Start with $m=45$ and use the attained objective as the trial population in the next dimension. This is equivalent to taking tangents to the per-anchor quadratic at those populations. Round the coefficients and lower the constant term slightly for interval verification.

Smaller thresholds increase the required clique count but cost more of the pair slack. A threshold of $0.22$ nearly exhausts the small slack just above the local high point of $P(2,2,u)$ near $0.214$. There are other constraints on the same pair comparisons near $0.245$, $0.35$ and $0.495$ because of the step payments and triangle transfers.
