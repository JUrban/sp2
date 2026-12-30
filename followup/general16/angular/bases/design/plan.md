# Forcing antipodes from triples

December 30, 00:13 UTC. The [first moment bound](../README.md) at 288 points with any radii needs pairs near symmetry. The target is to dispense with the pairing. On the sphere the analogous conclusion is known from [Cohn, de Laat and Leijenhorst](https://arxiv.org/abs/2403.16874), by a three-point semidefinite bound. Two small numerical experiments motivate a simpler approach.

* Run `testrelax.py` with NumPy, SciPy, CVXPY and Clarabel. Put 144 points at normalized squared radius $1-d$ and 144 at $1+d$. Impose positivity of all two-shell angular matrices to degree 18, centering, and all eleven additional spherical energy inequalities in Section 4 of the linked paper (using unit directions). Maximize the slack common to the latter. The discretized relaxation seems feasible with slack at $d=.025$. This is pair data only and need not be realized. At the equal radius it gets tight on the grid as expected.
* Run `moment2.py` with NumPy and SciPy. On the unit sphere impose an exact design assumption, i.e. agreement of polynomial moments with the uniform sphere through a fixed degree. Fix two points with given scalar product $t$ and look at the two coordinates of each other point in their span. On this two-dimensional domain the prescribed moments seem infeasible for some large negative $t$, already using degree four. Zero in this scan denotes any solver failure, including reported infeasibility. No conclusion relies on the solver.

## The exact calculation

Let the dimension be $n$, $s=1/\sqrt n$, and suppose the number is $n(n+2)$. Distinct scalar products are at most $s$. For fixed points $u,v$, put $t=u\cdot v$, $x=u\cdot w$ and $y=v\cdot w$. Sum the nonnegative expression
$$
          (s-x)(s-y)(x-y)^2
$$
over $w$ distinct from both. For a spherical 4-design one gets precisely
$$
          2(1-t^2)((1-s)t+s+s^2).
$$
Hence either $t=-1$ or $t\ge -a$ with $a=s(1+s)/(1-s)$. For any row without an antipode, sum $(x+a)(x-s)(x+s/2)^2$ over all other sites. This would give a nonpositive sum but the moments force it positive for $n\ge10$. This should give the sharp spherical bound for designs in these dimensions and a test for approximate designs. Try to combine the estimates so that the linear errors of moments disappear against quadratic positive quantities.

## A sharper use of contact motions

To handle approximate pairing, keep $\gamma_{ij}\pm t_{ij}\ge |\beta\pm\beta'|$ for both signs at once. Here in normalized coordinates the pairs are $b_i\pm a_i$, $t_{ij}=a_i\cdot a_j$,
$\gamma_{ij}=(|a_i|^2+|a_j|^2+|b_i-b_j|^2-3/2)/2$,
$\beta=a_i\cdot(b_i-b_j)$ and $\beta'=a_j\cdot(b_i-b_j)$.
The weighted sum of $(\gamma_{ij}^2-t_{ij}^2)t_{ij}^2$ dominates a quadratic form in the midpoint motions divided by their maximum size. In this quadratic form replace $t^3$ by $t/16$ using the same angular slack. The norm of the second and fourth moment errors controls the remaining terms, potentially without rounding any of the Gram entries. Such an estimate could allow significantly more symmetry breaking.
