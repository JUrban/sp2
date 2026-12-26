# Sharing the allowance for distant opposite edges

This argument couples a weighted BV3 bound with the angular packing kernel. It applies to arbitrary packings. Use [the average BV3 estimate](../../a09/strong/README.md), [the weighted sign test](../../a19/bv3/README.md) and [the angular packing proof](../../a09/README.md). In the latter proof write $A$ for the short-short angular polynomial, $B=A(1)$, $C$ for the origin cost, $R$ for the support radius in the variable $v-1$, and $g(v)=h\exp(-\phi(v-1))$ on the support. Here $v$ is squared distance at minimum separation 1. In the BV3 notation write $p$ for the pair polynomial and $N$ for its degree bound rounded up to a multiple of $10^{-6}$.

Both cyclic sums are used together. The polynomial $p$ is allowed to be positive at certain angles. A standalone bound of $N$ on the average weighted degree is not claimed.

## Local inequalities

Use one weighted cap of cost $D>0$, with $q(v)=v^{-k}$ when $1\le v<T$ and zero otherwise. Here $T=1/(2-2c)$ and $1<T<2$. Require this entire interval to lie in the short angular shell. Set $\gamma=(1+\sum a_j)/N$, where $a_j$ are the harmonic multipliers from BV3. At a fixed center write $W=\sum_i q_i$ and $V=\sum_i q_i(1-q_i)$, with the index over neighbors and $q_i=q(v_i)$. Using the harmonic correction from [the variance argument](README.md), without its extra triple-diagonal term, yields
$$
 U=\sum_{i\ne j} q_iq_j p(x_{ij})\ge W^2-NW+N\gamma V\ge N(W+\gamma V)-N^2 .
$$
Thus the weighted allowance $D(q_i+\gamma q_i(1-q_i))/N$ sums locally to at most $D+DU/N^2$.

The usual angular kernel gives another local upper bound of $C$ plus its distinct-neighbor sum, by nonnegativity of the Gram sum including the origin. For two short displacements the ordered term of that distinct-neighbor sum is
$$
 \frac C{B^2}g(v_i)g(v_j)A(x_{ij}).
$$
All radial allowances and Fourier inequalities are unchanged. We must prove that the two distinct-neighbor sums, including the factor $D/N^2$ on the BV3 side, have nonpositive combined total over centers.

## Cancellation

Choose $0<z<\min((1-R)/2,1-T/2)$ and $\lambda\ge0$. Check
$$
 p\le0\text{ on }[z,1/2],\quad p+\lambda A\le0\text{ on }[-1,z],\qquad
 \lambda D B^2\le C h^2 N^2,\qquad T\phi(v-1)\le k(v-1)\quad(1\le v\le T).
$$
The last condition is linear on each knot interval and implies $g(v)\ge h q(v)$ since $\log v\ge(v-1)/v$.

If a nonzero weighted pair has $x_{ij}\le z$, its opposite squared side has length parameter
$$
 d=v_i+v_j-2\sqrt{v_iv_j}x_{ij}\ge 2\sqrt{v_iv_j}(1-z)\ge2(1-z)>1+R .
$$
Hence neither of the other two centers in this triangle gives an angular term or a weighted pair term. Since $A\le0$ here, the sum of the angular and weighted contributions at the first center is bounded above, per ordering, by
$$
 \frac{D}{N^2}q_iq_j\left(p(x_{ij})+\lambda A(x_{ij})\right)\le0 .
$$
Remove each such triangle in its entirety. On the other triangles the angular cyclic sums are separately nonpositive by the original angular proof. If the opposite side of a remaining weighted pair is missing from its cap, its cosine is at most $1/2$ and greater than $z$, so $p$ is nonpositive. Otherwise the three weighted edges are present. The original integer bivariate Bernstein test proves $a^kp(x_a)+b^kp(x_b)+d^kp(x_d)\le0$ throughout the normalized domain, which proves that cyclic sum is nonpositive as well.

This proves the required aggregate inequality. The Fourier positivity and periodic reduction of the original packing proof then apply with total extra cost $C+D$.

## Checking

Run **venv/bin/python -B sprint/a02/bv3/jcheck.py** to check all four dimensions from the repository root with assertions enabled. Alternatively supply selected dimensions as positional arguments. [The replay log](joint.log) gives the density endpoints and cap data. This checks the harmonic signs, the $G$ and $B$ matrices, the BV3 three-variable inequality, both modified one-variable inequalities, the cyclic sum, all angular signs, the two unbounded rays, the radial intervals with the weighted allowance, and the final rounded density. It needs python-flint, the existing pinned dependencies and a C11 compiler.

The optional numerical refit in **jfit.py** takes a spherical seed, the scale $\lambda$, and a list of candidate powers. It uses [a19's spherical rescaling](../../a19/bv3/weighted_fit.py), adjusting the harmonic coefficients on a sampled grid with the new piecewise cap, and solving a radial LP from the existing angular profile. Its numerical objective is used for discovery only.
