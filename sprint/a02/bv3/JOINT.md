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

## Optional diagonal correction

For a witness with **corrected** set to true, replace the pair function $p(x_{ij})$ in $U$ by
$$
 p(x_{ij})-\left(1-\frac{q_i+q_j}{2}\right)F(x_{ij},x_{ij},1).
$$
The local lower bound follows from the [conditional variance argument](README.md). Since the correction only decreases the pair expression, the distant-edge and missing-edge comparisons still hold. For three present edges, rescale squared lengths by the minimum to make the shortest one 1. This multiplies all factors $a^k,b^k,d^k$ by the same positive constant and increases each probability in the displayed correction. Consequently checking the sum with normalized lengths suffices. The exact bivariate Bernstein test in [the power proof](../../a19/bv3/README.md) with its diagonal term checks this sign after multiplication by the additional positive factor $2(UV)^{2k}$. We use no root shift and choose the tangent at $N$.

A numerical blend in **blend.py** takes a dyadic approximation to a convex combination of two cap witnesses, padding smaller harmonic and Gram arrays with zeros. The angular cutoff for the result is the smaller one. Neither numerical positivity nor signs for the starting data are assumed. All matrices and all inequalities of the final witness are checked after blending.

## Numerical search

The discovery scripts adapt the Gram matrix search and linearized refinement in [a19](../../a19/bv3). On the interval $[-1,z)$ they allow the value $-\lambda A(x)$ for the pair polynomial. Near $1/2$ they impose the corrected cyclic inequalities directly on a grid of triangles. Before fitting the radius, the harmonic coefficients are refitted by linear programming. During the radial fit the scale condition uses the linear lower bound $2h_0h-h_0^2$ for $h^2$, at $h_0=1.03$. The final check uses the exact square. The proof does not depend on the discovery grid, the numerical solver status or the starting data.

An example from this directory uses a fresh grid and a degree 16 spherical search. The sixth argument can instead name a numerical warm start containing the arrays **tx** and **px** of sampled triples and pairs, and the cosine cutoff **c**. A warm start and the choice of numerical libraries can affect convergence.

~~~sh
bash runpower.sh 10 .84 16 .603 42 - 6e-6 3200 12 9
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ../../../venv/bin/python -Bu -c \
 'from jfit import jfit; jfit("work/p10_.84_16_.603_12_9_p.json",.84,range(10,17),6e-6,True)'
~~~

The second command saves a new witness only when it passes verification and improves the stored endpoint. The optional **retarget.py** tests other Laguerre degrees and dilations for a fixed cap. The replay in **jcheck.py** needs none of these numerical search scripts.

## Several caps with common sign tests

For a witness with a **pooled** array the following argument replaces the single-cap estimates. Order the caps by increasing cutoffs $1<T_1\le\cdots\le T_m$ and decreasing positive integer powers $k_1\ge\cdots\ge k_m$, requiring $k_1\le 2k_m$. Include every cap in the short angular interval. Each uses the diagonal correction. Write $q_i(v)=v^{-k_i}$ for $1\le v<T_i$, zero otherwise, $p_i$ for the pair polynomial and $f_i(x)=F_i(x,x,1)\ge0$. Use $N_i$ from the exact rational BV3 objective without rounding, $H_i=1+\sum_j a_{ij}$ for the harmonic correction, and $M_i>0$ for the tangent parameter in **mass**. The cost is $D_i>0$ and $c_i=D_i/M_i^2$.

For each cap the local lower bound for its ordered pair sum is $W_i^2-N_iW_i+H_iV_i$. Taking the tangent $W_i^2\ge 2M_iW_i-M_i^2$ and multiplying by $c_i$ shows that its radial contribution is
$$
 c_i q_i(v)\big[(2M_i-N_i)+H_i(1-q_i(v))\big].
$$
The sum of these terms over neighbors is at most $D_i$ plus $c_i$ times the ordered pair sum. The linear coefficient $2M_i-N_i$ may be negative. The radial verifier checks the combined allowance directly on every interval and on both sides of each cutoff. The angular and Fourier parts stay unchanged.

Set $\beta=C h^2/B^2$. Choose $0<z<s\le1-T_m/2$ with $2z<1-R$, and $0\le\delta\le1-T_1^{-k_m}$. These are **cut**, **stop** and **delta**. Require $g(v)\ge h q_m(v)$ on $[1,T_m]$ by the same piecewise linear check as above. For each $1\le j\le m$ form the polynomial
$$
 P_j(x)=\sum_{i=j}^m c_i\left[p_i(x)-{\bf1}_{j>1}\,\delta f_i(x)/2\right].
$$
The verifier checks
$$
 P_j+\beta A\le0\quad(-1\le x\le z),\qquad
 P_j\le0\quad(z\le x\le s).
$$
It separately checks $p_i\le0$ for $s\le x\le 1/2$ and the corrected cyclic sign for three sides present in each cap. The joint inequalities allow gains from canceling positive and negative values across the caps.

To justify the sign tests, consider an ordered pair of neighbors with squared radii $v,w$ and angular cosine $x$. Put
$$
 t_i=q_i(v)q_i(w),\quad t_0=0,\qquad
 r_i=1-(q_i(v)+q_i(w))/2 .
$$
Then $0\le t_1\le\cdots\le t_m$ and
$$
 2t_i r_i\ge t_i(1-t_i)\ge\delta(t_i-t_1).
$$
For the first inequality use $(1-q_i(v))(1-q_i(w))\ge0$. When $t_1=0$ at least one of $v,w$ is at least $T_1$, so $t_i\le T_1^{-k_m}$. When $t_1>0$, $t_1/t_i=(vw)^{-(k_1-k_i)}\ge t_i$ because $k_1\le2k_i$. This proves the second inequality in both cases. Since every $f_i$ is nonnegative, reordering a finite sum now gives
$$
 \sum_i c_i t_i (p_i(x)-r_i f_i(x))
 \le\sum_{j=1}^m(t_j-t_{j-1})P_j(x).
$$

If $t_m>0$ and $x\le s$, the opposite side has squared length at least $2(1-s)\ge T_m$, so no other center contributes a weighted pair in this triangle. For $z<x\le s$ the right side is nonpositive without using any angular contribution. For $x\le z$ the bound is $-t_m\beta A(x)$, and the sole angular term is at most $t_m\beta A(x)$ since $A(x)\le0$ and $g(v)g(w)\ge h^2 t_m$. These triangles settle the only use of angular compensation. All remaining angular sums are nonpositive by the angular proof. For any remaining cap, an incomplete triangle with a contributing pair has cosine in $(s,1/2]$, so that term is nonpositive. Complete triangles use the separate corrected cyclic test. This proves the aggregate inequality with cost $C+\sum_iD_i$.

The implementation in **jcheck.py** validates each original two-by-two matrix in rational arithmetic and uses the pinned C11 checker for the Gram blocks and the three-variable polynomial. As in the original BV3 replay, the C11 input replaces only the two entries $b_{00},b_{01}$ absent from those claims. The substitutions $2^{72},-1024$ give room for the C checker's separate one-variable test. The actual pair polynomials and the objective use the original entries.

The numerical search in **poolopt.py** fixes $M_i$ and the shapes of the Gram matrices. It refits their scales, the nonnegative harmonic coefficients, angular amplitude, radial coefficients and all costs in one linear program. To keep this linear it uses products of the scale and harmonics with $D_i$ as variables. Verification needs only the recovered individual cap data and costs.

The numerical fits use angular profiles from [a09](../../a09/README.md) together with spherical starting points made in this directory and by [a09's power search](../../a09/strong/README.md). Every matrix and coefficient used by a witness is included in that single file. To try refitting a grouped witness, run **../../../venv/bin/python -Bu poolopt.py joint/d10.json** from this directory. The numeric optimum may change with the tangent parameters and starting point.

## A second interval with angular cancellation

A witness with **mixed_band** true uses an additional interval $[a,b]\subset(z,s)$ and $\epsilon=0.0004$. For dimension 10 take $[0.115,0.139]$. For dimension 12 take $[0.144,0.164]$. On this interval the suffix tests use $P_j\le\beta\epsilon$ instead of $P_j\le0$. Both adjacent pieces are still checked with zero allowance. The extra term after summing the differences of retention products is at most $t_m\beta\epsilon$.

Here is the angular estimate paying for this increase. Consider $t_m>0$, so $v,w$ are short squared lengths, and write $d=v+w-2x\sqrt{vw}$ for the opposite squared length with $a\le x\le b$. By $b<s$, $d>T_m$ and there are no other BV3 pair terms. Let $L$ be the mixed angular polynomial from the coefficients **between**, with the same normalization as $A$. If $d>1+R$, only the term $A(x)$ remains after removing the common factor $C g(v)g(w)/B^2$. The verifier checks $A(a)<-\epsilon$ and $A'<0$ on $[a,b]$. Otherwise, $d\ge 2(1-b)$ puts $d$ on the long shell by the checked knot split. The normalized angular sum is
$$
 A(x)+J(v,w)+J(w,v),\qquad
 J(v,w)=\exp(\phi(w-1)-\phi(d-1))L(t),\qquad
 t=\frac{\sqrt v-x\sqrt w}{\sqrt d}.
$$

We show that $J$ is largest at $v=w=1$. The numerical constants in this argument are exact decimals. The checker requires $R<0.886$, $R-(1-2b)\le0.165$ and $1-2a<R$. Thus $\sqrt v,\sqrt w,\sqrt d<1.38$ and both partial derivatives of $d$ exceed $1-0.164\cdot1.38>0.77$. Reducing $v$ or $w$ to 1 stays within the stated regime for $d$. It follows that
$$
 0.77(v+w-2)\le d-2(1-b)\le 0.165.
$$
Hence $v,w<1.22$, $\sqrt v,\sqrt w<1.105$ and $\sqrt d>1.29$. In particular
$$
 0.59< (1-0.164\cdot1.105)/1.38 \le t \le (1.105-0.115)/1.29 <0.77,
 \quad
 \partial_v t=\frac{w(1-x^2)}{2\sqrt v\,d^{3/2}}<0.29,\qquad
 \partial_w t<0.
$$
The slopes of $\phi$ on $[0,0.22]$ are below 9 and those on $[1-2b,R]$ exceed 14. Exact univariate signs on $[0.59,0.77]$ check $L>0$ and $0<L'<32L$. Therefore the log derivatives of $J$ in the two coordinates are bounded above by $0.29\cdot32-0.77\cdot14$ and $9-0.77\cdot14$, respectively. Both bounds are negative. Continuity extends monotonicity across the knots.

Finally the verifier divides $[a,b]$ into 1024 equal intervals. On each $[l,u]$ it proves with Arb enclosures
$$
 A(l)+2 L\left(\sqrt{(1-l)/2}\right)\exp(-\phi(1-2u))<-\epsilon .
$$
By the monotonicity just proved, the signs of $A',L'$ and monotonicity of $\phi$, this bounds the entire normalized angular sum from above throughout the interval. Multiplying back by $C g(v)g(w)/B^2\ge t_m\beta$ gives the required cancellation. These triangles are removed in full before the remaining angular signs are invoked.

The optional numerical refinement **bscale.py** adapts [the two-by-two rescaling](../../a09/strong/upgrade.py). It searches for a larger $b_{11}$ with a feasible three-variable sign, then refits all pooled terms together. The final replay checks the resulting witness independently.

## Optional subdivision in the cyclic test

A cap with **split_triangle** true uses exactly the integer coefficient matrix $F$ from [the corrected transform](../../a19/bv3/triangle.py), with one extra subdivision. Write this transformed polynomial as $\sum_{i,j}F_{ij}v^iu^j$ with $u,v\ge0$ and degree in $v$ at most $D$. The variable $v$ here parametrizes the largest normalized side and is unrelated to the squared radius in the earlier estimates. For $0\le v\le1$ substitute $v=t/(1+t)$ and multiply by $(1+t)^D$. For $v\ge1$ substitute $v=1+t$. Both ranges now use $t\ge0$. At degree $h$ the new coefficients in the two cases are
$$
 \sum_{i\le h}\binom{D-i}{h-i} F_{ij},\qquad
 \sum_{i\ge h}\binom{i}{h} F_{ij}.
$$
The checker verifies strict negativity of every coefficient in both matrices. The endpoint $v=1$ is covered directly by the second substitution. The same continuity argument as in the original test covers the outer edges of the normalized triangle domain.

For larger degrees **ppolish.py** gives the Gram blocks of positive order extra diagonal slack before conversion to dyadic coefficients. These blocks vanish at the coincident triple, so the change need not increase that contribution to the objective. Their altered three-variable polynomial and pair terms must still pass all the independent sign checks.
