# Using the two-face radius a second time

This strengthens the five- and six-dimensional exterior estimates in [the three-radius argument](README.md). Throughout use its notation, assumptions, and §§1–3. The new strict density bounds are **0.504437297706625** in dimension five and **0.400339769586546** in dimension six.

| $n$ | $R$ | $H$ | $H'$ | $e$ | $e'$ | $g$ | $p$ | $\mu$ |
|---|---|---|---|---|---|---|---|---|
| 5 | 1.69 | 1.72 | 1.728 | 1.455 | 1.615 | 0.28 | $2.61\cdot10^{-9}$ | $1.06\cdot10^{-6}$ |
| 6 | 1.67 | 1.766 | 1.777 | 1.745 | 2 | 0.295 | $1.95\cdot10^{-6}$ | $1.56\cdot10^{-4}$ |

## Redistribution at a vertex

Let $k_b,k_c$ come from $(H,e)$ in §2 and $j_b,j_c$ from $(H',e')$. Define
$$
 B(q)=f(b_0+k_b(q-a),c_0+k_c(q-a),q),\qquad
 A=\min\{f(b_0,c_0,H'), f(b_0+j_b(H-a),c_0+j_c(H-a),H)\}.
$$
As in §4, Jensen's inequality at each vertex permits assigning an exterior fraction $B(q)$ to each short flag ($q<H$). For $H\le q<H'$ apply the second transfer and monotonicity, and for $q\ge H'$ truncate to the first argument of the minimum. Thus all long flags can receive $A$. We have $A>p$.

Now replace the assignment to each short flag by
$$
 T(q,b)=B(q)-\mu g\,[b-b_0-k_b(q-a)].
$$
This operation can only **decrease** the assigned sum at each short vertex, by the mean bound for $b$ from §2. Some assigned values may be negative. We will use the redistribution to exploit the dependence of the polygon inequality on the two-face radius.

## Summation over a two-face

Fix a flag prefix down to a two-face. The prefix determines $b$. Remaining weights are proportional to the incidence areas $w$ of §4. Write $Q(b)=-b+8/(4-b)$ and $Q=Q(b_0)$. The turn estimate permits at most four short vertices. If all vertices are short, the argument in §4 gives a weighted mean of $q$ at least $Q(b)$, and
$$
 Q(b)\ge Q+g(b-b_0),\qquad 0<g\le Q'(b_0).
$$
The first check below proves
$$
 B(q)\ge p+\mu[(q-Q)-g k_b(q-a)]\qquad (a\le q\le H).
$$
Therefore $T(q,b)\ge p+\mu[q-Q-g(b-b_0)]$, of weighted mean at least $p$.

In a mixed polygon there are at least two transitions from short to long, counting both directions. Each transition gives a long incidence of weight at least
$$
 W(b)=\sqrt{\min_{z\in\{4/(4-b),\,4-4/H\}} (z-b)(H-z)}
$$
by the orthogonal edge pivot, the radius recursion for the short endpoint, and concavity in $z$. This is decreasing in $b$ on the relevant domain. Indeed $4/(4-b)-b$ is decreasing for $b<2$, and the other factors are decreasing or constant. The sum of the two incidence weights at a short vertex is at most $q-b$. The second check below proves
$$
 4(q-b)\max\{0,p-T(q,b)\}\le 2W(b)(A-p)
$$
whenever $a\le q\le H$ and $b_0\le b\le4-4/(4-4/q)$. Hence the two long incidences pay for all losses. Polygons without short vertices already meet the target. Summing and applying the two cropped-volume estimates as in §4 gives the announced bounds.

## Exact checks

Run **python flags/feedback.py**. The first interval test on $[x,y]$ uses a lower bound for $B(x)$ and the right-hand side at $y$, since $1-g k_b>0$. The second test uses boxes $[x,y]\times[l,r]$, reducing $r$ by the radius recursion at $y$. It compares the squares of the nonnegative quantities
$$
 4(y-l)\max(0,p-B(x)+\mu g[r-b_0-k_b(x-a)])\quad\text{and}\quad 2W(r)(A-p)
$$
using lower bounds for $B(x)$ and $A$. Unresolved intervals or boxes are bisected, and failure to certify by the depth limit aborts the proof.

For completeness the lower bounds use §4's deficit coordinates directly at the shifted radii. For final squared radius $y>R$ take the preceding entries $a_0,\ldots,a_{n-3},\bar b,\min(\bar c,R)$, giving positive decreasing deficits $D_i$. Under the uniform simplex measure on $w_i$ let $U_j=\sum_{i\ge j}w_i$ and $Z=\sum_j (1/D_j-1/D_{j-1})U_j^2$ with $1/D_{-1}=0$. This is precisely $\sum_{i,j}w_iw_j/\max(D_i,D_j)$ from §4. Put $L=y-R$. The first crossing solves $2S-ZS^2=L$, so
$$
 S^n=(L/2)^n\sum_{k\ge0}\frac{n}{2k+n}{2k+n\choose k}(LZ/4)^k
$$
by the Catalan generating function, including the endpoint by monotone convergence. The exterior fraction is $\mathbb E[S^n]/\prod D_i$, by the radial Jacobian in §4. Keep terms through $k=14$. The code integrates the moments by the binomial theorem in order $U_{n-1},\ldots,U_1$ on $0\le U_{n-1}\le\cdots\le U_1\le U_0=1$, with density $(n-1)!$. Finally multiply by $1+\max(0,\bar c-R)/L$ using §4's convex extension. At $y\le R$ zero suffices. All computations use rational arithmetic.
