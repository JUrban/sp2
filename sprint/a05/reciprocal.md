# Reciprocal omission weights in seven dimensions

For unrestricted congruent-ball packings in dimension seven the supremum of occupied volume fractions is **strictly below 0.316204976063847**. The guaranteed exterior fraction at squared crop radius $R=81/50$ is $0.000820$. This uses the external local cropped-volume and Fourier certificate of [the preceding bound](../../flags/direct7.md). This is a working proof subject to independent review.

Run `venv/bin/python -B sprint/a05/reciprocal.py` from the project root with assertions enabled and python-flint installed. The [replay](reciprocal.log) uses exact rationals and Arb real balls. A [second implementation](audit.md) with the flag `--reciprocal` checks this endpoint with rational arithmetic throughout.

## 1. Parameters and common estimates

Use [the weighted dihedral proof](weighted.md) §§1–2, including its notation and all definitions there except for the following replacements
$$
 H=1.878,\qquad J=1.98,\qquad P=820,\qquad \mu=345 .
$$
The units are again millionths of the corresponding volume. The assigned mean at each short vertex with $q\in[x,y]\subset[a,H]$ is bounded above by $P+\mu C_*(y)$ by that proof. The checker verifies the needed conditions again with these parameters. We replace the comparison with the exterior in the last paragraph of §2, the transition payments of §3, and the long-vertex treatment of §§4–5 as follows.

Use the [successive transfer](transfers.md) with its decreasing coefficients $L_n$. In addition, whenever an $n$-simplex of squared circumradius $q<2$ is followed by a facet of squared circumradius $c$, put
$$
 W_n(q,c)=\frac{1+\sqrt{q/(q-c)}}{n+1}-1 .
$$
If the omission probability is $\lambda_i$, the variance estimate in the transfer proof gives $q-c\le q\lambda_i^2/(1-\lambda_i)^2$. Consequently $W_n(q,c)\ge1/((n+1)\lambda_i)-1$ and its conditional mean at this stage is nonnegative. This uses the same cancellation as in [Astra 19's conditional argument](../a19/README.md), but formulates the correction in the radii alone.

For $x\le q\le y$ and $c\le r$ the checker uses the upper bound
$$
 W_n(q,c)\le w_n(x,y,r)=
 \frac1{n+1}\min\left(\frac2{2-y},\,1+\sqrt{\frac{x}{x-r}}\right)-1 ,
$$
omitting the second term of the minimum if $x\le r$. The first uses $c\le U(q)=4-4/q$ and the second uses monotonicity of $q/(q-c)$ in both arguments. Round radical upper bounds up on the grid of spacing $10^{-9}$.

Write $f(s,b,c,q)$ for the value in millionths from the [four-radius minorant](four.md), using mesh size 14 for short vertices and 10 otherwise. For finite lower bounds, the verifier rounds $s,b,c$ down on a grid of spacing $10^{-8}$ while keeping the regular minima. It rounds the resulting value down to multiples of $0.001$. All applications of Jensen use the convex minorant before these roundings.

## 2. Short vertices

Conditional on omitting one site from the seven-dimensional simplex the next squared radius $c$ is fixed. For $c\in[l,r]$, the remaining means satisfy
$$
 \mathbb E(b-b_0)\ge B=L_6(r)(l-c_0),\qquad
 \mathbb E(s-s_0)\ge L_5(U(r))B .
$$
For each interval $[x,y]$ of $q$ we verify with a common constant $g\ge0$ that
$$
 f(s_0+L_5(U(r))B,b_0+B,l,x)
 \ge P+\mu C_*(y)+g\,w_7(x,y,r)
$$
on a cover of $[c_0,U(y)]$ by intervals $[l,r]$. The left side is a lower bound for the conditional exterior mean and the right side is at least $P+\mu C_*(y)+g W_7(q,c)$. Averaging proves the desired bound by §1.

If $f(s_0,b_0,c_0,x)$ already exceeds the goal $P+\mu C_*(y)$ we use $g=0$ and need no further checks. Otherwise, when $w_7(x,y,c_0)<0$ the code tries $g$ equal to 1.03 times the deficit at that comparison point divided by $-w_7(x,y,c_0)$. The verifier bisects radial intervals as needed and aborts on failure at its depth limit.

## 3. Using the full angular discount

Use the angles $\theta,\beta$, doubled areas $w$, multiplier $h(b)$, and
$$
 d=\frac{K-1}{4K+1},\qquad
 S(\theta)=\big((K-1)2\pi/5-(K-1-d)\theta\big)_+
$$
of [the weighted proof](weighted.md) §3. Every long assignment $T$ will satisfy $T\ge P$ and on each transition edge
$$
 w(T-P)\ge \mu h(b)
 \max\{\gamma/2,\, d(\pi-\beta)-S(\theta_s)\},
 \qquad \gamma=\frac{K-1}{K}\frac\pi{10},
$$
where $\beta$ is the long incidence angle and $\theta_s$ is the short endpoint's exterior turn.

In a mixed polygon with a single short vertex, $\psi(\theta)\ge-\gamma$ by its two branches, so its two adjacent long incidences together cover any loss. If there are at least two short vertices, choose two transitions touching **distinct** short vertices. This is possible by taking both ends of a consecutive run with at least two members, or one transition at each of two isolated short vertices. The sum of the short turns and the two selected long angles is at most $2\pi$. Since $\psi(\theta_s)\ge-d\theta_s+S(\theta_s)$, we may use the full discount $S$ on both selected transitions. Unused long incidences give nonnegative excess. Polygons with all vertices of the same type satisfy the bound exactly as in the weighted proof.

## 4. Long vertices

For $q\ge J$ assign $T=f(s_0,b,c,J)$ on a transition and $T=f(s_0,b_0,c_0,J)$ otherwise. These are valid individually even if the vertex is nonsimple. For $H\le q<J$ assign
$$
 T=f(s_0+L_5(b)(b-b_0),b,c,q)-
 (2-q)\big(16400 W_7(q,c)+39300 W_6(c,b)\big).
$$
The first term is covered in conditional mean on fixing the two omissions, by the transfer on the remaining simplex and Jensen. The two corrections have nonpositive mean by §1, first conditioning on the seven-dimensional simplex for $W_7$, and on the facet for $W_6$. The factor $2-q$ is fixed throughout this averaging. Thus at each long vertex the mean exterior fraction covers the mean assignment.

For $q\in[x,y]$, $b\in[i,j]$, $c\in[l,r]$, reduce $j$ to at most $U(r)$ and raise $l$ to at least $4/(4-i)$. For the conditional assignment the verifier lower bounds $T$ by
$$
 f(s_0+L_5(j)(i-b_0),i,l,x)
 -\max\{(2-x)M,(2-y)M\},
 \qquad M=16400 w_7(x,y,r)+39300 w_6(l,r,j).
$$
Above $J$ take $x=J$ for checking transitions since the long area and angle only increase. All other tests and the upper bound on $\theta_s$ for the discount use [the box estimates](weighted.md) §5. In particular transition tests need only $c\le U(H)$. For $U(H)\le c\le U(y)$ and $q\le J$ the code also checks $T\ge P$ independently. Endpoints of the covers can be included on both sides.

Summing the assignments over a period therefore proves an exterior fraction of at least $41/50000$. Apply [the earlier density conversion](../../flags/direct7.md) with $p=41/50000$ and $h=(p-0.0002805474856)/1.01$. The certified rational upper endpoint $79841756456121144387/252500000000000000000$ is strictly less than the displayed density bound.
