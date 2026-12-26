# Two transition payments in dimension seven

For unrestricted congruent-ball packings in dimension seven the supremum of occupied volume fractions is **strictly below 0.316173759**. The guaranteed exterior fraction at squared crop radius $R=81/50$ is $0.000915$. This uses the external local cropped-volume and Fourier certificate of [the preceding bound](../../flags/direct7.md). This is a working proof subject to independent review.

Run `venv/bin/python -B sprint/a05/final.py` from the project root with assertions enabled and python-flint installed. The [first replay](final.log) uses exact rationals and Arb real balls. A [second implementation](audit.md) checks the endpoint with rational arithmetic throughout. Run `venv/bin/python -B sprint/a05/audit.py` for [its verification](audit_final.log).

## 1. Overview and parameters

Apply the [periodic reduction and flag geometry](../../flags/README.md) with unit balls. Four consecutive squared radii $s,b,c,q$ correspond to the three-face, two-face, edge and vertex of a flag. Their minima are $s_0=8/5,b_0=5/3,c_0=12/7,a=7/4$. Average with flag volume as weight. The exterior fraction of each flag simplex means the fraction lying outside the ball of squared radius $R$ about its initial site. Express these fractions in millionths.

We assign a value to each flag. At each Voronoi vertex the mean assigned value is at most the mean exterior fraction. At each flag prefix ending at a two-face the assigned mean is at least $P=915$. These two inequalities imply the result by summing over a period. No pointwise exterior improvement is imposed on individual cells.

Use the parameters
$$
 I=1.855,\quad H=1.878,\quad J=1.98,\quad
 K=1.85,\quad e=0.0011,\quad k=0.309,\quad \mu=416.
$$
Write $U(z)=4-4/z$. For $q<2$ the adjacent-radius bounds give $c\le U(q)$ and $b\le U(c)$. A vertex is short for $q<H$, long otherwise. At each short polygon corner with exterior turn $\theta$ and two incident triangles of doubled areas $w_1,w_2$, assign both flags the value
$$
 P+\frac{\mu h(b)\psi(\theta)}{w_1+w_2},\qquad
 \psi(\theta)=\max\{\theta-\pi/2,(K-1)(2\pi/5-\theta)\},\qquad
 h(b)=(1-7(b-b_0))_+ .
$$
Use [the weighted dihedral proof](weighted.md) §§1–2 through the formula for $C_*(y)$, with the parameters here. That proof builds on [Astra 19's dihedral argument](../a19/README.md), commit a0b8044. For a short vertex with $q\in[x,y]\subset[a,H]$ the assigned mean is at most $P+\mu C_*(y)$. The checker verifies the conditions on these constants again. The exterior comparison here replaces the last paragraph of §2 of the weighted proof.

## 2. Reciprocal weights and exterior comparison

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

Write $f(s,b,c,q)$ for the value in millionths from the [four-radius minorant](four.md), using mesh size 14 for $q<I$ and 10 otherwise. For finite lower bounds, the verifier rounds $s,b,c$ down on a grid of spacing $10^{-8}$ while keeping the regular minima. It rounds the resulting value down to multiples of $0.001$. All applications of Jensen use the convex minorant before these roundings.

### Short vertices with $q<I$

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
on a cover of $[c_0,U(y)]$ by intervals $[l,r]$. The left side is a lower bound for the conditional exterior mean and the right side is at least $P+\mu C_*(y)+g W_7(q,c)$. Averaging proves the desired bound by nonnegativity of the mean of $W_7$.

If $f(s_0,b_0,c_0,x)$ already exceeds the goal $P+\mu C_*(y)$ we use $g=0$ and need no further checks. Otherwise, when $w_7(x,y,c_0)<0$ the code tries $g$ equal to 1.01 times the deficit at that comparison point divided by $-w_7(x,y,c_0)$. The verifier bisects radial intervals as needed and aborts on failure at its depth limit.

### Short vertices with $I\le q<H$

For a fixed vertex let
$$
 \begin{aligned}
 B_1(b,c,q)&=f(s_0+L_5(b)(b-b_0),b,c,q),\\
 B_2(b,c,q)&=\min_{s_0\le s\le U(b)}\{f(s,b,c,q)-6720W_5(b,s)\},\\
 B_*(b,c,q)&=\max\{B_1(b,c,q),B_2(b,c,q)\}.
 \end{aligned}
$$
The mean exterior fraction conditional on the two preceding omissions is at least $B_1$, by the transfer on the remaining simplex and Jensen. It is also at least $B_2$, since $W_5$ has nonnegative conditional mean at the next omission. The maximum is therefore valid for the conditional mean. For $x\le q\le y$ the checker proves
$$
 B_*(b,c,q)\ge P+\mu C_*(y)+2310W_7(q,c)+4135W_6(c,b).
$$
Both reciprocal terms have nonnegative mean by conditioning on the simplex and the facet respectively. Hence averaging the displayed inequality proves the required exterior bound at the short vertex. The angular assignment itself is unchanged.

### Long vertices

For $H\le q<J$ assign
$$
 T=B_*(b,c,q)-(2-q)\big(16270W_7(q,c)+42000W_6(c,b)\big).
$$
The factor $2-q$ is positive and fixed at the vertex. As above, the mean exterior covers the mean assignment. For $q\ge J$ assign $T=f(s_0,b,c,J)$ on a transition edge (one with a short endpoint) and $T=f(s_0,b_0,c_0,J)$ otherwise. These are valid individually even if the vertex is nonsimple, using $c\le U(H)$ and $b\le U(c)$ at transitions. All long assignments satisfy $T\ge P$ by the checks below.

## 3. Two ways to pay across a transition

Fix a flag prefix through a two-face. The remaining weights are proportional to doubled incidence triangle areas $w$. When there is a short vertex, the face pivot is interior. At either endpoint of an edge with a short endpoint, the edge pivot is interior and the angle $\beta$ of the incidence triangle at the face pivot satisfies
$$
 w=\sqrt{(c-b)(q-c)},\qquad \beta=\arctan\sqrt{(q-c)/(c-b)} .
$$
Each short turn $\theta$ equals the sum of the two incidence angles there, by orthogonality. All incidence angles at the face pivot sum to $2\pi$, including zero for degenerate triangles.

Put
$$
 \gamma=\frac{K-1}{K}\frac\pi{10},\qquad
 V(\theta)=(K-1)(\pi/2-\gamma-\theta)_+ .
$$
The two branches of $\psi$ meet at $\pi/2-\gamma$ with value $-\gamma$, so $\psi(\theta)\ge-\gamma+V(\theta)$. At a transition write $\theta_s$ for the short endpoint's exterior turn and $\beta$ for the long incidence angle. Define
$$
 A=2\gamma-V(\theta_s),\qquad
 B=\max\{\gamma,(K-1)(2\pi/5-\beta)\}.
$$
The long assignment at this incidence will satisfy
$$
 w(T-P)\ge\mu h(b)\max\{\gamma/2,\min\{A,B\}\}.
$$
Both choices have a geometric justification, and different transitions in one polygon may use different choices.

With no short vertices the result follows from $T\ge P$. With only short vertices sum the first branch of $\psi$ for up to four corners and the second for at least five, using total turn $2\pi$. In a mixed polygon let $m$ be the number of short vertices. For $m\ge5$ the second branch on the short vertices already suffices since the sum of their turns is at most $2\pi$. For $m=1$ the two adjacent long incidences each give at least $\mu h(b)\gamma/2$ and the short corner loses at most $\mu h(b)\gamma$.

Suppose $2\le m\le4$. Select two transitions touching distinct short vertices. This is possible by taking both ends of a consecutive run with at least two members, or one transition at each of two isolated short vertices. Write $\beta,\beta'$ for their long angles. In units of $\mu h(b)$, the total short contribution above the target is bounded below both by
$$
 -m\gamma+\sum_{\rm short}V(\theta)
 \quad\text{and by}\quad
 (K-1)(2m\pi/5-2\pi+\beta+\beta').
$$
The second bound uses the angle sum at the face pivot. If $h(b)=0$, the conclusion holds directly. Otherwise choose a minimizing branch independently at each selected long incidence.

* Two choices of $A$ suffice by the first lower bound, since $m\le4$ and the two terms in $V$ are distinct.
* One choice of each suffices for $m\le3$ by the first bound and $B\ge\gamma$. For $m=4$, the second bound needs at most $(K-1)(2\pi/5-\beta)$ if $B$ was selected at $\beta$. The other long contribution is nonnegative.
* Two choices of $B$ suffice for $m=2$ by $B\ge\gamma$. For $m\ge3$ their sum is at least $(K-1)(4\pi/5-\beta-\beta')$, sufficient by the second lower bound.

Unused long incidences have nonnegative excess. This proves the claimed mean at each prefix.

## 4. Checking the incidence comparisons

On each box $q\in[x,y], b\in[i,j], c\in[l,r]$, reduce $j$ to at most $U(r)$ and raise $l$ to at least $4/(4-i)$. For $q<J$ use
$$
 B_*(b,c,q)\ge f(s_0+L_5(j)(i-b_0),i,l,x).
$$
In the short test for $q\ge I$, the upper bounds on the two reciprocal terms are $w_7(x,y,r), w_6(l,r,j)$. In the long test below $J$, lower bound $T$ by subtracting
$$
 \max\{(2-x)M,(2-y)M\},\qquad M=16270w_7(x,y,r)+42000w_6(l,r,j)
$$
from the lower bound on $B_*$. For transitions above $J$ take $x=J$, since the long area and angle only increase, and use $f(s_0,i,l,J)$. The checker tests the transition condition throughout $c\le U(H)$, which covers all transitions. For $U(H)\le c\le U(y)$ and $q\le J$ it also checks $T\ge P$ independently.

If the first estimate for $B_*$ is insufficient, the checker can instead use $B_2$ on the same box. This test is attempted only for $q<J$ and $i>1.82$, with $U(j)\le i$. Here $h(b)=0$, so no angular cost is needed. Cover $[s_0,U(j)]$ by subintervals $[a',d']$ and for each separately substitute
$$
 f(a',i,l,x)-6720w_5(i,j,d')
$$
in place of $B_*$. This lower bounds the expression being minimized over every admissible $s$ in the subinterval. Verifying the comparison on all the subintervals proves it for $B_2$. Failed comparisons lead to more subdivision of the original box.

For a transition put $X=\max\{l-j,r-U(r)\}$. Then
$$
 w^2\ge X(x-r),\quad
 \beta\ge\arctan\sqrt{(x-r)/(r-i)},\qquad
 \theta_s\le\arctan\sqrt{(H-l)/X}
 +\arctan\sqrt{\frac{H-4/(4-i)}{4/(4-j)-j}} .
$$
The first short angle is on the transition edge, while the other short incidence has squared edge radius at least $4/(4-b)$. Here $c-U(c)$ and $4/(4-b)-b$ decrease up to two. Use $h(b)\le h(i)$ in the payment test. All bounds use rational arithmetic except the final transition test, which uses Arb for radicals, arctangents and $\pi$. A failed check at a subdivision limit aborts the verification.

## 5. Converting to density

Summing the assignments over a period proves an exterior fraction of at least $p=915/10^6$. By [§5 of the previous proof](../../flags/README.md), for $V=16\pi^3/105$, $u=0.316373955$ and $F_0=0.0002805474856$, the increasing assembly quadratic $P_{\rm ass}$ in centre density satisfies
$$
 P_{\rm ass}(\rho)\le1-p,\qquad P_{\rm ass}(u/V)>1-F_0.
$$
It has zero constant term and its quadratic term at $u/V$ equals
$$
 \tau=(u/V)^2(4\pi/7)^{7/2}\frac{16803837047543}{200000000000000}<0.00292020.
$$
Take $d=0.316173759$ and $h=1-d/u$. Then
$$
 P_{\rm ass}(d/V)=(1-h)P_{\rm ass}(u/V)-h(1-h)\tau
 >(1-h)(1-F_0-0.00292020h)>1-p.
$$
The positive gap and continuity put the supremum of packing densities strictly below $d$.

Earlier stages are recorded in [the reciprocal proof](reciprocal.md), [weighted dihedral proof](weighted.md), [first dihedral estimate](dihedral.md) and [block proof](blocks.md). A [further gradient inequality](gradient.md) applies in all dimensions and is independent of this computation.
