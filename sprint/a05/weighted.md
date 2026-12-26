# A weighted dihedral bound in dimension seven

For unrestricted congruent-ball packings in dimension seven the supremum of occupied volume fractions is **strictly below 0.316242565048599**. The guaranteed exterior fraction at squared crop radius $R=81/50$ is $0.000700$. This uses the external local cropped-volume and Fourier certificate of [the preceding bound](../../flags/direct7.md). This is a working proof subject to independent review.

Run `venv/bin/python -B sprint/a05/weighted.py` from the project root with assertions enabled and python-flint installed. The [replay](weighted.log) uses exact rationals and Arb real balls. A [second implementation](audit.md) checks the same endpoint using rationals throughout. This supersedes [my first dihedral proof](dihedral.md), [the block argument](blocks.md) and [the first estimate](initial.md). The transferable tools in this directory include the [four-radius minorant](four.md), [successive barycentric transfer](transfers.md) and a separate [hinge Gram proof of short-vertex counts](turn.md). The last proof is unnecessary for the following result.

## 1. Assignment and geometry

Use unit balls, the [periodic reduction and flag geometry](../../flags/README.md), and the [dihedral argument](../a19/README.md) §§1–3 of Astra 19 (commit a0b8044). Write $s,b,c,q$ for the last four squared radii of a flag, with minima $s_0=8/5,b_0=5/3,c_0=12/7,a=7/4$. Every average uses flag volume as weight. The exterior fraction of a simplex means the fraction lying outside the ball of squared radius $R$ about its initial site.

Throughout the calculation express fractions in millionths. The target is $P=700$. Set
$$
 H=1.873,\quad J=1.96,\quad K=1.85,\quad e=0.0011,\quad
 k=0.309,\quad \mu=265,\quad U(z)=4-4/z.
$$
A vertex is short for $q<H$, long otherwise. At each short polygon corner with exterior turn $\theta$ and two incident triangles of doubled areas $w_1,w_2$, assign both flags the value
$$
 P+\frac{\mu h(b)\psi(\theta)}{w_1+w_2},\qquad
 \psi(\theta)=\max\{\theta-\pi/2,(K-1)(2\pi/5-\theta)\},\qquad
 h(b)=(1-7(b-b_0))_+ .
$$
Here $h$ is new. It varies across the hinges of a simplex but stays fixed when summing over any one polygon.

Here are the facts used from the dihedral argument. At a short vertex put $t=1-q/2$, and write $\lambda_i$ for the circumcentre barycentric weights on its eight-site simplex. Let $E$ have zero diagonal and off-diagonals equal to squared edge excess over four divided by four. Then $B=(I-E)^{-1}\ge0$ entrywise, $E\lambda=\lambda-t\mathbf1$ and $B\mathbf1=\lambda/t$. Write $g_i$ for the lengths of the affine barycentric gradients and $D_g=\sum g_i^2\ge49/(8q)$. For the hinge omitting sites $i,j$, set $z=\cos\theta$. The gradient Gram matrix $(B-\lambda\lambda^T/t)/2$ gives
$$
 g_i g_j z=\tfrac12(\lambda_i\lambda_j/t-B_{ij}),\qquad
 \sum_{i<j}g_i g_j z=D_g/2,\qquad
 z\le Z(q,b)=\frac{q-b}{4-q-b}.
$$
By the hinge volume formula the mean assigned at the vertex equals
$$
 P+\mu\sum_{i<j}g_i g_j h(b)\sin\theta\,\psi(\theta).
$$
Finally $\sin\theta\,\psi(\theta)\le-z+e+K(z-z_0)_+$, with $z_0=((K-1)k+e)/K$. The numerical conditions of the dihedral argument are checked by [weighted.py](weighted.py).

## 2. Two bounds for the short-vertex sum

**A sharper sum over positive cosines.** For $i\ne j$,
$$
 \frac{t B_{ij}}{\lambda_i\lambda_j}\le\frac{3-2\sqrt2}{t}.
$$
Indeed, in column $j$ the maximum of $B_{ij}/\lambda_i$ is attained at $i=j$. Otherwise $B_{ij}=\sum_m E_{im}B_{mj}$ contradicts the maximum since $\sum_m E_{im}\lambda_m=\lambda_i-t$. Thus
$$
 B_{ij}\le\frac{\lambda_i-t}{\lambda_j} B_{jj}
 \le \frac{\lambda_i-t}{\lambda_j}\left(\frac{\lambda_j}t-B_{ij}\right).
$$
Rearrange and apply the symmetric inequality. For $m=\min(\lambda_i,\lambda_j)$ the ratio in question is at most $(1-t/m)/(2m-t)$, maximized for $m=t(1+1/\sqrt2)$. This proves the bound.

For $q\in[x,y]\subset[a,H]$ take $r=5.82(1-y/2)<1$, so $rB_{ij}\le\lambda_i\lambda_j/t$. Hence
$$
 \sum_{i<j} g_i g_j z_+
 \le\frac12\sum_{i<j}(\lambda_i\lambda_j/t-r B_{ij})
 \le \frac{7(1-r)}{16(2-q)}+\frac r2 D_g .
$$
The second step uses $\sum_{i<j}\lambda_i\lambda_j\le7/16$.

**Varying the hinge weight.** Define $M(q,b)=K(1-z_0/Z(q,b))_+$ and $M(q)=M(q,b_0)$. We claim
$$
 h(b)\sin\theta\,\psi(\theta)\le -z+e+M(q) z_+.
$$
For $z\le0$ this is immediate. Otherwise it suffices to prove
$$
 1-h(b)+h(b)M(q,b)\le M(q).
$$
This holds if $M(q)\ge1$ by $M(q,b)\le M(q)$. Put $q_1=1.83$. The checker verifies $M(q_1)>1$, $0<z_0<1/7$ and $M(q_1)>(112/9)(q_1-a)$. Since $M(q)=K(1+z_0-2z_0(2-b_0)/(q-b_0))$ is increasing and concave, for $a\le q\le q_1$ we have
$$
 M(q)\ge(112/9)(q-a)\ge 7(U(U(q))-b_0)\ge7(b-b_0).
$$
This uses $U(U(q))-b_0=4(q-a)/(3(q-1))$. It proves the required inequality if $M(q,b)=0$.

For $M(q,b)>0$, put $u=b-b_0$. Then $q-b>2z_0(2-q)/(1-z_0)$. Since $1-K+Kz_0<0$,
$$
 (1-M(q,b))(q-b)=(1-K+Kz_0)(q-b)+2Kz_0(2-q)
 \le \frac{2z_0(2-q)}{1-z_0}.
$$
The checker verifies $7(q_1-b_0)<K(1-z_0)$. Consequently
$$
 7u(1-M(q,b))\le\frac{2Kz_0(2-q)u}{(q-b)(q-b_0)}=M(q)-M(q,b),
$$
proving the claim.

Combining the two bounds and using $\sum_{i<j}g_i g_j\le7D_g/2$, the mean assigned at a short vertex is at most $P+\mu C_*(y)$ for
$$
 C_*(y)=\frac1{16}\left(-\frac{49(1-7e-rM(y))}y+\frac{7(1-r)M(y)}{2-y}\right).
$$
The checker verifies $1-7e-rM(y)>0$ before using the lower bound on $D_g$. The [successive transfer](transfers.md) and [four-radius minorant](four.md) supply a lower bound $F$ for the vertex mean exterior fraction, in millionths. The checker bisects $[a,H]$ until $F\ge P+\mu C_*(y)$ on each interval. Thus in aggregate at each short vertex the exterior covers the assignment.

## 3. Using both ends of a transition

Fix a flag prefix through a two-face. The remaining weights are proportional to doubled incidence triangle areas $w$. When there is a short vertex, the face pivot is interior. At either endpoint of an edge with a short endpoint, the edge pivot is interior and the angle $\beta$ of the incidence triangle at the face pivot satisfies
$$
 w=\sqrt{(c-b)(q-c)},\qquad \beta=\arctan\sqrt{(q-c)/(c-b)} .
$$
Each short turn $\theta$ equals the sum of the two incidence angles there, by orthogonality. All incidence angles at the face pivot sum to $2\pi$, including zero for degenerate triangles.

Put $d=(K-1)/(4K+1)$. Weighting the first branch of $\psi$ by $4d$ and the second by $1-4d$ gives $\psi(\theta)\ge-d\theta$. In fact the second branch gives the refinement
$$
 \psi(\theta)+d\theta\ge S(\theta)=\left((K-1)2\pi/5-(K-1-d)\theta\right)_+ .
$$
At a transition edge, let $\beta$ denote its long incidence angle, and write $\theta_s$ for the turn at its short endpoint. We will verify that every long assignment $T$ satisfies $T\ge P$, and at transitions
$$
 w(T-P)\ge\mu h(b)\left(d(\pi-\beta)-S(\theta_s)/2\right)_+ .
$$
Take any two transitions. The sum of the short turns and the two long incidence angles is at most $2\pi$. Each short corner participates in at most two of the selected transitions, so its surplus $S(\theta_s)$ covers all the discounts at that corner. Thus in a mixed polygon the assigned excess over $P$ sums to a nonnegative amount. For a polygon with only short vertices, the sum of $\psi$ is nonnegative by the first branch if there are at most four corners and the second if there are at least five. A polygon with only long vertices satisfies the bound individually. Thus the global mean assigned fraction is at least $P$.

## 4. Long vertices and the conditional transfer

Write $f(s,b,c,q)$ for the value in millionths from the four-radius minorant, using mesh size ten. When evaluating this function [weighted.py](weighted.py) first rounds $s,b,c$ down on a grid of spacing $10^{-8}$, keeping their regular minima, and rounds the output down to multiples of $0.001$. This remains a monotone lower bound. For $q\ge J$ assign $T=f(s_0,b,c,J)$ on a transition and $T=f(s_0,b_0,c_0,J)$ otherwise. This is valid individually even if the vertex is nonsimple. Its minimum exceeds $P$ and §5 checks the transition inequality.

For $H\le q<J$ take a certified interval $[x,y]\subset[H,J]$ containing $q$. Write $L_n$ for the decreasing coefficients proved in [the transfer lemma](transfers.md), $u=b-b_0$, $v=c-c_0$. The assignment before lower rounding is
$$
 \begin{aligned}
 T={}& f(s_0+L_5(b)u,b,c,x) \\
 &+15100\left(L_7(y)(x-a)-v\right)
 +28900\left(L_6(c)v-u\right).
 \end{aligned}
$$
The first term uses the lower bound on $s$ conditional on the two preceding omissions. Therefore it is covered in that conditional mean by Jensen for the convex minorant before rounding. The last correction has nonpositive mean conditional on the first omission. The other correction has nonpositive mean over the vertex. Thus the assignment is covered at each long vertex as well.

For clarity about interval choices, the checker can independently subdivide the $q$ range in the regions $c\le U(H)$ and $c\ge U(H)$. For a fixed $q$ take a common refinement and the same $x,y$ for both regions. Refining only increases the displayed lower bound. For $L_n$ the exact function may always be used in the theoretical assignment. Its rational approximations from below are used only for checking lower bounds on intervals.

## 5. Checking long incidences and converting to density

For $H\le x\le q\le y\le J$ use $c\le U(y)$ and check the transition inequality throughout $c\le U(H)$, which suffices for all transitions. For larger $c$ check just $T\ge P$. Above $J$ the angular test is needed only for a transition, hence only for $c\le U(H)$ and $b\le U(c)$ by the short endpoint. It suffices to use $q=J$ for this test by monotonicity of $w$ and $\beta$.

On a box $b\in[i,j]$, $c\in[l,r]$ reduce $j$ to at most $U(r)$ and raise $l$ to at least $4/(4-i)$. For the conditional assignment a lower bound is
$$
 f(s_0+L_5(j)(i-b_0),i,l,x)
 +15100\left(L_7(y)(x-a)-(r-c_0)\right)
 +28900\left(L_6(r)(l-c_0)-(j-b_0)\right).
$$
For the assignment above $J$ use $f(s_0,i,l,J)$. For a transition take
$$
 w^2\ge\max\{l-j,r-U(r)\}(x-r),\qquad
 \beta\ge\arctan\sqrt{(x-r)/(r-i)} .
$$
Indeed $c-U(c)$ is decreasing up to $c=2$.
For the discount take $h(b)\le h(i)$ and
$$
 \theta_s\le\arctan\sqrt{\frac{H-l}{\max\{l-j,r-U(r)\}}}
 +\arctan\sqrt{\frac{H-4/(4-i)}{4/(4-j)-j}}.
$$
The first angle is on the transition edge, while the other short incidence has squared edge radius at least $4/(4-b)$. Here $4/(4-b)-b$ decreases up to two. All bounds use rational arithmetic except the final transition test, which uses Arb for the radicals, arctangent and $\pi$. Depth limits cause failed verifications to abort.

Summing the assignments over a period therefore proves an exterior fraction of at least $7/10000$. Apply [the earlier density conversion](../../flags/direct7.md) with $p=7/10000$ and $h=(p-0.0002805474856)/1.01$. The certified rational upper endpoint $79851247674771144387/252500000000000000000$ is strictly less than the displayed density bound.
