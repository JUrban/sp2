# A seven-dimensional dihedral bound with angular discounts

For unrestricted congruent-ball packings in dimension seven the supremum of occupied volume fractions is **strictly below 0.316273889202560**. The guaranteed exterior fraction at squared crop radius $R=81/50$ is $0.000600$. This uses the external local cropped-volume and Fourier certificate of [the preceding bound](../../flags/direct7.md). This is a working proof subject to independent review.

Run `venv/bin/python -B sprint/a05/dihedral.py` from the project root with assertions enabled and python-flint installed. The [replay](dihedral.log) uses exact rationals and Arb real balls. This supersedes [the block argument](blocks.md) and [the first estimate](initial.md). The transferable tools in this directory are the [four-radius minorant](four.md), [successive barycentric transfer](transfers.md) and a separate [hinge Gram proof of short-vertex counts](turn.md). The last proof is unnecessary for the following result.

## 1. Short vertices

Apply the [periodic reduction and flag geometry](../../flags/README.md) with unit balls. Four consecutive squared radii $s,b,c,q$ correspond to the three-face, two-face, edge and vertex of a flag. Their minima are $s_0=8/5,b_0=5/3,c_0=12/7,a=7/4$. Use the volume of each flag simplex as weight. The exterior fraction of a simplex means the fraction lying outside the ball of squared radius $R$ about its initial site.

Throughout the calculation express fractions in millionths. The target is $P=600$. Set
$$
 H=1.88,\quad J=1.94,\quad K=1.85,\quad e=0.0011,\quad
 k=0.309,\quad \mu=204,\quad U(z)=4-4/z.
$$
A vertex is short for $q<H$, long otherwise. At each short vertex use [the dihedral charge](../a19/README.md) §§1–3, with $n=7$. Namely at a polygon corner with exterior turn $\theta$ and two incident triangles of doubled areas $w_1,w_2$, assign both flags the value
$$
 P+\frac{\mu\psi(\theta)}{w_1+w_2},\qquad
 \psi(\theta)=\max\{\theta-\pi/2,(K-1)(2\pi/5-\theta)\}.
$$
The mean over all flags ending at a given short vertex is at most $P+\mu C_*(q)$, where
$$
 Z(q)=\frac{q-b_0}{4-q-b_0},\quad z_0=\frac{(K-1)k+e}{K},\qquad
 C_*(q)=\frac1{16}\left(-\frac{49(1-7e)}q+
 \frac{7K}{2-q}(1-z_0/Z(q))_+\right).
$$
All required inequalities on $e,k,K$ are checked in [dihedral.py](dihedral.py). The function $C_*$ is increasing. For $q\in[x,y]\subset[a,H]$ the [successive transfer](transfers.md) and [four-radius minorant](four.md) supply a lower bound $F$ for the vertex mean exterior fraction, in millionths. The checker bisects $[a,H]$ until $F\ge P+\mu C_*(y)$ throughout. Thus in aggregate at each short vertex the exterior covers the assignment.

## 2. A reduced transition payment

Fix a flag prefix through a two-face. The remaining weights are proportional to doubled incidence triangle areas $w$. When there is a short vertex, the face pivot is interior. At either endpoint of an edge with a short endpoint, the edge pivot is interior and the angle $\beta$ of the incidence triangle at the face pivot satisfies
$$
 w=\sqrt{(c-b)(q-c)},\qquad \beta=\arctan\sqrt{(q-c)/(c-b)} .
$$
Each short turn $\theta$ equals the sum of the two incidence angles there, by orthogonality. All incidence angles at the face pivot sum to $2\pi$, including zero for degenerate triangles.

The assignments $T$ at long incidences will satisfy $T\ge P$ and, at short–long transitions,
$$
 w(T-P)\ge\mu d(\pi-\beta),\qquad d=\frac{K-1}{4K+1}.
$$
These suffice because $\psi(\theta)\ge-d\theta$, by weighting the first branch by $4d$ and the second by $1-4d$. In a mixed polygon take any two long transition incidences with angles $\beta,\beta'$. The sum of the short turns is at most $2\pi-\beta-\beta'$, so these two payments cover every loss. For a polygon with only short vertices, the sum of $\psi$ is nonnegative by the first branch if there are at most four corners and the second if there are at least five. A polygon with only long vertices satisfies the bound individually. Thus the global mean assigned fraction is at least $P$.

## 3. Long vertices and the conditional transfer

Write $f(s,b,c,q)$ for the value in millionths from the four-radius minorant, using mesh size nine. When evaluating this function [dihedral.py](dihedral.py) first rounds $s,b,c$ down on a grid of spacing $10^{-8}$, keeping their regular minima, and rounds the output down to multiples of $0.001$. This remains a monotone lower bound. For $q\ge J$ assign $T=f(s_0,b,c,J)$ on a transition and $T=f(s_0,b_0,c_0,J)$ otherwise. This is valid individually even if the vertex is nonsimple. Its minimum exceeds $P$ and §4 checks the transition inequality.

For $H\le q<J$ take a certified interval $[x,y]\subset[H,J]$ containing $q$. Write $L_n$ for the decreasing coefficients proved in [the transfer lemma](transfers.md), $u=b-b_0$, $v=c-c_0$. The assignment before lower rounding is
$$
 \begin{aligned}
 T={}& f(s_0+L_5(b)u,b,c,x) \\
 &+7100\left(L_7(y)(x-a)-v\right)
 +8900\left(L_6(c)v-u\right).
 \end{aligned}
$$
The first term uses the lower bound on $s$ conditional on the two preceding omissions. Therefore it is covered in that conditional mean by Jensen for the convex minorant before rounding. The last correction has nonpositive mean conditional on the first omission. The other correction has nonpositive mean over the vertex. Thus the assignment is covered at each long vertex as well.

For clarity about interval choices, the checker can independently subdivide the $q$ range in the regions $c\le U(H)$ and $c\ge U(H)$. For a fixed $q$ take a common refinement and the same $x,y$ for both regions. Refining only increases the displayed lower bound. For $L_n$ the exact function may always be used in the theoretical assignment. Its rational approximations from below are used only for checking lower bounds on intervals.

## 4. Checking long incidences and converting to density

For $H\le x\le q\le y\le J$ use $c\le U(y)$ and check the transition inequality throughout $c\le U(H)$, which suffices for all transitions. For larger $c$ check just $T\ge P$. Above $J$ the angular test is needed only for a transition, hence only for $c\le U(H)$ and $b\le U(c)$ by the short endpoint. It suffices to use $q=J$ for this test by monotonicity of $w$ and $\beta$.

On a box $b\in[i,j]$, $c\in[l,r]$ reduce $j$ to at most $U(r)$ and raise $l$ to at least $4/(4-i)$. For the conditional assignment a lower bound is
$$
 f(s_0+L_5(j)(i-b_0),i,l,x)
 +7100\left(L_7(y)(x-a)-(r-c_0)\right)
 +8900\left(L_6(r)(l-c_0)-(j-b_0)\right).
$$
For the assignment above $J$ use $f(s_0,i,l,J)$. For a transition take
$$
 w^2\ge\max\{l-j,r-U(r)\}(x-r),\qquad
 \beta\ge\arctan\sqrt{(x-r)/(r-i)} .
$$
Indeed $c-U(c)$ is decreasing up to $c=2$. All bounds use rational arithmetic except the final transition test, which uses Arb for the radicals, arctangent and $\pi$. Depth limits cause failed verifications to abort.

Summing the assignments over a period therefore proves an exterior fraction of at least $3/5000$. Apply [the earlier density conversion](../../flags/direct7.md) with $p=3/5000$ and $h=(p-0.0002805474856)/1.01$. The certified rational upper endpoint $79859157023646144387/252500000000000000000$ is strictly less than the displayed density bound.
