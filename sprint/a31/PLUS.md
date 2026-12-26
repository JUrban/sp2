# A larger surplus in five dimensions

In [equation (1)](README.md) one can replace $0.000870$ by **$0.001145$**. In the same normalization this gives a lower bound of $10.43611684706035$ per center for the volume of the cropped union. Consequently the unrestricted density is strictly below **$0.504381954615335$** from the crop alone, or **$0.504377919559698$** with the independent [a19 exterior estimate](../a19/README.md) at $p=8\cdot10^{-6}$.

[plus.py](plus.py) imports the baseline verifier and runs the additional checks below. Use the same external input and software as in the [base proof](README.md). [Full log](plus.log).

~~~sh
venv/bin/python sprint/a31/plus.py
~~~

We give the changes to the proof, retaining its notation. Let $\tau=0.001145$.

## Triangle transfers

In (3) and [the pair calculation](PAIRS.md), increase the coefficient of $(1/2-u)_+$ in the edge part of $W$ from $0.00225$ to $0.003$. Multiply the nonedge part of $W$ by $1.465$. For eligible middle-middle corners retain $p=0.000070$. For eligible near-middle corners use a payment $p(d)$ depending on the middle side $d$.

| Middle side | $10^6 p(d)$ |
|---|---:|
| $2.01<d<2.06$ | 70 |
| $2.06\le d\le2.22$ | 120 |
| $2.22<d\le2.28$ | 77 |

[morepairs.py](morepairs.py) checks exactly the same comparisons with these changes.

* At a near-near corner retain $R+W$ and add $2p(t)$ for middle opposite side $t$. If $2.06\le t\le2.22$ then $0.38<u<0.49$, and if $2.22\le t\le B$ then $0.35<u<0.46$. The nonedge comparisons use the new factor throughout a revised subdivision of $[0.22,0.46]$.
* At a near-middle corner with $u\ge0.30$ and opposite side longer than $A$, require $p(d)$. With a middle opposite side require $p(d)+p/2$ regardless of angle. This leaves enough to pay for a middle-middle corner opposite a near side.

For a marked neighbor, [tangentd.json](tangentd.json) has six new witnesses for the subintervals with endpoints $A,2.06,2.14,2.18,2.22,2.25,B$. They use [the marked argument](COUNTS.md#one-middle-neighbor) with the new payments. All six lower bounds exceed $\tau$. The radial witnesses at $n\le44$ and $n\ge46$ already exceed $\tau$.

## A sharper frame estimate

With no middle neighbor and $n=45$, assume the modified $S_x<\tau$. For $l=2,4$ set
$$
 a_l=\phi(2)^TA_l\phi(2),\qquad w_l(d)=\phi(2)^TA_l\phi(d)/a_l,\qquad
 T_l=\sum_i w_l(d_i).
$$
Use the original $w=w_2$ comparison on near and far radii and the radial comparison for $w_4$ in [frame4.json](frame4.json), in the same format as frame.json. The verifier checks $w_4\ge w_2$ and $S_x\ge0.001T_4+C(c_0)+45r_*$ with the last two terms totaling more than $\tau-0.04792$. Thus $45\le T_2\le T_4<47.92$. As in the original comparison,
$$
 \left\|\sum_i w_l(d_i)Y_l(v_i)\right\|\le\sqrt{2\tau/a_l}
 <\begin{cases}0.215&l=2,\\0.24&l=4.\end{cases}
$$
In particular the near Gram matrix at degree one has operator norm below $(47.92+4\cdot0.215)/5<10$.

Represent $Y_2(v)$ by $\sqrt{5/4}(vv^T-I/5)$ in the 14-dimensional Euclidean space of traceless symmetric matrices. The weighted frame operator $F=\sum_i w_4(d_i)Y_2(v_i)Y_2(v_i)^T$ in an orthonormal basis dominates the unweighted near frame operator. By
$G_2^2=1/14+G_2/3+25G_4/42$,
$$
 \|F-T_4 I/14\|_{\rm Frob}^2
 =\tfrac13\left\|\sum_i w_4(d_i)Y_2(v_i)\right\|^2
 +\tfrac{25}{42}\left\|\sum_i w_4(d_i)Y_4(v_i)\right\|^2
 \le (0.215+T_4-T_2)^2/3+25(0.24)^2/42 .
$$
Here we expanded $\mathrm{tr}(F^2)$ and used the triangle inequality. Hence $\|F\|<5.25$. For $2\le l\le6$ take the Schur product of the degree-two near Gram matrix with the degree-$(l-2)$ one. It is bounded above by $5.25 I$, and the verifier expands $G_2G_{l-2}$ with nonnegative Gegenbauer coefficients. Keeping just the highest degree gives bounds $45/s_l$ for the respective operator norms, with
$$
 (s_1,\ldots,s_6)=(4.5,8,6,5,4.5,4).
$$

Apply [the angular count at 45](COUNTS.md#angular-count-at-45) with $s_l$ in place of the uniform $s_0$ in each harmonic degree and the two witnesses and common shift in [xrow.json](xrow.json). This replaces $0.000550$ in (4) by **$0.000670$**.

## A tighter four-cap lower bound

Use the proof of [the intersection estimate](CLIQUES.md#lower-bound-on-a-four-cap-intersection) with the same $a$, now assuming $0\le a\le1/28$. We obtain
$$
 V_4\ge 2.36\cdot10^{-6}(1-28a).
\tag{8}
$$
The larger interval poses no problem for the Neumann bound, which now gives $|\lambda_i-0.4|\le1.56a$, in particular $\lambda_i<0.456$. The derivative comparison gives $0.09-0.456a\le\delta\le0.09$. For $w_i=1/\lambda_i$ use
$$
 2.5-9.75a\le w_i\le2.5+11.35a .
$$
The same simplex moment formula bounds $\mathbb E q$ by
$$
 \frac{8(2.5+11.35a)^2+8((11.35+9.75)a/2)^2}{20(1-2a)}
 \le 2.5+35a .
$$
Use $z(0.225)>0.949$ and $|z'(c)|\le1/4$ on $[0,\infty)$. Thus the fourth power factor in the integral is at least $0.949^4(1-0.09\cdot35a/0.949)$. Bound the determinant factor from below by $(1-0.8a)/0.5591$ using the exponential estimate. The arithmetic mean of the four $\lambda_i$ is at most $0.4(1+0.23a)$ since $\sum_i\lambda_i\le1.6+0.4(2\cdot0.456)a$. Relative to their constant terms the reciprocal product and the power $\delta^{9/2}$ therefore lose at most $0.92a$ and $(9/2)(0.456/0.09)a$, respectively. All four factors retain a nonnegative lower bound. Adding the four relative losses costs less than $28a$. The product of the constant lower bounds exceeds $2.36\cdot10^{-6}$. This proves (8), trivially also for $a>1/28$.

## Overcount at multiplicity five

At a point covered by five caps the Bonferroni excess is four. Thus we can credit the entire volume (8) to every four-clique, subtracting only where **all five** four-subsets among the covering caps were credited. Those five neighbors form a five-clique. There are at most $7/5$ times as many five-cliques as four-cliques, since any extension of a given four-clique must be one of at most seven other common neighbors of a fixed pair in it.

The common cap volume of a five-clique is at most $11\cdot10^{-9}$. Indeed if there is a point in all five caps, it is at distance at most $1.3$ from all six sites including the central one. Their smallest enclosing ball has squared radius $q\le1.69$. Its center belongs to the convex hull of its boundary sites, since otherwise moving slightly toward the projection onto that hull reduces the maximum distance. Every pair of site displacements from the center has negative inner product, so no site can be omitted from this convex combination, by taking the inner product with an omitted displacement. All distances to the center equal $\sqrt q$. For each center weight $\beta_i$ the mean squared distance from site $i$ to a site drawn with those weights is $2q\ge4(1-\beta_i)$, so $\beta_i\ge0.155$.

The Gram matrix $F$ of the five unit directions has least eigenvalue at least $0.5-4(0.04)=0.34$ by comparison to the regular matrix. With $h_i=d_i/2$, the circumcenter has projections $h_i$, so $\lambda=F^{-1}h$ has entries $d_i\beta_i\ge0.31$ at the five neighbors. In the slack variables $s$ the intersection lies in $s\ge0$, $2\lambda^Ts\le1.69-q$ by dropping the positive quadratic. Since $q\ge5/3$ by the centroid bound, its volume is at most
$$
 \frac{(1.69-5/3)^5}{2^5\,5!\,0.31^5\sqrt{\det F}}
 <11\cdot10^{-9}.
$$

## Combination

Write $v=2.36\cdot10^{-6}$ and $h=2.344\cdot10^{-6}\le v-(7/5)11\cdot10^{-9}$. The Bonferroni excess now obeys
$$
 J_x\ge h K_4/24 -28v(204\mathcal E+36G).
$$
Use [the derivation of (6)](CLIQUES.md#three-clique-comparisons), where the verified constant before rounding exceeds $4880$. The increased factor on the nonedge part of $W$ is exactly $(h/24)\,15000000=1.465$. The pair checks for this factor are included in [morepairs.py](morepairs.py). The edge coefficient $0.003$ suffices for the $G$ costs. The new lower bound in (5) has constant $4880h/24$, with the same remaining terms since $E\le(17/4)\mathcal E$. Adding the angular bound gives $0.000670+4880h/24>\tau$, a contradiction.
