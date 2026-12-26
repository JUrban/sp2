# A pointwise four-dimensional Voronoi bound

**Update.** The [quantitative union bound](GLOBAL.md) increases Li’s four-dimensional cubic-count surplus coefficient by 8.6% for arbitrary finite configurations.

For a packing of unit balls in $\mathbb R^4$, let $P$ be the Voronoi cell of a center $o$, intersected with $B(o,\sqrt2)$. Put
$$
 W=\sum_{y\ne o}\left(\frac{(2\sqrt2-|y-o|)_+}{2\sqrt2-2}\right)^3 .
$$
We prove the pointwise estimate
$$
 |P|\ \ge\ 7.87458+0.117228(24-W).
 \tag{1}
$$
In particular $|P|\ge 7.87458$ and the local occupied fraction $(\pi^2/2)/|P|$ is **below 0.626674972**, by [Kevin Li's cubic count theorem][count], $W\le24$. This is the only external certificate needed for the latter conclusion. We did not replay the proof of that input. Inequality (1) itself has a self-contained verification here.

For comparison, [Kravatskiy's flag calculation][prior] gives the pointwise bound $0.627821923471$ on the fraction in the **full** cell. [Aquila][aquila] reports the sharp lower bound of 8 for every full cell. The affine surplus in (1) exceeds 8 when $W\le22.93$. For the **global** packing problem [Li][li] and [Jaswal][jaswal] already report the sharp $\pi^2/16$, attained by $\sqrt2D_4$. Their volume arguments can sum contributions from several centers. We keep the center fixed, even when averaging over flags. In particular (1) is a local improvement on the cited flag bound. It has no bearing on the optimal value of the global density.

Run `venv/bin/python sprint/a08/verify.py` from the project root (Python, python-flint and NumPy). The verification uses integer arrays with Python objects, and rational polynomials. No numerical optimizer or numerical quadrature is needed.

## 1. Partition and angles

Translate $o$ to the origin. Only finitely many sites within $2\sqrt2$ matter. Start with $P$ and cone its boundary from $o$. Continue on each planar part of that boundary, coning from its point nearest $o$. Stop at spherical pieces or vertices. Boundaries shared between pieces, and any lower-dimensional ties on a spherical part, have zero measure in the relevant integration.

Here are details justifying the flags so obtained. At a point $z$ with $|z|<\sqrt2$, the sites tied for nearest have strictly negative pairwise dots after translation by $-z$. They are affinely independent, since otherwise separating the positive and negative parts of a dependence writes the same vector in two ways with negative mutual dot. For each nonempty subset of these sites, its circumcenter is in the relative interior of its hull. Indeed the point in that hull closest to $z$ cannot omit a site, since its vector from $z$ would have negative dot with that omitted vector, contradicting minimality. It is therefore the affine projection. For its squared radius $x$ and circumcenter $p$, every other site $w$ has
$$
 |w-p|^2+x\ge4
$$
by averaging distances squared to the subset using the circumcenter barycentric coordinates. Thus the circumcenter gives a relative interior pivot of the corresponding face whenever the subset contains $o$. The face where this subset ties is locally cut out by independent equations. Every ordering starting at $o$ therefore occurs. In particular, when passing to a face one dimension smaller inside the ball a single site is added. For a terminal vertex in the open ball all five tied sites occur. These observations also justify coning a curved face, which is an intersection of a Euclidean ball with finitely many half-spaces in its affine span.

In a branch having a first planar facet, denote the pivots by $p_0=o,p_1,\ldots$ and put
$$
 (x_1,x_2,x_3,x_4)=(1+s,b,c,d)
$$
for their squared radii, filling missing entries with $2$ when the branch terminates on the sphere. The successive increments are orthogonal up to and including the displacement to a spherical endpoint. For $i+1$ sites the centroid identity gives $x_i\ge 2i/(i+1)$. Also $x_{i-1}\le4-4/x_i$. Indeed, if the new pivot is distance $h$ from the preceding one, the added site lies at distance at most $\sqrt{x_i}+h$ from the old pivot. Thus $4\le x_{i-1}+(\sqrt{x_i}+h)^2=2x_i+2h\sqrt{x_i}$, proving the claim by squaring. The padded entries satisfy this too.

Write
$$
 V=7.87458,\qquad B=0.117228,\qquad A=V+24B.
$$
For each branch score its volume minus $A$ times its fraction of all directions at $o$, plus $B$ times the cubic weight of its first neighbor times the fraction of directions in the facet at $p_1$ covered by that part of the facet. With no facet omit this last term. The fractions at $o$ total one. For each positive-weight neighbor the midpoint is an interior facet pivot by the preceding distance estimate, so its transverse fractions total one too. The summed score is $|P|-A+BW$. An initial spherical piece has volume per direction fraction $2\pi^2>A$.

For a facet branch use expectation $\mathbb E$ in $u,v\in[0,1]$ with density $2u$. Set
$$
 q=b-1+(c-b)u^2+(d-c)u^2v^2,\quad
 J(s,q)=\int_0^1\frac{z^2\,dz}{(1+s+(q-s)z^2)^2},
$$
$$
 W_1(s)=\frac1{\sqrt{1+s}}\left(\frac{\sqrt2-\sqrt{1+s}}{\sqrt2-1}\right)^3,
 \qquad
 K(s,q)=1-\frac{6A}{\pi^2}J(s,q)+\frac{3B W_1(s)}{\pi(q-s)^{3/2}}.
$$
The branch score divided by volume is $\phi=\mathbb E K(s,q)$. For clarity, in a uniform point of its three-dimensional facet piece take the coning parameters $z,u,v$ in order. Their densities are $3z^2,2u,1$, by the radial Jacobian for coning from an interior pivot to a planar base or concentric sphere. If coning ends early on the sphere, the subsequent variables are unused. The squared distance to $o$ is $1+s+(q-s)z^2$, and the radial extent of the facet piece from $p_1$ along this direction is $\sqrt{q-s}$. Thus the fraction of directions at $o$ per unit four-volume is $6\mathbb E J/\pi^2$, by radial projection of the facet, whose height is $\sqrt{1+s}$. The transverse fraction per unit four-volume is $3\mathbb E[(q-s)^{-3/2}]/(\pi\sqrt{1+s})$ by integrating $r^2\,dr$ on each facet ray. These yield the formula, a version of [Li's angular calculation][cells].

## 2. Numerical inequalities used in the proof

Put
$$
 C=0.029374,\quad D=0.005043,\quad e=3-4/b,\quad t=2c-3,\quad k=5d/2-4,
$$
$$
 X=C(e-t/c)+D'\frac2c(e+2t/c-2k/d).
$$
The following estimates are checked in §5. In each row the inequality is $\phi\ge -2X/b+g s$ with the indicated $D'$.

| Range | $D'$ | $g$ |
|---|---:|---:|
| $d\le1.7$ | $D$ | $0.37$ |
| $1.7\le d\le1.8$, $c\le1.6$ | $0$ | $0.30$ |

Whenever $d\ge1.8$, or $d\ge1.7$ and $c\ge1.6$, we have $\phi\ge0$ directly. Overlap between cases at their boundaries is harmless. Every padded branch belongs to the direct case.

## 3. Averaging at one center

For a simplex $S$ of $n$ sites containing $o$, with squared circumradius $x<2$, let $\beta_i$ be the barycentric weights of its circumcenter, $\alpha=1-x/2$, and $\kappa=1-n\alpha$. Put $a_{ij}=|i-j|^2/4-1$ for distinct sites and $a_{ii}=0$. Define $U_S=\sum_{i<j}a_{ij}$ and $H_S=\sum_{j\ne o}a_{oj}$. Write
$$
 R_S f=\sum_{i\in S\setminus\{o\}}\beta_i f(S\setminus\{i\}),\qquad
 h_S=\beta_o-\alpha,\qquad w_S=R_S1=x/2-h_S.
$$
The operator is unnormalized. Applying it successively exactly weights the flags starting at $o$ by volume, with a final factor $1/2$ at the two-site edge. Indeed the subdivision of the whole Delaunay simplex by coning from its circumcenter gives fractions $\beta_i$ on deleting $i$ by the pyramid formula. Continue inside each facet with its own center, using the common height. The part retaining $o$ gives precisely the flags in §1 for this terminal vertex.

Averaging squared distances and using the triangle inequality for the weighted vectors from the circumcenter gives
$$
 \beta_i=\alpha+\sum_j\beta_j a_{ij},\qquad
 \alpha\le\beta_i\le1/2,\qquad 0\le h_S\le H_S/2 .
$$
In particular $\sum_i\beta_i\sum_j a_{ij}=\kappa$, and hence
$$
 R_SU=w_S U_S+\beta_o H_S-\kappa
 \le (x/2)U_S+\alpha H_S-\kappa,\qquad
 R_SH\ge(n-2)\alpha H_S. \tag{2}
$$
For the last inequality each incident edge survives $n-2$ permitted deletions.

We need a second bound which exploits the distinguished center. The variance with any probability weights $\lambda$ is at most $x$, since the displacement of the mean from the circumcenter accounts for the difference. Use $\lambda_o=\alpha$ and $\lambda_i=x/(2(n-1))$ elsewhere. Expanding $\sum_{i<j}\lambda_i\lambda_j|i-j|^2\le x$ gives
$$
 U_S-H_S\le\frac{n-1}{x}\kappa-\frac{2(n-1)\alpha}{x}H_S.
$$
Combining with (2) yields
$$
 R_SU\le\frac{n-3}{2}\kappa+\big(1-(n-1)\alpha\big)H_S. \tag{3}
$$
For a triangle $F$ of squared radius $b$ we also have $U_F\ge e$. This holds immediately if $U_F\ge1$. Otherwise in the variance at its true barycentric weights replace all excess by $U_F$ on the edge of largest weight product. For fixed mass on that edge the expression is maximized at equal weights on the two ends. With their total mass $z$ the maximum over $z$ of $4z(1-z)+(1+U_F)z^2$ is $4/(3-U_F)$. Thus $b\le4/(3-U_F)$.

## 4. Paying the correction terms

Consider one five-site simplex $P_5$ of squared circumradius $d$. Its nested faces through $o$ will be $T$ of size four and $F$ of size three. The two rows of §2 have respective upper bounds $(b_*,c_*,d_*)=(11/7,28/17,1.7)$ and $(1.5,1.6,1.8)$ by §1. Define $t_*=2c_*-3$, $k_*=5d_*/2-4$ and
$$
 X_*=C t_*/c_* + D'\frac83 k_*/d_*,\quad
 L_F=g(1-b_*/2)-\frac34X_* .
$$
Then $X\ge-X_*$. Since $s=H$ on an edge, applying (2) to $R_F\phi$ gives
$$
 R_F\phi\ge-X+(2h_F/b)X+g(1-b/2)H_F
 \ge -X+ L_F H_F .
$$
Here $F$ in $L_F$ refers to the stage, so the coefficient is constant across faces in the same row. The price $X$ increases in $e$, and we may replace $e$ by $U_F$ to get a lower bound on $-X$.

For $T$, use (3) and $w_T=c/2-h_T$ to obtain
$$
 R_T(U_F-t/c)\le(1-3\alpha_T+t/(2c))H_T .
$$
Instead using (2) and $h_T\le H_T/2$ gives
$$
 \frac2c R_T(U_F+2t/c-2k/d)
 \le U_T-2k/d+\frac2c(\alpha_T+k/d)H_T .
$$
Consequently
$$
 R_T R_F\phi\ge -D'(U_T-2k/d)+L_T H_T,
$$
$$
 L_T=L_F(2-c_*)-C\left(1-3(1-c_*/2)+\frac{t_*}{2c_*}\right)
 -D'\frac43(1/4+k_*/d_*).
$$
The checker verifies $L_F,L_T>0$ in both rows. For $d\ge1.7$ this completes the proof, taking the second row on tetrahedra with $c\le1.6$ if $d\le1.8$, and the direct estimate otherwise.

For $d<1.7$ take the first row for all tetrahedra. One more application of (3) gives
$$
 R_{P_5}(U_T-2k/d)\le (1-4\alpha_{P_5}+k/d)H_{P_5}.
$$
Therefore the final coefficient of $H_{P_5}$ is at least
$$
 3(1-d_*/2)L_T-D(1-4(1-d_*/2)+k_*/d_*).
$$
The checker verifies its positivity. This proves (1).

## 5. Arithmetic certificate

The script [verify.py](verify.py) certifies signs by tensor Bernstein coefficients, with [log](replay.log). For each variable first rescale the indicated interval to $[0,1]$. In degree $n$ the coefficient at index $i$ of the monomial of degree $j$ is $\binom ij/\binom nj$. Convert to these coefficients, clearing a common positive denominator. If the array has negative entries, split the box in two, cycling variables. For a left bisection transform each Bernstein line $a$ to $\sum_{j=0}^i\binom ij 2^{n-i}a_j$ at index $i$, which is the de Casteljau average scaled by $2^n$. Reverse input and output for the right child. Nonnegative coefficients suffice by the nonnegative Bernstein basis. Bounds for $\pi$ follow from the Machin identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ and alternating series.

First, the univariate polynomial $P(3q-2)$ with coefficients `poly` in the script bounds $K(0,q)$ from below. In the $J$ term use
$$
 (1+q z^2)^{-2}=\frac49\sum_{i\ge0}(i+1)((1-2q z^2)/3)^i
$$
through order 20 and bound the absolute tail with ratio argument $1/3$. Multiply by $z^2$ and integrate exactly. After replacing $\pi$ by the bounds in the unfavorable directions, substitute $q=y^2$ and multiply by $y^3$. The procedure `base_score` verifies the sign for $0.57735\le y\le1$, containing the required range.

The expectation of this polynomial is obtained in `integrated`. For a power $n=i+j+k$ of $3q-2$, the coefficient of $(3b-5)^i(3c-5)^j(3d-5)^k$ after integration is
$$
 \frac{\binom{j+k}{k}}{n+1}
 \sum_{\ell=0}^j \frac{(-1)^\ell\binom j\ell}{2k+2\ell+1}.
$$
This follows by integrating the multinomial terms in $u^2,v$ under uniform measure. In the two rows of §2 the sign of $b\mathbb E[P]/2+X$ is tested after multiplication by $bc^2d$. For the direct cases the test concerns $\mathbb E[P]$ alone.

Finally `shifts` proves $K(s,q)-K(0,q)\ge gs$ for $g=0.37,0.30,0.20$ on the respective ranges $q\le0.7,0.8,1$. Indeed
$$
 J(0,q)-J(s,q)=2s\int_0^1\!\int_0^1
 \frac{z^2(1-z^2)\,dz\,da}{(1+qz^2+as(1-z^2))^3}
 \ge\frac{4s}{15}\big(1+(3q+2s)/7\big)^{-3}
$$
by Jensen for $x^{-3}$, since the weighted mean of $z^2$ is $3/7$. With $\eta=\sqrt{1+s}-1\le s/2$ rationalization gives
$$
 W_1(s)=\frac{(1-s)^3}{(1+\eta)(1+(\sqrt2-1)\eta)^3}
 \ge\frac{(1-s)^3}{(1+s/2)(1+0.20711s)^3}.
$$
Set $q=y^2$, $s=y^2(1-z^2)$ with a new variable $0<z\le1$. Clear positive denominators, factor out $1-z$, and check the polynomial on the rational rectangles covering these ranges. It is concave in $\pi$, so both endpoints of its enclosure suffice. The procedure `errors` checks the remaining scalar comparisons including the volume-to-density conversion.

[count]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D4/latex/sections/local.tex
[cells]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D4/latex/sections/cells.tex
[li]: https://hexagonmath.org/pdf/2612.02146v1
[jaswal]: https://hexagonmath.org/pdf/2612.02584v1
[prior]: https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82/research/d4-d5-coupled-flag-exterior-20261214
[aquila]: https://hexagonmath.org/pdf/2612.04522v1
