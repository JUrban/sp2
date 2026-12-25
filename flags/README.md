# A three-radius Voronoi estimate in dimensions 5, 6 and 7

**Update.** [The two-face refinement](feedback.md) supersedes the first two rows below and [the direct exterior calculation](direct7.md) supersedes the last row. Run **python flags/current.py** for the three latest endpoints.

We obtain the following strict upper bounds for the supremum of occupied volume fractions of congruent balls. The numerical improvements are small. No exact optimum is claimed.

| Dimension | Upper bound here | Supplied upper bound |
|---:|---:|---:|
|5|0.504437298764430|0.504437298798732|
|6|0.400339893692116|0.400339961750010|
|7|0.316372279971182|0.316373915453256|

Run **python flags/check.py** from the project root for all finite arithmetic in this refinement. It imports the turn and moment checks from [Kravatskiy's vertex transfer][V]. That argument is the starting point for the proof. We average **two** preceding radii over the full Delaunay simplex and retain **three** varying radii in a jointly convex exterior integral. In dimension seven we also use a second threshold, a derivative estimate by monotone weighting and the exact form of the density quadratic.

The statements use the pointwise cropped-cell estimates of Li [in 5D][L5] and [in 6D][L6], and the area lemma, reference integral and local certificates of the [7D preprint][S]. These are explicit inputs. The checker here does not rerun those large certificates. As with all recent results in this project, the argument and its inputs merit independent checking.

## 1. Geometric setup

Rescale to unit balls. Work with saturated cubic-period packings, summing over a period. Repeating large cubes with a guard strip of width two and saturating on the flat torus suffices by the usual boundary estimate. The same reduction for ball windows follows by subdividing into large cubes much smaller than the window.

Use the complete flags of faces of each Voronoi cell, starting at the entire cell. In coordinates relative to its site, let $p_i$ minimize norm on the face of codimension $i$. Successively coning each face from that point partitions the cell up to null sets. Put

$$
 a_i=2i/(i+1),\quad (b_0,c_0,a)=(a_{n-2},a_{n-1},a_n),
 \qquad (b,c,q)=(|p_{n-2}|^2,|p_{n-1}|^2,|p_n|^2).
$$

The centroid inequality for $i+1$ active sites gives $|p_i|^2\ge a_i$. Also $p_i\cdot p_j\ge |p_i|^2$ for $i\le j$ by minimality along the segment. Use **flag volume** as weight in all averages. In particular with a fixed prefix down to a two-face the remaining weights are proportional to twice the incidence triangle areas $w$. These facts and the following short-vertex geometry are detailed in [the flag lemma][A] and [the transfer proof, §1][V].

For $q<2$ the $n+1$ nearest sites form a simplex. Their displacement vectors from the vertex have strictly negative mutual dot products, which precludes an affine dependence by separating positive and negative parts. The circumcentre of any subsimplex lies in its relative interior. Indeed projection of the vertex onto that convex hull cannot omit a site, since the dot product of the projection vector with an omitted vector would be negative. Thus this is the affine projection and all its distances to the chosen sites agree. If its squared radius is $s$, every outside site has squared distance at least $4-s>s$ from the projection by averaging with the barycentric weights. Consequently the pivots are these actual circumcentres and every ordering of the nearest sites gives a flag ending at this vertex. On adding a site the new radius squared is at least $4/(4-s)$ by the bisector equation and Cauchy–Schwarz. In particular
$$
 4/(4-b)\le c\le 4-4/q.
$$

## 2. Two transfers at one vertex

Fix $q<H<2$. Write $E$ for the sum of all squared edge lengths minus four per edge, and $t=1-H/2$. Let $e>0$, $x=1+e/4$ and $M=x+(2-x)^2/(4-x-b_0)$ with positive denominator and $M\ge H$. Then
$$
 E\ge L(q-a),\qquad L=e/(M-a).
$$
For $E\ge e$ this is immediate. Otherwise write the squared metric as a convex combination of the regular metric and the metrics stretching just one squared edge by $e$. The latter are realizable by placing the pair and remaining regular simplex in orthogonal subspaces with their centres separated perpendicularly by $\sqrt{4-x-b_0}$. Equating distances gives circumradius squared $M$. The squared circumradius of a simplex with Gram matrix $G$ based at a site is the supremum over $z$ of $z^T\operatorname{diag}G-z^TGz$. This proves convexity and the inequality.

The flag simplices ending at the vertex, across the incident cells, form the circumcentric subdivision of the whole Delaunay simplex. The probability of omitting site $i$ at the penultimate stage is its circumcentre barycentric coordinate, by comparing pyramid volumes over facets. Inside that facet the conditional probabilities follow the same rule, since its pieces share one height. Each such probability is at least $t$, since a squared radius $s\le q$ and weights $\lambda_j$ obey $2s=\sum_j\lambda_j|y_i-y_j|^2\ge4(1-\lambda_i)$.

An edge survives one omission in $n-1$ ways, and two ordered omissions in $(n-1)(n-2)$ ways. On a face with $m$ sites the centroid identity bounds the squared circumradius from below by $a_{m-1}$ plus its retained excess divided by $m^2$. Therefore, at this vertex,
$$
 \mathbb E_v(c-c_0)\ge k_c(q-a),\qquad
 \mathbb E_v(b-b_0)\ge k_b(q-a),\qquad
 k_c=Lt(n-1)/n^2,\quad k_b=Lt^2(n-2)/(n-1).
$$
This uses the joint distribution of the omissions. Independence would be unjustified.

## 3. Convexity in all three radii

Write $R$ for the **squared** crop radius. With uniform barycentric coordinates on a flag simplex let $T_i$ be their successive tail sums, $T_0=1$, $T_{n+1}=0$. Its squared norm is bounded below by
$\sum_i A_i(T_i^2-T_{i+1}^2)$
for $A_i=a_i$ through $i=n-3$ and the remaining entries $b,c,q$, or any coordinatewise smaller comparison entries. Let $f(b,c,q)$ be the probability that this comparator exceeds $R$. The $T_i$ have constant density $n!$ on their ordered simplex.

Set $m=n-2$, $T_m=r$, $T_{m+1}=rt$, $T_{m+2}=ru$ with $0\le u\le t\le1$, and $y_i=T_{i-1}^2-T_i^2$ through $i=m$. Define
$$
 W=b+(c-b)t^2+(q-c)u^2,\qquad x=W-R.
$$
The condition is $\sum_{i=1}^m(W-a_{i-1})y_i<x$. Since $R>a_{m-1}$, the integral is zero at $x\le0$. For $x>0$ put $p_i=x/(W-a_{i-1})$, $y_i=p_i v_i$, $Z_i=\sum_{j\le i}p_jv_j$. The new $v_i$ are nonnegative with sum at most one. The Jacobian $r^2$ from the two final variables leaves a factor $r$ when changing $r$ to $r^2$. Thus $f=\iint K(W)\,du\,dt$ over the triangle, with
$$
 K(W)=\frac{n!}{2^m}\int G\,dv,\qquad
 G=\prod_{i=1}^m p_i\ (1-Z_m)^{1/2}
 \prod_{i=1}^{m-1}(1-Z_i)^{-1/2}.
$$

With dots denoting $x\,d/dx$, let $e_i=-\dot{(1-Z_i)}/(1-Z_i)$. This is the mean of $p_j$ under weights proportional to $v_j(1-p_j)$ for $j\le i$, assigning the unused mass to $p=0$. Hence $0\le e_i\le p_i$ and $\dot e_i=\mathbb E[p(1-p)]-\operatorname{Var}p$ lies in $[-1/4,1/4]$. For $W\le H'$,
$$
 S=\dot G/G=\sum(1-p_i)+\tfrac12\sum_{i<m}e_i-\tfrac12e_m,
 \qquad s(H'):=\sum_{i=1}^m\frac{R-a_{i-1}}{H'-a_{i-1}}-\tfrac12\le S\le m,
 \quad -3m/8\le\dot S\le m/8 .
$$
The checker verifies $s(H')>2$ and $s(H')(s(H')-1)>3m/8$ at the required upper endpoints. Thus $G'>0$, $G''=G(S^2-S+\dot S)/x^2>0$. Zero extension is convex since $G=O(x^m)$ there. On compact positive ranges all derivatives used are bounded. Integration and the nonnegative affine weights of $W$ now give joint convexity and coordinatewise monotonicity of $f$. This calculation extends the [seven-dimensional integral][I].

## 4. Dimensions five and six

Use $H'=H$ and the following rational parameters. Put $Q=b_0+2(2-b_0)^2/(4-b_0)$.

| $n$ | $R$ | $H$ | $e$ | exterior target $p$ |
|---:|---:|---:|---:|---:|
|5|1.69|1.708|1.25|$5.13\cdot10^{-10}$|
|6|1.67|1.765|1.8|$1.64\cdot10^{-6}$|

Call a vertex short if $q<H$. Put $A(q)=f(b_0,c_0,q)$. By Jensen at each short vertex and §2, we can assign to all its flags the same fraction
$$
 B(q)=f(b_0+k_b(q-a),c_0+k_c(q-a),q)
$$
without increasing the global sum of guaranteed exterior volumes. This assignment holds in aggregate across cells. Long flags receive $A(H)$. The function $B$ is increasing in the weak sense and convex.

Here is a lower bound for $B(Q)$. Write $\bar b,\bar c$ for its first two arguments and $z=\min(R,\bar c)$. The [deficit-coordinate integral][D] gives
$$
 B(Q)\ge A(Q)\frac{Q-b_0}{Q-\bar b}\frac{Q-c_0}{Q-z}
 \left(1+\frac{\bar c-z}{Q-z}\right).
$$
Indeed when all preceding entries are at most $R$, put $D_j=Q-A_j$ for $j<n$. Change variables in the barycentric simplex by $D_j\lambda_j=S w_j$, $\sum w_j=1$. Then squared norm is $Q-2S+S^2\sum_{i,j}w_iw_j/\max(D_i,D_j)$. The first crossing of $R$ is at most $Q-R\le\min D_j$, hence is feasible. Up to the boundary of the simplex the expression is nonincreasing because $S\sum_{i,j}w_iw_j/\max(D_i,D_j)\le S\sum_iw_i/D_i\le1$. Raising a preceding entry can only increase the first crossing and changes the volume factor by the corresponding inverse-deficit ratio. This gives the first two ratios, including at $z=R$ by continuity. If $\bar c>R$, the same ratio comparing $R-h$ to $R$ gives left derivative at least $f(\bar b,R,Q)/(Q-R)$ in the second coordinate. Convexity gives the last factor. The checker uses the first 31 nonnegative terms of the [Catalan moment formula][D] for $A(Q)$, obtaining $B(Q)>p$.

Regroup by two-face. The [turn estimate, §3][V], checked here by **turns**, ensures at most four short vertices. With only short vertices, the weighted average of $q$ is at least $Q$. In fact with $\beta$ the incidence angle at the face pivot, $t=\tan\beta$, $d^2=(2-b)^2/(4-b)$ and $\eta=(c-b)/d^2\ge1$, the orthogonal pivots give
$$
 w(q-b-2d^2)/d^4=\eta t(\eta(1+t^2)-2)\ge t^3-t\ge4(\beta-\pi/4).
$$
The last inequality is the tangent of a convex function of $\beta$. The angles sum to $2\pi$ over at most eight incidences, and $b+2d^2$ increases for $b\ge b_0$. Jensen now proves the target.

In a mixed polygon only short vertices with $q<Q$ can lose. If there are any, locate the smallest $q$ in one of 20 equal closed intervals $[x_i,y_i]$ partitioning $[a,Q]$ in increasing order. Then by §1, $b\le B_i=4-4/(4-4/y_i)$. At either of at least two transitions from short to long, the edge pivot is internal. The long incidence has weight at least
$$
 W_i=\sqrt{\min_{z\in\{c_0,4-4/H\}}(z-B_i)(H-z)}
$$
by the right triangle formula and concavity. Both incidences together at a short vertex have weight at most $q-b$, by the same formula. The loss per vertex is therefore at most
$\max_{j\ge i}(y_j-b_0)(p-A(x_j))_+$.
The checker verifies that twice $W_i(A(H)-p)$ beats four such losses, using 16 terms for $A(x_j)$ and 31 for $A(H)$. Conditioning on the smallest radius keeps the weight and loss estimates consistent.

The cropped volumes thus total at most $1-p$ times the period volume. By [Li's endpoints][L5] [in both dimensions][L6], multiply respectively $0.504437299023206166$ and $0.400340550250618$ by $1-p$ to obtain the bounds in the table.

## 5. Dimension seven

Take $R=1.62$, $Q=37/21$, $H=1.8$ and $H'=1.814$. Write $F=f(b_0,c_0,Q)\ge F_0=0.0002805474856$ by the [reference quadrature][I]. Our $W$ is the variable in that paper plus $8/5$. Let $(B,I,J)$ denote the gradient of $f$ there. The tangent at this point gives
$$
 f(b,c,q)\ge F_0+B(b-b_0)+I(c-c_0)+J(q-Q)
$$
whenever the arguments are at most $H'$. Use the actual arguments below $H'$ and $(b_0,c_0,H')$ for $q\ge H'$.

### Controlling the three derivatives

At the reference point put $d=b_0-R$, $e=c_0-b_0=Q-c_0$ and $x=d+e(t^2+u^2)$. The derivatives are the integrals of $K'(R+x)$ weighted by $1-t^2,t^2-u^2,u^2$ respectively. We prove
$$
 I\ge0.86J,\qquad B\ge0.48J,\qquad
 J\ge s(Q) F_0
 \frac{d/6+e(1/9+1/15)}{d^2+4de/3+e^2(2/5+2/9)}=:J_0 .
$$
Throughout we use the elementary fact that multiplying a probability density by a positive increasing function and normalizing increases the mean of any increasing function. Integrate the product of the two differences at two independent samples to prove it. A decreasing multiplier reverses the inequality.

By §3, $d\log G'/d\log x=S-1+\dot S/S<5$, so $K'(R+x)/x^5$ is decreasing. For fixed $t$, substitute $z=u/t$. As a function of $z$, $K'$ divided by $(1+pz^2)^5$ is decreasing for $p=e/(d+e)$, since $et^2/(d+et^2)\le p$. Thus the weighted mean of $z^2$ under $K'$ is at most that under this polynomial. The latter is below $1/1.86$ by binomial integration. This proves $I\ge0.86J$. Next fix $z$ and integrate in $y=t^2$, which has constant measure since $du\,dt=dz\,dy/2$. Here $K'$ divided by $(1+2ey/d)^5$ decreases in $y$. The same argument bounds the ratio of the integrals of $1-y$ and $y$ against $K'$ from below by the ratio for this polynomial, which exceeds $0.48/1.86$. This yields $B\ge(0.48/1.86)(I+J)$.

Finally $K'\ge s(Q)K/x$ and $K/x^2$ increases in $x$ by §3. On the triangle with uniform probability, the conditional mean of $u^2/x$ at fixed $x$ increases with $x$. To see this, write $t=r\cos\theta$, $u=r\sin\theta$. Given $r$, the angle is uniform from zero to $\pi/4$ if $r\le1$, and from $\arccos(1/r)$ to $\pi/4$ otherwise. Both $r^2/(d+er^2)$ and the mean of $\sin^2\theta$ increase. The same conditional means hold under any radial weighting. Hence weighting by $K$ gives mean at least that under $x^2$. The latter is $\mathbb E(xu^2)/\mathbb E(x^2)$, the displayed fraction, by $\mathbb E(t^{2i}u^{2j})=1/((i+j+1)(2j+1))$. This proves the claimed lower bound on $J$.

### Combining the estimates

Use the [area lemma][A] with its own threshold $H$. Its conclusion is that the global volume mean of $\ell$ is nonnegative, where $\ell=q-Q+(c-c_0)/2$ for $q<H$ and $\ell=H-Q$ otherwise. Put $\lambda=0.26$. We claim that the mean exterior fraction is at least
$$
 F_0+J\big((1+\lambda)\mathbb E\ell+\lambda(Q-a)\big)
 \ge F_0+J_0\lambda(Q-a).
$$
It suffices to compare the tangent to the expression on the left separately at each vertex, averaging the flags ending there.

* For $q<H$ use §2 with $e=2$ in its notation, so $k_c=24/49$ and $k_b=1/3$. The desired comparison reduces to $(0.86-(1+\lambda)/2)k_c+0.48 k_b\ge\lambda$.
* For $H\le q<H'$ apply §2 with threshold $H'$ and $e=2.4$. The new $k_c$ satisfies $0.86 k_c\ge\lambda$, and $q\ge H$ suffices.
* For $q\ge H'$ the claim follows from $H'-H\ge\lambda(H-a)$.

This use of the larger threshold in the second case is valid because the vertex subdivision still exists for $q<2$. The polygon inequality itself is unchanged.

### Converting to density

In the [local assembly][G], sum the cropped-volume inequalities **before** applying the exterior estimate. The triangle terms cancel over a period, and Poisson summation gives the same quadratic $P(\rho)$ in centre number density, now bounded above by $1-F_0-g$ with $g=J_0\lambda(Q-a)$. The cited preprint establishes positive linear coefficient, zero constant term and $P(U/V)>1-F_0$ for $U=0.316373955$ and $V=16\pi^3/105$. Its quadratic term at that point equals
$$
 (U/V)^2(4\pi/7)^{7/2}\cdot16803837047543/200000000000000<0.01 .
$$
With $h=g/1.01$, we have $P((1-h)U/V)>(1-h)(1-F_0)-0.01h(1-h)>1-F_0-g$. Monotonicity gives the stated result. All three rounded endpoints are strictly above the corresponding exact estimates, so the strict inequalities survive taking suprema.

[V]: https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82/research/vertex_transfer_20261225
[D]: https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82/research/d6-full-flag-exterior-20261214
[L5]: https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D5-D7/data/D5/endpoint-2026-11-25.json
[L6]: https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D5-D7/data/D6/endpoint-2026-11-25.json
[S]: https://github.com/janahesse580-star/sphere-packing-7d/tree/cdcbd96729f96af0f2a95ff294624ad380a4825d
[A]: https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/flags.tex
[I]: https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/exterior.tex
[G]: https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/assembly.tex
