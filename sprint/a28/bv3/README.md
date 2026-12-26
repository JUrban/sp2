# Independent referee check of the cyclic BV3 average bound

I checked [the a09 strong argument](../../a09/strong/README.md), [a19’s weighted version](../../a19/bv3/README.md) and [a06’s matrix rescalings](../../a06/bv3/README.md) from neighbor geometry through the unrestricted volume fraction. The [independent verifier](independent.py) proves the angular BV3 statements with rational and integer arithmetic. The [packing checker](packing.py) rederives the shell and Fourier tests using those same cap witnesses. Neither checker imports the original proof or search code. I also ran the original verifier separately.

## Geometry and averaging

Normalize minimum separation to one. Connect two sites when their squared distance is below $T=1/(2(1-c))$, $1<T<2$. With two such squared lengths $a,b$ and opposite squared length $d\ge1$, the cosine $(a+b-d)/(2\sqrt{ab})$ increases in each adjacent argument because $a-b+d,b-a+d>0$. Hence neighboring directions at a site have inner products at most $c$. If $d\ge T$, the cosine is at most $1/2$. This includes the jump at $T$.

Write $M$ for the degree at one site and use $F,S,B,p,N$ of the [proof](../../a09/strong/README.md), where $S$ denotes the **sum** of the three cyclic placements of $F$. For fixed first direction the projected Gegenbauer kernel is positive semidefinite by the spherical addition theorem on its orthogonal complement. Each projected vector contributes its length to the power $k$, so a zero vector contributes zero for $k>0$ and the constant kernel remains at $k=0$. The matrix involving $G_k$ is a Gram matrix. Their Schur product has nonnegative entry sum. This proves positivity over all ordered triples, including coincidences.

A useful identity checks the bookkeeping. Put $A(x)=\sum_j a_jP_j^n(x)$ and $L=S/3+b_{11}$. Let $x_{ij}$ denote the neighbors' cosines, $x_{ii}=1$. Then
$$
\begin{aligned}
 &\sum_{i\ne j}p(x_{ij})+
   \sum_{i,j,h\ {\rm distinct}} L(x_{ij},x_{ih},x_{jh}) - M(M-N)\\
 &= \sum_{i,j}A(x_{ij}) + \sum_{i,j,h}F(x_{ij},x_{ih},x_{jh})
       +M(1,M-1)B(1,M-1)^t.
\end{aligned}
$$
Indeed, the three ways for two indices to coincide contribute $S(x,x,1)$ for each **ordered** distinct pair. All equal indices contribute $M F(1,1,1)$. The $b_{11}$ terms combine as $M(M-1)+M(M-1)(M-2)=M(M-1)^2$. Thus the right side is nonnegative, and if $L\le0$ on the Gram domain then the ordered pair sum is at least $M(M-N)$.

For the unweighted case assume $T\le11/10$. The pair sum over the whole graph is nonpositive. Wedges missing the opposite edge use $p\le0$ on $[-1,1/2]$. Every triangle with all three edges contributes twice the sum of its three angle evaluations. Divide its squared lengths by the smallest, giving $1,A_1,A_2$ with both parameters in $[1,T]$. The three cosines are in $[1-T/2,c]$ by monotonicity. For fixed $A_2$ one cosine is affine in $A_1$, and the other two have the form $x=(A_1+e)/(2\sqrt{A_1 b})$ with $|e|\le1/10$ and $1\le b\le11/10$. Direct differentiation gives
$$
 -\frac{x''}{(x')^2}=\frac{2\sqrt{A_1 b}(A_1-3e)}{(A_1-e)^2}
 \le \frac{2\cdot11\cdot14}{9^2}<4 .
$$
Thus the a06 conditions $p''>0$ and $p''>4p'$ suffice for separate convexity in both parameters. If $p'<0$, both terms in $p''(x)(x')^2+p'(x)x''$ are nonnegative since $x''<0$. These conditions follow also from the a09 tests $p'>0,p''>4p'$. Successive linear interpolation bounds the sum by the largest corner value. The three types of corners give exactly the three tests in the proof. All are strict.

Consequently $\sum M^2\le N\sum M$ and Cauchy–Schwarz bounds the mean by $N$, with the empty graph immediate. This is a mean over sites. In a periodic packing one may group ordered wedges into translation classes. A finite triangle has trivial stabilizer under translations, and the same six rooted oriented wedges occur for each triangle class. Equivalently, take a subperiod lattice with shortest translation larger than four times the cutoff before summing. The density proof uses this periodic mean, so it needs no assumption about missing neighbors across a finite window boundary.

## Coupled inner-shell corrections

The argument for [coupled witnesses](../../a09/strong/README.md) compares **linear combinations** of mean counts. It need not bound each count by its corrected denominator. For squared cutoffs $L<T$, let $q=\sum_{j\ge0}q_jP_j^n$ have nonnegative coefficients. Add $q$ to $p$ when both adjacent squared lengths are below $L$. The extra off-diagonal sum is at least $q_0M_L^2-q(1)M_L$ by the addition theorem. For an absent opposite edge the modified polynomial $f=p+q$ is only needed up to $1-T/(2L)$ by monotonicity of the cosine. For a complete triangle consider the actual three squared lengths. With at most one inner side the previous proof applies. With three inner sides the sum uses $f$ for each angle throughout $[1,L]^3$. With two inner sides the sum uses $f$ only opposite the outer side, on $[1,L]^2\times[L,T]$. These closed boxes contain all needed boundary cases. The previous derivative estimate holds in every coordinate, so both new sums attain maxima at corners. The checker uses Sturm signs for $-f,f'',f''-4f'$ on their respective intervals. At each corner compute $y=x^2$ rationally for each positive cosine $x$, split $p(x)$ or $f(x)$ into even and odd parts $a(y)+x b(y)$, and use an outward dyadic bound on $\sqrt y$ chosen by the sign of $b(y)$. Integer square roots give the two bounds within $2^{-300}$.

Writing $E$ for site average, $N$ for the upward-rounded original degree bound, and $B>0$ for the inner effective denominator, the consequences are
$$
\begin{aligned}
0 &\ge E[M_T^2-NM_T+q_0M_L^2-q(1)M_L]\\
  &\ge N E[M_T-H]+(2q_0B-q(1))E[M_L-B],\\
H&=N-\frac{B(q_0B-q(1))}{N}.
\end{aligned}
$$
The discarded terms are $E[(M_T-N)^2+q_0(M_L-B)^2]$. Rounding $H$ up preserves the inequality. The checker expresses the initial vector of required coefficients $D_i/H_i$ as a nonnegative linear combination of these rows, each divided by its $N_i$, by reverse elimination and explicit reconstruction. This proves the total charge bound even when a particular $E[M_i]\le H_i$ is unknown.

## Weighted cancellation

For the [weighted witnesses](../../a19/bv3/README.md) keep each neighbor at squared displacement $a$ independently with probability $a^{-k}$ for an integer $k\ge1$. The ordered-pair inequality applies to every retained set. Its expected left side attaches the product of the two retention probabilities to each wedge. Missing edges still give nonpositive terms. A triangle with squared lengths $a,b,d$ contributes twice $(abd)^{-k}\sum_{y\in\{a,b,d\}} y^kp(x_y)$ with multiplicity, where $x_y$ is the cosine opposite side $\sqrt y$. Once the latter sum is nonpositive, the previous mean argument applies on the joint space of site and retention randomness. The expected retained count equals the weighted degree. The power is applied to **squared** distances.

For $1\le k\le36$ I independently clear denominators by homogeneous Horner evaluation. Divide lengths by the smallest and order as $1,U,V$. With $h=\deg p$ form
$$
 \sum_{(a,b,d)} d^{2k+h}(2ab)^h\,\operatorname{den}(p)\,
 p\!\left(\frac{a^2+b^2-d^2}{2ab}\right)
$$
over the three cycles of $(1,U,V)$. The extra factor $(2UV)^h\operatorname{den}(p)$ is positive. Substitute $U=1+xy,V=1+x$ and use a rectangle $0\le x\le r$, $0\le y\le1$ with $r$ rounded outward from $\sqrt T-1$ on a $2^{-32}$ grid. Every entry of the resulting Bernstein array is strictly negative. The transform in one variable on $[0,r]$ for degree $D$ sends the $j$th monomial to $r^j\binom ij/\binom Dj$ at index $i$. The same signs follow from the authors' direct trinomial expansion and Möbius substitutions.

For larger $k$ put $H(x)=(p(x)-p(1/2))/(x-1/2)$. I used an alternative interpolation for comparing sides $b,d$ at fixed third squared length $a$. Let $y$ run between $b,d$, $z=bd/y$ and $x(y)=(a+z-y)/(2\sqrt{az})$. Both $y,z$ stay between $b,d$, and
$$
 0<-yx'(y)=\frac{z+3y-a}{4\sqrt{az}}\le\frac{4T-1}{4}.
$$
Thus $x$ decreases from the larger cosine to the smaller and remains in $[1-T/2,c]$. Sturm signs $H,H',4kH-(4T-1)H'>0$ make $y^k H(x(y))$ increasing. The original interpolation at fixed total and product is also valid with its larger factor $5T-2$. Opposite ordering gives nonpositive covariance with $x_y-1/2$, and the latter has nonpositive mean by concavity of cosine for acute angles. All angles are acute since $T<2$. The remaining term $p(1/2)\sum y^k$ is negative.

A variance correction is available for any such power. Put $q_i=a_i^{-k}$ for squared displacements $a_i$, $W=\sum_i q_i$, $V=\sum_i q_i(1-q_i)$ and $A_1=\sum_j a_j^{\rm harm}$. The retained-count expectation of $M(M-N)$ is $W^2-NW+V$. The retained sum of the harmonic kernel including its diagonal has expectation
$$
   \sum_{i,j}q_i q_j A(x_{ij})+A_1V\ge A_1V.
$$
This strengthens the previous site-average inequality to $E[W^2-NW+(1+A_1)V]\le0$. Substitute $W^2\ge 2NW-N^2$ to conclude $E[W+\gamma V]\le N$ with $\gamma=(1+A_1)/N$, also valid for $N$ rounded upward before the substitution. For these charges the radial checker takes the lower tangent of $(1+\gamma)v^{-k}e^{s_0v/2}$ and subtracts the upper secant of $\gamma v^{-2k}e^{s_0v/2}$, both convex before subtraction.

For an optional rational tangent ratio $r>1/2$, substitute $W^2\ge 2rNW-r^2N^2$. The new weight is $[(2r-1)q+\gamma q(1-q)]/r^2$ for $q=v^{-k}$. The checker implements this by replacing the pair $(N,\gamma)$ by $(Nr^2/(2r-1),\gamma/(2r-1))$ after sorting the original cutoffs. The harmonic-only special case takes $G_k=B=0$, so $F$ vanishes and $N=1+A_1$ before rounding.

A further correction can retain a guaranteed part of the triple-kernel term. Fix a retained root $i$. For the positive semidefinite matrix $K_{j\ell}=F(x_{ij},x_{i\ell},x_{j\ell})$ let $s_i=1$ and $s_j=q_j$ for $j\ne i$. Conditional on retaining $i$, the expected quadratic form on retention indicators is
$$
 s^tKs+\sum_{j\ne i}q_j(1-q_j)K_{jj}
 \ge \sum_{j\ne i}q_j(1-q_j) f(x_{ij}),\qquad f(x)=F(x,x,1).
$$
Multiplying by $q_i$, summing over $i$ and combining the two orders of a pair allows $p(x)$ in the weighted wedge sum to be replaced by $p(x)-[1-(q_i+q_j)/2]f(x)$. The diagonal $f(x)\ge0$ by the same kernel positivity. Hence missing edges still need only the old sign on $p$. For complete triangles divide lengths by their minimum. After extracting the common positive power of that minimum in the cyclic sum, the adjusted terms are largest at minimum length one since the $q_i$ decrease with scale. With $1,U,V$ as before, put $h=\max(\deg p,\deg f)$. Clear the extra factor $2(UV)^{2k}$ in each term. At side $d$ opposite adjacent lengths $a,b$ the adjusted expression before the previous homogeneous transform is
$$
   2(UV)^{2k}(p-f)+d^{2k}(a^{2k}+b^{2k})f .
$$
Use positive common denominators and the same exact rectangle check with an outer endpoint on a $2^{-18}$ grid and degrees $4h+6k,3h+4k$.

If a witness specifies a shift $\lambda\in[0,1]$, replace $s_i=1$ by $s'_i=1-\lambda(1-q_i)$ only in the positive semidefinite quadratic form. All other coordinates are unchanged. The additional lower bound from $s^tKs-(s')^tKs'$ is exactly
$$
   [1-(s'_i)^2]F(1,1,1)+2\lambda(1-q_i)\sum_{j\ne i}q_jF(1,x_{ij},x_{ij}).
$$
Since $1-(s'_i)^2\ge(2\lambda-\lambda^2)(1-q_i)$, multiplying by $q_i$ and summing adds $(2\lambda-\lambda^2)F(1,1,1)/N$ to $\gamma$. Symmetrizing the other term replaces $f(x)$ by $F(x,x,1)+2\lambda F(1,x,x)$. The checker proves positivity of this shifted polynomial by Sturm on $[-1,c]$ before using it in the same argument. With `discard_diagonal` it drops the verified nonnegative pair correction but retains the gain in $\gamma$. In mixed files ordinary unweighted caps use the original proof unchanged. The $F(1,1,1)$ used in $\gamma$ is the unshifted diagonal at one.

## Joint angular and BV3 sign

For the optional [a02 joint argument](../../a02/bv3/JOINT.md) let $A_{\rm sh}$ denote the short angular polynomial, $B_{\rm sh}=A_{\rm sh}(1)$, $h$ the amplitude and $C$ the origin cost. One weighted cap of cost $D$ can consume a part of the angular distinct-neighbor sum. Denote its ordered wedge sum by $U$ after any diagonal correction. The local inequality reads
$$
 U\ge W^2-NW+N\gamma V
   \ge (2r-1)NW-r^2N^2+N\gamma V.
$$
The weighted radial charge at this site is therefore at most $D+D U/(r^2N^2)$. In this case only the **combined** angular and BV3 sum is asserted nonpositive.

For squared distance $v$ write $\Phi(v)=\phi(v-1)$ and $g(v)=h e^{-\Phi(v)}$. Require $T$ no larger than the short cutoff, and impose $T\Phi(T)\le k(T-1)$. Since $\Phi(1)=0$ and $\Phi$ is convex, this implies $\Phi(v)\le k(v-1)/T\le k\log v$ for $1\le v\le T$. Consequently $g(v)\ge hq(v)$. The ordered angular term at such a pair is $C g(a)g(b) A_{\rm sh}(x)/B_{\rm sh}^2$.

Let $R_*$ be the largest supported squared distance. Check $0<z<1-T/2$, $2(1-z)>R_*$ and $\lambda\ge0$ with $\lambda D B_{\rm sh}^2\le C h^2 r^2 N^2$. Replace the usual missing-edge sign by $p<0$ on $[z,1/2]$ and $p+\lambda A_{\rm sh}<0$ on $[-1,z]$. For $x\le z$ the opposite squared side is at least $2\sqrt{ab}(1-z)>R_*$. Neither of the other two centers contributes to this triangle in either sum. Since $A_{\rm sh}<0$, the combined contribution for this ordering is at most
$$
 \frac D{r^2N^2} q(a)q(b)\,[p(x)+\lambda A_{\rm sh}(x)]\le0 .
$$
Each such triangle can be removed entirely. All other triangles satisfy the usual separate sign checks. Independent charges on the nested shells keep their own inequalities.

Several weighted caps can share the angular sum. In this case check
$$
   B_{\rm sh}^2\sum_i \frac{\lambda_i D_i}{r_i^2 N_i^2}\le C h^2.
$$
For each cap allocate its fraction of the angular distinct-neighbor sum, namely $\lambda_i D_i B_{\rm sh}^2/(r_i^2N_i^2 C h^2)$. The preceding proof applies separately to each fraction. The remaining nonnegative fraction uses the original angular proof. This also covers zero fractions and works for different split cosines $z_i$.

## Independent checks on each cap

The checker reads both significands and binary exponents directly as rationals, checks nonnegativity of the $a_j$ and proves positive definiteness by all leading principal determinants of the original $B,G_k$. It constructs the full three-variable polynomial by the binomial series
$$
 r^j C_j^{(n-2)/2}(x/r)=\sum_{h=0}^{\lfloor j/2\rfloor}
 \frac{(-1)^h\prod_{i=0}^{j-h-1}(n-2+2i)}{2^h h!(j-2h)!}\,
 x^{j-2h}(r^2)^h.
$$
For the projected kernel use dimension $n-1$, $x=t-uv$, $r^2=(1-u^2)(1-v^2)$ and divide by $\binom{n+j-4}j$. For the matrix vectors use dimension $n+2k$ and $r=1$, without normalization. The pair polynomial is obtained by substituting the three coincidence patterns into the resulting $F$. For a compact witness subtract the original independent harmonic terms from $p-1,N-1$, scale the two remaining expressions by the common positive rational, then add back the constant one and the **new** nonnegative harmonic terms. Scaling $G_k,B$ together scales $L$ by exactly this factor and preserves positivity. A smaller cutoff only restricts the triple domain, so one proof per base suffices. The resulting univariate sign tests use exact Sturm sequences. The two irrational corner sums have form $a+b\sqrt y$ for rational $a,b,y$, $y>0$. Their signs are decided by signs and squared comparisons.

For the triple sign I used a separate tensor Bernstein verifier on $[-1,c]^3$. At degree $D$ in each variable the transform for the monomial of degree $j$ is
$$
  M_{ij}=\frac{[z^j](1-z)^{D-i}(1+cz)^i}{\binom Dj}.
$$
This follows by taking the average of all products of $j$ distinct entries among $D-i$ copies of $-1$ and $i$ copies of $c$. Transform $L$ at degree $D$ and the determinant $g=1+2uvt-u^2-v^2-t^2$ at degree two. For each polynomial take a positive rational scale and round each scaled coefficient **up** to an integer. The absolute limits are $2^{124}$ and $2^{88}$ respectively. The [C++20 subdivision](wide.cpp) uses $\lfloor(a+b+1)/2\rfloor$ at midpoints, preserving upper bounds. The intermediate sum fits in signed 128 bits. Elevate the determinant to the common degree only for a multiplier test. In each coordinate use the three weights $(D-i)(D-i-1),2i(D-i),i(i-1)$, omitting their common positive denominator $D(D-1)$. Since $2\le D\le31$, the three passes leave the absolute value below $2^{118}$. All ratios are compared by successive Euclidean quotients and remainders without cross multiplication. The code counts depth from zero and cycles the split axis, allowing at most 60 bisections per axis. The endpoints are therefore exact integers on a common grid with denominator $2^{60}$.

Only $u\le v\le t$ need be covered, by the checked symmetry. A box is discharged if it misses this ordering, if $L$ is nonpositive coefficientwise, if $g$ is strictly negative coefficientwise, or if there exists $\lambda\ge0$ with $f_i+\lambda g_i\le0$ for every index of the two scaled upper arrays. The latter proves $L\le0$ on $g\ge0$ since the Bernstein basis is nonnegative. It suffices to take the largest lower requirement $f_i/(-g_i)$ over $f_i>0$ after checking $g_i<0$ there, then test all upper requirements with $g_i>0$. Otherwise bisect and process **both** children. Depth exhaustion fails the proof.

## Packing step

The new checker uses the original rational profile and shell coefficients. When a profile is inherited it reads the corresponding pinned input JSON. It checks all Gram minors and polygon slopes, then verifies each univariate angular sign by Sturm. For the squared lengths $t,tu,tv$ ordered with $1\le u\le v$, write $\Phi(w)=\phi(w-1)$. With the common first multiplier removed, the cyclic sum is
$$
 X+e^{\Phi(tu)-\Phi(tv)}\big(Y+e^{\Phi(t)-\Phi(tu)}Z\big),
$$
where $X,Y,Z$ correspond to the longest, middle and shortest opposite sides. The first is negative, and both exponentials decrease weakly with scale by convexity and monotonicity. If a length is outside support, the only possible surviving term is the first. All-long triangles use the separate long-polynomial sign up to the maximal cosine.

For three short sides, $Z<0$ implies $Y<0$ by the short polynomial's sign below $1/2$ and monotonicity above it. Otherwise it suffices to check scale one whenever the bracket is positive. At this scale the checker multiplies by $e^{\Phi(v)}$ to check $e^{\Phi(v)}X+e^{\Phi(u)}Y+Z$ by interval values and gradient enclosures on rectangles within linear profile pieces. For mixed cases the checker bounds $Y+e^{\Phi(t)-\Phi(tu)}\max(0,Z)$ from above using the smallest possible scale in a rectangle, then bounds its positive part times the outer exponential. The cosine extrema are at rectangle corners. This keeps the two ratios coupled with the correct signs.

Normalized Laguerre polynomials are constructed directly using the monomial coefficient $(-1)^i\binom ji/(n/2)_i$ and alternate degree signs for the Fourier polynomial. For either unbounded ray shift the endpoint to zero and clear denominators. Nonnegative coefficients with positive constant suffice. Otherwise substitute $1+2x$ in the polynomial and its coefficient reversal, covering $[1,\infty)$ and $[0,1]$ recursively. For finite radial pieces split at every knot and charge cutoff. Multiply the allowance minus the test function by $e^{s_0 v/2}$. Each charge is now a linear combination of $v^{-k}e^{s_0v/2}$ for nonnegative integers $k$. Each function is positive and log-convex. For positive coefficients use its affine lower tangent at the midpoint. For negative coefficients use its upper secant before multiplying. This leaves two exponentials and a polynomial. In local coordinates $x\in[-1,1]$ expand each $a e^{dx}$ through degree 19 with remainder bounded by $|a|e^{|d|}|d|^{20}/20!$. A strict positive constant after subtracting the sum of the other absolute coefficients and remainders proves the piece. Otherwise bisect. Both one-sided conditions are checked, and every charge cutoff is strictly inside the support.

Finally, the pointwise radial allowance includes $-2K(0,x)-K(x,x)$ for a positive semidefinite kernel $K$ with $K(0,0)=C$. Its construction uses the two shell Gram vectors at each harmonic degree, tensored with spherical harmonic features and scaled by $-\sqrt C\,g/B_{\rm sh}$, with the origin using $\sqrt C$ times the degree-zero short vector. Consequently the sum of these radial contributions is bounded by $C$ plus the ordered distinct-neighbor sum of $K$. This is precisely where a joint sign test must use the charged angular fraction. The remaining costs are bounded after site averaging by the independent or coupled inequalities. No pointwise degree bound is needed.

For clarity, in minimum-separation-one coordinates the Fourier transform with phase $-2\pi i x\cdot y$ sends $P(s_0|x|^2)e^{-s_0|x|^2/2}$ to $(2\pi/s_0)^{n/2} H(t)e^{-t/2}$ with $t=4\pi^2|y|^2/s_0$, by the Laguerre generating function. For a periodic packing of number density $\rho$, Poisson summation in the site average weights the nonzero frequencies by nonnegative squared absolute values. The zero frequency alone gives
$$
 \rho (2\pi/s_0)^{n/2}H(0)\le P(0)+C+\sum_i D_i.
$$
Multiply the resulting number-density bound by the volume of a radius-$1/2$ ball. This agrees with the [ordinary summation argument](../../../bounds/README.md) at its choice of coordinates. Repeating large cubes with a unit guard strip transfers the bound to arbitrary packings. The boundary contribution vanishes since disjoint half-unit balls around the centers in any fixed-width boundary layer lie in a slightly larger layer of volume $O(L^{n-1})$ for cubes of side $L$. The checker compares the density expression strictly to the printed upper decimal, then that decimal strictly to the older a09 decimal.

## Replay and provenance

The [independent run](independent.log) records the current witness SHA-256 digest and all successful checks for each of the 39 dimensions from 9 through 48 except 24. The run consists of separate single-dimension invocations. I checked the a09 witnesses at `66a6b45`, the a19 witnesses at `10a2371` and the a06 witnesses at `f8e430b`. Shared external profiles and source caps come from the pinned [SpherePackings checkout](../../../external/alexlegeartis_SpherePackings) at `2c4de7105a1fe291f46628212d1147f56e9aba82` and [workspace caps](../../../bounds/caps/). Dimensions 20–23 include the weighted cap searches from a05 through a06's combined checker.

Run from the root with assertions enabled, python-flint and a C++20 compiler supporting signed 128-bit integers. Optional arguments to the second Python command select individual dimensions. The first Python command compares the archived log with the current witnesses and original endpoints, and verifies exact hexadecimal conversion. The second runs the mathematical proof. This is a computer-assisted check that relies on the stated arithmetic libraries and compilers.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 18 venv/bin/python sprint/a28/bv3/check_log.py --inputs
taskset -c 18 venv/bin/python sprint/a28/bv3/packing.py
~~~

The 39 checks covered 102 matrix certificates and 111 charges. These include 27 positive-power entries, 7 inner-shell couplings and 10 joint angular charges. The largest triple-subdivision depth was 58. The finite angular and radial checks used 410,036 rectangles and 3,091 intervals, in addition to two unbounded rays in each dimension.

I also ran the [original verifiers for dimensions 9–16](replay.log) on the final witnesses. For dimensions 17–23 and 25–48 I compared my independent results with [a06's archived original replay](../../a06/bv3/replay.log). All 39 displayed endpoints agree. The original routines additionally need a C11 compiler.

~~~sh
taskset -c 18 venv/bin/python sprint/a09/strong/strong_verifier.py 9 10 11 12
taskset -c 18 venv/bin/python sprint/a19/bv3/strong_verifier.py 13 14 15 16
taskset -c 18 venv/bin/python sprint/a06/bv3/strong_verifier.py
~~~

I found no mathematical error in the mean-degree inequality or its use as a charge. In the first verifier revision, C read matrix rows as a flat array and parsed arbitrary hexadecimal significands, while Python used nested rows and binary64 hex conversion. I recommended explicit shape and canonical hex checks. The author's revision `a3dd85c` added them. The supplied embedded entries already met these requirements. Among the reused source files I found 1,286 entries with noncanonical hexadecimal spelling, for example shortened significands. The a06 verifier normalizes them before calling C. I checked all 965,608 hexadecimal entries, including these, against the independently parsed exact rationals. No numeric value changed under binary64 conversion. The C checker's temporary changes to $b_{00},b_{01}$ leave both $L$ and the $G_k$ unchanged. Its auxiliary numerical degree estimate plays no role. The independent computation uses the original $B$ throughout and bypasses the C checker altogether.

An intermediate a19 revision also called the new optional diagonal argument on imported polynomial routines from a09 and a06 with incompatible signatures. I notified all three authors. The guard in `7af0e0e` and the local a09 dependencies in `e975afc` addressed that replay issue. It concerned module selection and did not change the mathematical inequalities.
