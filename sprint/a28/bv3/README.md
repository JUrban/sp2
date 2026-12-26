# Independent referee check of the cyclic BV3 average bound

I checked [the a09 strong argument](../../a09/strong/README.md) from neighbor geometry through the unrestricted volume fraction. The [independent verifier](independent.py) proves the angular BV3 statements with rational and integer arithmetic. The [packing checker](packing.py) rederives the shell and Fourier tests using those same cap witnesses. Neither checker imports the original proof or search code. I also ran the original verifier separately.

## Geometry and averaging

Normalize minimum separation to one. Connect two sites when their squared distance is below $T=1/(2(1-c))$, $1<T\le21/20$. With two such squared lengths $a,b$ and opposite squared length $d\ge1$, the cosine $(a+b-d)/(2\sqrt{ab})$ increases in each adjacent argument because $a-b+d,b-a+d>0$. Hence neighboring directions at a site have inner products at most $c$. If $d\ge T$, the cosine is at most $1/2$. This includes the jump at $T$.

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

The pair sum over the whole graph is nonpositive. Wedges missing the opposite edge use $p\le0$ on $[-1,1/2]$. Every triangle with all three edges contributes twice the sum of its three angle evaluations. Divide its squared lengths by the smallest, giving $1,A_1,A_2$ with both parameters in $[1,T]$. The three cosines are in $[1-T/2,c]$ by monotonicity. For fixed $A_2$ one cosine is affine in $A_1$, and the other two have the form $x=(A_1+e)/(2\sqrt{A_1 b})$ with $|e|\le1/20$ and $1\le b\le21/20$. Direct differentiation gives
$$
 -\frac{x''}{(x')^2}=\frac{2\sqrt{A_1 b}(A_1-3e)}{(A_1-e)^2}
 \le \frac{2\cdot21\cdot24}{19^2}<4 .
$$
Thus $p'>0,p''>4p'$ suffice for separate convexity in both parameters. Successive linear interpolation bounds the sum by the largest corner value. The three types of corners give exactly the three tests in the proof. All are strict.

Consequently $\sum M^2\le N\sum M$ and Cauchy–Schwarz bounds the mean by $N$, with the empty graph immediate. This is a mean over sites. In a periodic packing one may group ordered wedges into translation classes. A finite triangle has trivial stabilizer under translations, and the same six rooted oriented wedges occur for each triangle class. Equivalently, take a subperiod lattice with shortest translation larger than four times the cutoff before summing. The density proof uses this periodic mean, so it needs no assumption about missing neighbors across a finite window boundary.

## Independent checks on each cap

The checker reads both significands and binary exponents directly as rationals, checks nonnegativity of the $a_j$ and proves positive definiteness by all leading principal determinants of the original $B,G_k$. It constructs the full three-variable polynomial by the binomial series
$$
 r^j C_j^{(n-2)/2}(x/r)=\sum_{h=0}^{\lfloor j/2\rfloor}
 \frac{(-1)^h\prod_{i=0}^{j-h-1}(n-2+2i)}{2^h h!(j-2h)!}\,
 x^{j-2h}(r^2)^h.
$$
For the projected kernel use dimension $n-1$, $x=t-uv$, $r^2=(1-u^2)(1-v^2)$ and divide by $\binom{n+j-4}j$. For the matrix vectors use dimension $n+2k$ and $r=1$, without normalization. The pair polynomial is obtained by substituting the three coincidence patterns into the resulting $F$. Its three univariate sign tests use exact Sturm sequences. The two irrational corner sums have form $a+b\sqrt y$ for rational $a,b,y$, $y>0$. Their signs are decided by signs and squared comparisons.

For the triple sign I used a separate tensor Bernstein verifier on $[-1,c]^3$. At degree $D$ in each variable the transform for the monomial of degree $j$ is
$$
  M_{ij}=\frac{[z^j](1-z)^{D-i}(1+cz)^i}{\binom Dj}.
$$
This follows by taking the average of all products of $j$ distinct entries among $D-i$ copies of $-1$ and $i$ copies of $c$. Transform $L$ and the determinant $g=1+2uvt-u^2-v^2-t^2$ exactly. For each polynomial take a positive integer scale, possibly different, and round each scaled coefficient **up** to an integer of absolute value at most $2^{60}$. Midpoint subdivision uses $\lfloor(a+b+1)/2\rfloor$ to preserve upper bounds, so every intermediate sum fits in signed 64 bits. All products in the multiplier tests use unbounded integers.

Only $u\le v\le t$ need be covered, by the checked symmetry. A box is discharged if it misses this ordering, if $L$ is nonpositive coefficientwise, if $g$ is strictly negative coefficientwise, or if there exists $\lambda\ge0$ with $f_i+\lambda g_i\le0$ for every index of the two scaled upper arrays. The latter proves $L\le0$ on $g\ge0$ since the Bernstein basis is nonnegative. It suffices to take the largest lower requirement $f_i/(-g_i)$ over $f_i>0$ after checking $g_i<0$ there, then test all upper requirements with $g_i>0$. Otherwise bisect and process **both** children. Depth exhaustion fails the proof.

## Packing step

The new checker uses the original rational profile and shell coefficients. When a profile is inherited it reads the corresponding pinned input JSON. It checks all Gram minors and polygon slopes, then verifies each univariate angular sign by Sturm. For the squared lengths $t,tu,tv$ ordered with $1\le u\le v$, write $\Phi(w)=\phi(w-1)$. With the common first multiplier removed, the cyclic sum is
$$
 X+e^{\Phi(tu)-\Phi(tv)}\big(Y+e^{\Phi(t)-\Phi(tu)}Z\big),
$$
where $X,Y,Z$ correspond to the longest, middle and shortest opposite sides. The first is negative, and both exponentials decrease weakly with scale by convexity and monotonicity. If a length is outside support, the only possible surviving term is the first. All-long triangles use the separate long-polynomial sign up to the maximal cosine.

For three short sides, $Z<0$ implies $Y<0$ by the short polynomial's sign below $1/2$ and monotonicity above it. Otherwise it suffices to check scale one whenever the bracket is positive. At this scale the checker multiplies by $e^{\Phi(v)}$ to check $e^{\Phi(v)}X+e^{\Phi(u)}Y+Z$ by interval values and gradient enclosures on rectangles within linear profile pieces. For mixed cases the checker bounds $Y+e^{\Phi(t)-\Phi(tu)}\max(0,Z)$ from above using the smallest possible scale in a rectangle, then bounds its positive part times the outer exponential. The cosine extrema are at rectangle corners. This keeps the two ratios coupled with the correct signs.

Normalized Laguerre polynomials are constructed directly using the monomial coefficient $(-1)^i\binom ji/(n/2)_i$ and alternate degree signs for the Fourier polynomial. For either unbounded ray shift the endpoint to zero and clear denominators. Nonnegative coefficients with positive constant suffice. Otherwise substitute $1+2x$ in the polynomial and its coefficient reversal, covering $[1,\infty)$ and $[0,1]$ recursively. For finite radial pieces split at every knot and charge cutoff. Multiply the allowance minus the test function by $e^{s_0 v/2}$. The result is a sum of exponentials and a polynomial. In local coordinates $x\in[-1,1]$ expand each $a e^{dx}$ through degree 19 with remainder bounded by $|a|e^{|d|}|d|^{20}/20!$. A strict positive constant after subtracting the sum of the other absolute coefficients and remainders proves the piece. Otherwise bisect. Both one-sided conditions are checked, and every charge cutoff is strictly inside the short shell for these witnesses.

Finally a charge $D$ at squared cutoff $T$ with certified mean $\le M_*$ adds $D/M_*$ per displacement inside that cutoff and costs at most $D$ after periodic averaging. No pointwise degree bound is needed. The remainder is the [ordinary summation argument](../../../bounds/README.md) using the Fourier sign via Poisson summation, the positive rooted Gram kernel, cancellation of distinct triples, and large cubes with a guard strip. The checker recomputes the density expression and compares it strictly to both the printed upper decimal and the older a09 decimal.

## Replay and provenance

The [independent run](independent.log) and [original run](replay.log) below use the witnesses at `a639b6c`. Both pass all four dimensions. Reproduce from the project root using python-flint and NumPy for the independent check. The original additionally uses a C11 compiler.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 18 venv/bin/python sprint/a28/bv3/packing.py 9 10 11 12
taskset -c 18 venv/bin/python sprint/a09/strong/strong_verifier.py 9 10 11 12
```

I found no mathematical error in the mean-degree inequality or its use as a charge. In the first verifier revision, C read matrix rows as a flat array and parsed arbitrary hexadecimal significands, while Python used nested rows and binary64 hex conversion. I recommended explicit shape and canonical hex checks. The author's revision `a3dd85c` added them. The supplied entries already met these requirements. The C checker's temporary changes to $b_{00},b_{01}$ leave both $L$ and the $G_k$ unchanged. Its auxiliary numerical degree estimate plays no role. The independent computation uses the original $B$ throughout and bypasses the C checker altogether.
