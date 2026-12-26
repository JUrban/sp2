# Checks of the density argument

I reviewed the primary [two-shell verifier](../a09/replay.py), [high-dimensional verifier](../a18/check.py), [workspace radial routines](../../bounds/verify.py) and the imported proof routines. The notation below uses normalized **squared** lengths throughout. My alternative implementations are [density.py](density.py) and [shapes.py](shapes.py).

## Fourier convention and summation

Scale the separation to \(r_0\), set \(s=2\pi |x|^2\), \(s_0=2\pi r_0^2\), \(v=s/s_0\), and write \(a=n/2\). In the Laguerre generating function with parameter \(a-1\), multiplication by \(e^{-s/2}\) gives

\[
 (1-z)^{-a}\exp[-\pi |x|^2(1+z)/(1-z)].
\]

The Gaussian transform at phase \(-2\pi i x\cdot y\) replaces \(z\) by \(-z\). Coefficient comparison works for sufficiently small \(z\) and survives dividing each polynomial by its value at zero. Thus physical coefficients \(p_j\) give spectral coefficients \((-1)^jp_j\). The normalized Laguerre coefficient of \(s^k\) is \((-1)^k\binom jk/(a)_k\), where the denominator is a rising factorial. The independent implementation uses two polynomial translations of \(\sum p_j z^j\) by \(1-s\) and \(-1+s\), followed by coefficientwise division by \((a)_k\). This checks the production recurrence by another route.

For a periodic packing with \(N\) representatives in a period cell of volume \(V\), average the displacement sum of \(f=e^{-s/2}P(s)\) over roots. Poisson summation writes it as a sum over the dual lattice, with weights \(|\sum_i e^{2\pi i y\cdot x_i}|^2/(NV)\). The Fourier sign gives a lower bound \((N/V)H(0)\). Adding the average over roots of the double displacement sum of a positive semidefinite kernel \(K\), with zero included, preserves this lower bound. Compact support in each argument ensures finite kernel sums.

An unordered triple of distinct centers contributes twice the cyclic kernel sum. One can group triples modulo common translation by the period lattice. A finite set of centers has no nontrivial translation stabilizer, so this also counts correctly when some of the centers represent the same periodic class. The repeated-center terms per root consist of \(K(0,0)=C\) and, for each nonzero displacement, \(2K(0,x)+K(x,x)\). There is no additional factor of two on the ordered neighbor count. With cyclic sign and the verified pair inequality, the upper bound is \(P(0)+C+\sum D_i\). Indeed each charge contributes at most \(D_i\) after averaging by the corresponding count bound. Simultaneous nested counts require only linearity and nonnegative costs.

A ball of radius \(r_0/2\) has volume \((s_0/8)^a/\Gamma(1+a)\). This yields exactly the occupied-volume formula used by both scripts. The independent endpoint computation reduces the Gamma factor by recurrence to 1 or \(\sqrt\pi\). A strict decimal inequality for this universal expression remains strict under taking a supremum of packing densities.

Any large cube of centers can be repeated after adding a guard strip of fixed width at least \(r_0\). Center counts and occupied volume differ only by a boundary contribution of order side length to the power \(n-1\), by disjointness. Hence the same upper bound holds for arbitrary cubical upper densities, uniformly in the translate. For large balls one may tile by cubes of increasing size small relative to the radius. The cells meeting the boundary have vanishing relative volume. This argument needs no continuity of the compact kernel and uses Poisson summation only for the Schwartz function \(f\).

## Gram and angle conditions

For the ordinary compact rows write \(g(v)=t e^{-\Phi(v)}\) on \([1,r]\), \(\Phi(v)=\phi(v-1)\), \(r<2\). Outside support take the nonorigin features to vanish. At harmonic degree \(j\) let the shell Gram matrix be \(M_j\). The short diagonal coefficients are \(c_j\) with \(c_0=1\) and \(B=\sum_j c_j\). Tensor shell vectors with unit zonal harmonic features and scale by \(-\sqrt C g/B\). At zero take just \(\sqrt C\) times the degree-zero short vector. The resulting kernel has

\[
 -2K(0,x)-K(x,x)=\frac C B g(v)
 \left(2(M_0)_{0i}-\frac{\sum_j(M_j)_{ii}}B g(v)\right)
\]

in shell \(i\). Exact semidefinite elimination in the independent checker includes zero pivots, which must have zero residual row. For proportional outer coefficients the matrices use off-diagonal \(w_j c_j\) and outer diagonal \(k^2 c_j\). This requires \(|w_j|\le k\) whenever \(c_j>0\). In the general case all three arrays are checked directly. Rounded mixtures reduce to these same tests.

Order squared sides as \(T,TU,TW\), \(1\le U\le W\). If the longest is outside support, only the term facing that side may survive. Its cosine is at most \(1/2\). For supported triangles the cosines are

\[
 t_1=\frac{1+U-W}{2\sqrt U},\qquad
 t_2=\frac{1+W-U}{2\sqrt W},\qquad
 t_3=\frac{U+W-1}{2\sqrt{UW}}.
\]

They are ordered \(t_1\le t_2\le t_3\) by the angle-side ordering. In the general long block, an all-long triangle with minimum shell boundary \(b\) has each cosine at most \(1-b/(2r)\). The law-of-cosines expression increases in each adjacent squared length as all squared lengths are in \([1,2)\). The corresponding polynomial sign on the full interval suffices. For proportional long blocks the common short polynomial tested over the full support suffices because every term is multiplied by \(k^2\).

For fixed shape, write \(X,Y,Z\) for the applicable angular values. After positive rescaling the sign to check is

\[
 X+\alpha(Y+\beta Z)\le0,\qquad
 \alpha=\frac{g(TW)}{g(TU)},\quad
 \beta=\frac{g(TU)}{g(T)}.
\]

Here \(X<0\). Both ratios are nonincreasing with \(T\) since \(v\Phi'(v)\) is nonnegative and nondecreasing on the linear pieces, with only upward jumps. In a common shell, \(Y>0\) implies \(Z>0\) by the angular sign below \(1/2\) and monotonicity above it. If \(Z>0\), the bracket decreases and it suffices to bound the expression while that bracket is positive. If \(Z\le0\) the sign is automatic. Thus the unit-scale test suffices. For three short sides the truncated profile is sufficient because \(W\le TW\le b\).

The independent check multiplies the unit-scale expression by \(e^{\Phi(W)}\) to get \(e^{\Phi(W)}X+e^{\Phi(U)}Y+Z\). Each knot rectangle is covered by Arb interval evaluation or a mean-value bound using both partial derivatives on the rectangle. The derivatives follow, for example, from \(\partial_U t_1=(U+W-1)/(4U^{3/2})\), \(\partial_U t_2=-1/(2\sqrt W)\) and \(\partial_U t_3=(1+U-W)/(4U\sqrt{UW})\). The other derivatives follow by exchanging \(U,W\). Floating-point choices of expansion centers are harmless since the exact chosen center is subtracted again inside the interval evaluation.

For mixed shells let the three assigned intervals have endpoints \([r_i,r_{i+1}]\), \([r_j,r_{j+1}]\), \([r_k,r_{k+1}]\). In a shape rectangle \([l,h]\times[p,q]\) the independent code takes

\[
 T_* = \max(r_i,r_j/h,r_k/q).
\]

This is a lower bound for all feasible scales. A box can be discarded if it exceeds the upper bound \(\min(r_{i+1},r_{j+1}/l,r_{k+1}/p)\). The cosines have corner extrema by the derivative signs. Bound \(Z\) by its positive part and \(\beta\) by \(g(T_* l)/g(T_*)\). If the bracket is nonpositive the first term suffices. For a positive bracket use \(\alpha\le1\), or \(\alpha\le g(T_*p)/g(T_*h)\) when \(h<p\). This positive-bracket qualification also justifies the original verifier in a box with a negative actual bracket but positive upper bound. The mixed test uses the complete polygonal function. Shell endpoints are covered by closed boxes throughout.

## Radial signs and interface checks

The original 9–48D scripts exclude roots on both rays by exact coefficient construction and certified isolation of all complex roots, including multiplicity. For the finite intervals their centered polynomial uses \(v=m+hz\), \(|z|\le1\). Its derivative in \(z\) includes the factor \(h\) in both the exponential derivative and the allowance derivative. I verified the latter is \(-2\Phi' g(a_i-b_i g)/B\) per unit origin cost. Here \(a_i=(M_0)_{0i}\) and \(b_i=\sum_j(M_j)_{ii}/B\). The paid count term is constant on each piece.

A possible boundary ambiguity for future data would be a count jump coinciding with a shell split. A left-hand piece alone would then grant an unavailable count at its right endpoint under the short-shell convention. **Every audited count threshold lies strictly below the split**, checked in [audit.py](audit.py). The right-hand piece handles the cutoff with the same shell and without the payment. At the split itself both shells pass. For future coincident data use the outer shell at that endpoint or explicitly check the unpaid short allowance there.

The 49–279D verifier's ray subdivision at \(1\) is valid. For degree \(d\), \(p(1+2x)\) covers \([1,\infty)\), while \((1+2x)^d p(1/(1+2x))\) covers \((0,1]\). The constant coefficient handles zero. The same reversal after an affine interval map covers finite cuts. All signs are strict Arb coefficient tests, with no numerical root assumptions. When \(C=0\), the physical ray begins at \(s_0\) and no geometry is used. For positive \(C\), default replay relies on previously verified kernel inputs. Running with `--geometry` checks those signs again.

The independent radial implementation checks a translated positive-coefficient tail past a finite cutoff. For finite subintervals it tests the reversed polynomial shifted by one, bisecting the original interval as needed. For the compact pieces it first removes the Gaussian by multiplying by \(e^{s/2}\). After rescaling to \(x\in[0,1]\), each exponential \(e^{a+bx}\) is represented by its degree-120 Taylor polynomial with a uniform error added to the constant coefficient. The error is bounded by

\[
 e^{a+\max(0,b)} |b|^{121}/121!.
\]

This interval polynomial encloses the expression pointwise. Coefficient signs and interval subdivision therefore certify the full residual, independently of the original derivative checks.

## Special power-profile input in dimension 51

The [pinned geometry replay](../../external/alexlegeartis_SpherePackings/verifications/general51_jointp6_20261117/replay_geometry.py) checks all principal minors, 30 harmonic coefficients, and complete binary partition coverage. Its three sorted squared lengths \(a,b,c\) satisfy

\[
 a=1+6x/13,\qquad b=a+(6/13)(1-x)y,\qquad c=b+(6/13)(1-x)(1-y)z.
\]

The unit cube maps onto every ordered triple in support. The profile variable \(u=(19-13v)/6\) takes the successive values \(1-x\), \((1-x)(1-y)\), \((1-x)(1-y)(1-z)\). Factoring out the first two sixth powers yields the weights \(1,(1-z)^6,((1-y)(1-z))^6\) in the replay. The remaining monomials are \(1,u^4,u^8\). At a vanishing factor the identity extends by continuity. The jet product, reciprocal, square root and polynomial rules implement the ordinary second derivatives. Taylor's inequality with the full Hessian sum and factor \(1/2\) gives one of three valid upper bounds per box. The exterior-support test uses the six symmetric Bernstein controls of a bidegree-(2,2) polynomial in the two fourth powers. Endpoint and stationary-point signs certify each control.

The independent radial program checks strict positive definiteness by exact leading minors. For harmonic weight \(W\) and origin row \(y\), the required charge is exactly \(yB_0^{-1}y^\top/W\) since the constant harmonic has coefficient one. This identity is checked directly. With \(q=\sum c_j\) and \(H=(u^6,u^{10},u^{14})^\top\), the pair allowance is \(-2yH/q-W\sum c_j H^\top B_j H/q^2\). The independent implementation builds this polynomial on the unit interval before checking the radial inequality. The separate 51D geometry test uses the original pinned proof code.

### A separate first-derivative proof for 51D

[power.py](power.py) uses the frozen rational data alone. It discards the original trace, constructs the angular entries over the rationals using the Gegenbauer recurrence, and starts from one cube. For the exterior-support test it changes each angular value to the Bernstein basis in the two fourth powers and checks the six controls on \([-1,1/2]\) by interval polynomial subdivision. The degree-two Bernstein ordinates of \(1,u,u^2\) at index \(i\) are \(1,i/2,\mathbf{1}_{i=2}\). The exterior sign follows by nonnegativity of the basis.

On the unit cube in \(X=1-x,Y=1-y,Z=1-z\), write \(U=X,V=XY,W=XYZ\). A term \(E(a,b,c)\) has angle cosine \(q=(r+s-t)/(2\sqrt{rs})\), where \(r=19-6a,s=19-6b,t=19-6c\). Its value is

\[
 E(a,b,c)=(1,a^4,a^8)\left(\sum_j c_j G_j(q)B_j\right)(1,b^4,b^8)^\top.
\]

With \(m=1/(2\sqrt{rs})\), the three derivatives of \(q\) are \(-3m(r-s+t)/r,-3m(s-r+t)/s,6m\). The code differentiates the displayed bilinear expression directly. The quantity to test is

\[
 E(U,V,W)+Z^6 E(U,W,V)+(YZ)^6 E(V,W,U).
\]

Denote the three values by \(A,B,C\). Let \(u,v,w\) be the partials in \(U,V,W\) with the exterior weights held fixed. The complete derivatives with respect to the cube coordinates are

\[
 u+Y(v+Zw),\quad X(v+Zw)+6Z(YZ)^5 C,\quad XYw+6Z^5 B+6Y(YZ)^5 C.
\]

On each dyadic box the program tests the interval value directly or bounds the increase from the center by the sum of the three radius times absolute derivative bounds. This follows by integration on the segment from the center. A failed box is split into both closed children. Floating-point comparisons affect only the subdivision order and the choice of a center for polynomial evaluation. Every acceptance uses rigorous intervals.
