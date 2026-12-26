# Counting neighbors and triples in six dimensions

**Theorem.** For every finite \(X\subset\mathbb R^6\) of minimum distance at least two,
\[
 \left|\bigcup_{x\in X} B(x,R)\right|\ \ge\ |X|(R^6 V-t/2+0.002500),
 \qquad R^2=1.67,\quad V=\pi^3/6,
\]
where \(t\) is the last diagonal entry of \(M_0\) in [Li's D6 certificate][data]. The parenthesis exceeds \(12.910792144812513\). This gives a strict upper bound **0.400263029726362** on congruent-ball packing density. Using also the [a19 exterior bound](../a19/README.md) gives **0.400231008683984** for arbitrary packings. We make no claim of priority or optimality.

We use the point, pair and triple inequalities (D), (P), (T) from the six-dimensional instance of [Li's Theorem 6.3][li] as external inputs. The project [replayed that package](../../REPRODUCE.md), with an [endpoint log](../../flags/external/6/endpoint.log). From the root of this repository, with the pinned file in place, run the additional checks using python-flint and NumPy, with assertions enabled.

~~~sh
venv/bin/python sprint/a45/verify.py
~~~

[Replay log](replay.log). The verifier authenticates Li's data and checks the matrix signs and all the new inequalities below. The large original sign computations remain separate. The optimizations used to find the rational witnesses need no trust.

## 1. Keeping the slack

This adapts [a31's counting method in dimension five](../a31/README.md). A new three-point certificate extracts a positive average from Li's triple inequalities, including nearly regular tetrahedra. No kissing-number bound enters the proof.

For \(x\in X\) use the star of neighbors \(y_i\) at distances \(d_i<2R\), excluding \(x\) itself. Write \(v_i=(y_i-x)/d_i\), \(u_{ij}=v_i\cdot v_j\). The caps \(\{z\in B(0,R):z\cdot v_i\ge d_i/2\}\) remove their union volume \(U_x\) from \(R^6 V\) in the cropped Voronoi cell. These cells partition the union in the theorem up to null sets. In Li's notation, after applying third-order Bonferroni and retaining all the signed summands,
\[
 t/2-U_x \ \ge\ Q_2+\sum_j Q_3(Y_j)-\sum_i D(d_i)
                  -\sum_{i<j}P_{ij}-\sum_{i<j<k}T_{ijk}.
 \tag{1}
\]
Here \(Q_2,Q_3\) are nonnegative, and \(D,P,T\le0\). Use \(T=0\) when the largest radius is at least \(2.46\). The verifier reads exact rational matrices, checks positive definiteness by leading minors, and checks that \(M_0\) with upper-left block \(A_0\) positive definite has zero determinant, so is positive semidefinite.

Call the distance intervals \([2,2.02],(2.02,2.25],(2.25,\infty)\) near, middle and far. Only the part below \(2R\) enters the star. Write \(n\) for the number of near neighbors. The next comparisons use **millionths of volume** as units for charges. For a middle distance \(d\), take
\[
 p(d)=100,\ 120,\ 140,\ 160
\]
on the consecutive intervals ending at \(2.025,2.03,2.045,2.25\), with right endpoints included. For a near pair's angular coordinate define
\[
 q(u)=\begin{cases}
 50&-1\le u\le-0.91,\\
 4&-0.91<u\le-0.87,\\
 0&-0.87<u<0.22,\\
 5&0.22\le u<0.25,\\
 18&0.25\le u<0.30,\\
 45&0.30\le u<0.49,\\
 4000(0.5-u)&0.49\le u\le0.5,\\
 1000(u-0.5)&0.5<u\le0.51 .
 \end{cases}
\]
Set \(q_0(u)=q(u)-1000(u-0.5)_+\). The [pair calculation](PAIRS.md) shows that in the **sum over stars** one may replace the \(-10^6P\) terms by the following charges.

* Each near pair in a star gets \(q_0(u)\).
* Each near-middle or middle-middle pair with \(u\ge0.31\) gets the smallest \(p\) of its middle radii.

Drop the original \(Q_3\) and retain only triples of near neighbors. Thus our target is to show at each star
\[
 10^6\left(Q_2-\sum_i D(d_i)\right)+\text{charges}
 +\sum_{i<j<k\ {\rm near}}\tau_{ijk}\ \ge\ 2500,
 \qquad \tau=-10^6 T .
 \tag{2}
\]
This need only bound the original slack in aggregate.

## 2. Tangent inequalities

Write \(G_l\) for normalized Gegenbauer polynomials in dimension six and \(L_i\) for the ordinary Legendre polynomials. Split the radius intervals at \(2,2.14,2.22,2.46,2R\), with an internal tie going to the segment on its right. Write \(\phi(d)\) for the length-16 vector with the four entries \(L_0,\dots,L_3\) in the segment block and zeros elsewhere. Rescale the segment affinely to \([-1,1]\), using \(2.59\) in place of \(2R\) for the last rescaling only. Write
\(M_0=\left(\begin{smallmatrix}A_0&z\\z^\top&t\end{smallmatrix}\right)\), and let \(B_{j,l}\) denote Li's three-point blocks in shell \(j=0,1,2\). For \(d\) in segment \(a\), starting with \(a=0\),
\[
 D(d)=S(d)+z^\top\phi(d)+\tfrac12\sum_{l=0}^{14}\phi(d)^\top A_l\phi(d)
       +\tfrac16\sum_{j=a}^2\mathbf 1^\top B_{j,0}\mathbf 1 ,
\]
where \(S\) is single cap volume. For \(l>0\) take unit spherical harmonic feature vectors \(Y_l(v)\) with pair inner products \(G_l(v\cdot w)\). Then
\[
 Q_2=\tfrac12\Phi^\top A_0\Phi+z^\top\Phi+t/2+
 \tfrac12\sum_{l=1}^{14}\left\|\sum_i A_l^{1/2}\phi(d_i)\otimes Y_l(v_i)\right\|^2,\quad
 \Phi=\sum_i\phi(d_i).
\]
Choose an anchor direction \(v\) and vectors \(c_0,\dots,c_b\) of length 16. Put
\[
 C=\tfrac12(t-(z-c_0)^\top A_0^{-1}(z-c_0)-
       \sum_{l=1}^b c_l^\top A_l^{-1}c_l),\qquad
 F(d,u)=\sum_{l=0}^b G_l(u)c_l^\top\phi(d)-D(d).
\]
Completing the square with \(A_l^{-1/2}c_l\otimes Y_l(v)\) in positive degrees and using the quadratic minimum in degree zero gives
\(Q_2-\sum D\ge C+\sum_i F(d_i,v_i\cdot v)\).

**At least one middle neighbor.** Choose the nearest middle neighbor \(m\) and let \(v=v_m\). The first six rows of [tangent2.json](tangent2.json) correspond to the six intervals cut by \(2.02,2.025,2.03,2.045,2.14,2.22,2.25\). They contain \(c_0,\dots,c_6,r\) in units of \(10^{-14}\). The [verifier](tangent.py) checks, on the whole respective interval,
\[
 F(d_m,1)\ge r,\qquad
 F(d_i,u_{mi})+10^{-6}p(d_m)\mathbf1_{d_i\le2.25,\ u_{mi}\ge0.31}\ge0\quad(i\ne m),
 \qquad 10^6(C+r)>2510.
\]
Every indicated charge is available because \(p\) is nondecreasing. This proves (2).

**No middle neighbor.** The last three rows contain \(c_0,r\) for \(b=0\), indexed by \(k=78,79,80\), with the same scaling. They give
\[
 F(d,u)\ge\mathbf1_{\rm near}(d)(r+0.02(d-2)),\qquad
 10^6(C+kr)>1475,\ 365,\ 986
\]
respectively. Also \(10^6r<-1325\) in the first case and \(10^6r>2300\) in the last. This proves (2) when \(n\le77\) or \(n\ge81\). Otherwise use \(k=n\). As
\(u_{ij}\le 1/2+(d_i-2+d_j-2)/4\) by multiplying out the cosine law,
\[
 1000\sum_{i<j\ {\rm near}}(u_{ij}-0.5)_+
 \ \le\ 20000\sum_{i\ {\rm near}}(d_i-2).
\]
Thus we can increase \(q_0\) to \(q\) on near pairs. We now use their angular constraints.

## 3. A three-point certificate for the remaining sum

On any subset of \(m=78\) or \(79\) near directions the verifier proves
\[
 \sum_{i<j}q(u_{ij})+\sum_{i<j<k}\tau_{ijk}
   >\begin{cases}2038&m=78,\\2147&m=79.\end{cases}
 \tag{3}
\]
Here and below the sums are over that subset. For 80 directions take any 79 since every summand is nonnegative. Combined with §2 this gives (2) in all cases.

To prove (3), let \(Z_l\) denote the normalized Gegenbauer polynomial in dimension five. Put
\[
 J_l(x,y,z)=((1-x^2)(1-y^2))^{l/2}
 Z_l\left(\frac{z-xy}{\sqrt{(1-x^2)(1-y^2)}}\right)
\]
using polynomial continuation. The rational data in [angular.json](angular.json) have matrices \(F_l\succeq0\), numbers \(g_1,\dots,g_{14}\ge0\) and scalar \(r\), all divided by the recorded scale. Define \(W(x,y,z)\) to be the cyclic average of
\[
 \sum_{l=0}^{6}J_l(x,y,z)\,
   b_l(x)^\top F_l b_l(y),
\]
where \(b_l\) lists Chebyshev polynomials of the first kind through degree \(6-l\). The matrix symmetry makes \(W\) symmetric in all three variables. Put
\[
 a(u)=W(1,u,u)+\sum_{l=1}^{14}g_l G_l(u),\qquad
 c=W(1,1,1)/6+\tfrac12\sum_l g_l .
\]
Then \(mc+\sum a+\sum W\ge0\), with \(W\) evaluated at the three angular coordinates of each triple. This is Li's Lemma 6.2 in another polynomial basis, plus half the spherical harmonic sums. Indeed, anchoring at one vector, \(J_l\) is the harmonic Gram kernel for projections on its orthogonal sphere with factors \((1-x^2)^{l/2}\). Summing over ordered triples, including coincidences, is nonnegative by the matrix signs. Division by six separates the displayed terms.

With \(w=3/5\), [angular.py](angular.py) checks
\[
 \begin{aligned}
 a(u)+r&\le(1-w)q(u)+0.001,\\
 W(x,y,z)&\le\tau+\tfrac{w}{77}(q(x)+q(y)+q(z))+0.0005,\\
 \binom m2(r-0.001)-mc-\binom m3 0.0005&>2038,\ 2147
 \quad(m=78,79\text{ respectively}).
 \end{aligned}
\]
Each pair occurs in at most 77 triples, proving (3).

For the second comparison, \(\tau\ge0\) always. If \(x+y+z\le1.19\), the triple overlap vanishes by Cauchy–Schwarz against the sum of the three directions, since \(9/(3+2\cdot1.19)>1.67\). Use \(\tau=-10^6\sum_{j=0}^2 f_j(x,y,z)\) there. Each \(f_j\) has exactly the form of \(W\), with Li's matrices, Legendre bases and degrees \(12,8,6\) respectively. If all three coordinates belong to \([0.49,0.51]\), [the near-regular comparison](TRIPLES.md) gives \(\tau>0.31\).

## 4. Numerical verification and density

The [pair appendix](PAIRS.md) details the Bernstein and interval arithmetic conventions. The tangent tests use rational bivariate Bernstein coefficients. The upper angular limit comes from the cosine law at the upper endpoints of the corresponding radial intervals. The checker uses \(2.58457>2R\) and tests both formulas at internal breaks. For cap volume \(S(d)\) it uses Li's six-dimensional expression in §10. Since \(S'(d)=-(4\pi^2/15)(R^2-d^2/4)^{5/2}\), the fifth derivative is positive on \([2,2R)\), having the sign of \(3s-3-s^2/2\) for \(s=d^2/R^2\in[4/1.67,4)\). Taylor expansion to order four at the right endpoint is an upper bound to its left. Round each coefficient of powers of the nonnegative displacement upward to a multiple of \(10^{-20}\). The final interval reaching \(2R\) uses the left endpoint value by monotonicity.

The angular tests use exact rational polynomial expansion. In each \(J_l\), expand each power \((z-xy)^{l-2j}\) and multiply by \((1-x^2)^j(1-y^2)^j\). The checker forms Bernstein tensors separately for \(W\) and \(W+10^6\sum f_j\), rounding upward in units \(10^{-7}\) before subdivision. It considers sorted coordinates \(x\le y\le z\), with four roots according to the number above \(0.5\), skipping impossible order, sum below \(-1.5\), or negative Gram determinant throughout a box. The determinant test uses the maximum corner product \(xyz\) and minimum coordinate squares in \(1+2xyz-x^2-y^2-z^2\). Each \(q\) is bounded below separately on the coordinate interval, and the appropriate tensor must pass the comparison using the available lower estimate of \(\tau\).

Finally sum (2) and apply (1). For density, the centers in any ball of radius \(L+1\) have their crops contained in the ball of radius \(L+1+R\), while their number times \(V\) bounds occupied volume in the radius-\(L\) ball. Take \(L\) to infinity. In the periodic saturated case the covered crop fraction is at most \(1-0.000080\) by [a19](../a19/README.md), so expanding windows give the same bound multiplied by this factor. The [periodization and saturation reduction](../../flags/README.md#1-geometric-setup) gives the stated result for arbitrary packings.

[li]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/paper.pdf
[data]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/data/D6/D6_BONF_R8_5_2BLK.json

