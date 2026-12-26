# A uniform saving on nearly regular triples

Use [the notation of the proof](README.md) and fix three near neighbors. Let \(u_{ij}\) be their angular inner products, \(G=(u_{ij})\), \(h_i=d_i/2\), and \(f=\sum_{j=0}^2 f_j\) Li's three-point polynomial. Throughout this appendix assume \(0.49\le u_{ij}\le 0.51\) off the diagonal. We prove
\[
 10^6\big(f(u_{12},u_{13},u_{23})+\Pi^{(3)}\big)<-0.31 .
\]

## Regular value

Put \(H=G^{-1}\), \(\lambda=Hh\), \(p^2=h^\top Hh\), \(\delta=1.67-p^2\), \(D=\operatorname{diag}(\lambda)\), \(Q=D^{-1}HD^{-1}\) and \(q(x)=x^\top Qx\). When \(\lambda>0\), [Li's Lemma 5.1 and equation (5.1)](https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/paper.pdf) give zero overlap if \(\delta\le0\), and otherwise
\[
 10^6\Pi^{(3)}= C\,\mathbb E F(\delta q(x)),\qquad
 C=\frac{10^6\,4\pi\,\delta^{9/2}}{945\sqrt{\det G}\prod_i\lambda_i},
\]
where \(x\) is uniform on the two-simplex and
\(F(c)=\int_0^\infty \tau^2(1-\tau-c\tau^2/4)_+^{3/2}\,d\tau/\mathrm{B}(3,5/2)\).
The *whole* expression increases in \(\delta\) with all other arguments fixed, by changing variables to \(\delta\tau\). \(F\) is convex decreasing and \(F'(0)=-6/11\) by beta integration.

Use a subscript 0 for regular values, where \(h=\mathbf 1\) and \(u_{ij}=1/2\) for distinct indices. Then \(H_0=2I-\mathbf 1\mathbf 1^\top/2\), \(\det G_0=1/2\), \(\lambda_0=\mathbf 1/2\), \(\delta_0=0.17\), \(Q_0=8I-2\mathbf 1\mathbf 1^\top\), and \(\mathbb E q_0=2\). The [verifier](bonus.py) proves
\[
 C_0<52,\qquad C_0\,\mathbb E F(0.17 q_0)<44.042.
\]
To see how, subdivide the triangle twice into four by joining edge midpoints. Each resulting triangle with vertex rows \(X\) has weight \(1/16\). Conditional on this triangle the quadratic is distributed as \(x^\top Vx\), \(V=XQ_0 X^\top\). Compute its mean \(m\) and variance \(v\) using \(\mathbb E x^a=2\prod_i a_i!/(2+\sum_i a_i)!\). Its minimum is at least \(b=\max(2/3,\min V_{ij})\). By Li's Lemmas 5.3 and 5.4, with \(z(t)=2/(1+\sqrt{1+t})\), \(\eta=1-z(0.17m)\), its conditional mean kernel is at most
\[
 z(0.17m)^3\left(1+\tfrac9{11}\eta+\tfrac{18}{143}\eta^2
       -\tfrac2{143}\eta^3+\tfrac9{2431}\eta^4\right)
 +\tfrac{45}{143}z(0.17b)^7\,(0.17)^2 v .
\]
This follows by integrating the quartic Taylor upper bound for \((1+y)^{3/2}\) in Li's (5.2) and bounding \(F''\) above by \(90z^7/143\). The arithmetic uses exact moments and Arb balls.

## Comparison with regular values

Write \(e_i=d_i-2\in[0,0.02]\), \(E=\sum e_i\), and \(B_\pm=\sum_{i<j}(\pm(u_{ij}-1/2))_+\). Put \(Z=E/2+B_-\le0.06\). By the law of cosines,
\(u_{ij}\le 1/2+(e_i+e_j)/4\), which follows on multiplying through by \(2d_i d_j\). Hence \(B_+\le E/2\) and \(B_++B_-\le Z\).
Put \(T=G-G_0\), so \(\|T\|_2\le\|T\|_\infty\le\min(Z,0.02)\) in operator norms. Thus \(G\) is positive definite with least eigenvalue at least \(0.48\). Evaluating \(2h^\top y-y^\top Gy\) at \(y=\lambda_0\) gives
\[
 p^2\ge 1.5+E/2-(B_+-B_-)/2\ge1.5+Z/2 .
\]
It suffices to use \(\delta'=0.17-Z/2\) for the upper estimate.

With \(\xi=\lambda-\lambda_0\) and \(b'=e/2-T\lambda_0\), one has \(\xi=H_0 b'-H_0 T\xi\). Here \(\|b'\|_\infty\le0.02\), \(\|b'\|_1\le 2Z\), and \(0\le \mathbf 1^\top b'\le Z\). Also \(-Z/2\le b'_i\le 1.5Z\), hence \(\|H_0 b'\|_\infty\le3Z\). Since \(\|H_0\|_\infty=\|H_0\|_1=2.5\), this gives
\[
 \|\xi\|_\infty\le\min(0.053,3.16Z),\quad
 \|\xi\|_1\le5.27Z,\quad \mathbf 1^\top\xi\ge-0.053Z .
\]
The last estimate uses \(\mathbf 1^\top H_0=\mathbf 1^\top/2\) and \(\sum |T_{ij}|\le2Z\). In particular \(\lambda_i>0\).
Using \(\log(1+2s)\ge2s-2.51s^2\) for \(|s|\le0.053\) yields \(\sum_i\log(2\lambda_i)\ge-0.85Z\).
Along the segment from \(G_0\) to \(G\), the inverse differs from \(H_0\) by operator norm at most \(2(0.02)/0.48<0.084\) by the resolvent identity. Integrating the trace derivative of the logarithmic determinant gives \(\log(\det G/\det G_0)\ge-1.2Z\) since all off-diagonal entries of the inverse have magnitude below \(0.6\). Thus the prefactor with \(\delta'\) in place of \(\delta\) is at most
\[
 C_0 \exp((-4.5/0.34+0.85+0.6)Z)\le C_0 e^{-11.7Z}.
\]

Next \(H\succeq H_0/(1+2Z)\) because \(G\preceq G_0+ZI\). Write \(D^{-1}/2=I+D'\), where \(\|D'\|_2\le 6.32Z/(1-0.106)<7.1Z\). The eigenvalues of \(Q_0\) lie between 2 and 8. Therefore
\[
 q(x)\ge \frac{q_0((I+D')x)}{1+2Z}
 \ge \frac{(1-2\cdot 2\cdot7.1 Z)q_0(x)}{1+2Z}
 \ge (1-31Z)q_0(x).
\]
Here the second inequality keeps the linear terms and uses Cauchy–Schwarz in the \(Q_0\) norm. Consequently \(\delta' q(x)\ge[0.17-(0.5+31\cdot0.17)Z]q_0(x)\). The Lipschitz bound \(6/11\) and mean of \(q_0\) show that the mean kernel increases by at most \(6.3Z\). Together,
\[
 10^6\Pi^{(3)} \le (44.042+52\cdot 6.3 Z)e^{-11.7 Z}
 \le44.042e^{-4.2Z}\le44.042-140Z.
\]
For the last step use \(e^{-t}\le1/(1+t)\) and \(0\le Z\le0.06\).

Finally [bonus.py](bonus.py) checks that \(10^6 f\) is below \(-44.358\) at the regular angles, and each first derivative has magnitude below \(84\) on the cube. It uses the derivative Bernstein coefficients, given by differencing consecutive coefficients on each line and multiplying by degree over interval length. By symmetry one axis suffices. Thus \(10^6 f\le-44.358+84Z\). This proves the claimed saving.

