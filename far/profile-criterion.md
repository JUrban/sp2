# An exponential-profile triangle criterion

Let \(0<R<1\). Put \(D=\sqrt{1+R}-1\), \(I=[(1-R)/2,\,1-1/(2(1+R))]\), and
\[
  L_R=\frac{\operatorname{atanh}(D)}{D}-\frac{1}{2(1+R)} .
\]
Suppose the normalized Gegenbauer polynomial has the form
\(Q(t)=(t-1/2)w(t)-\delta\), where \(\delta>0\),
\(w\ge0\) on \([-1,1/2]\), and \(w>0\) on \(I\). Suppose
\[
   (\log w)'(t)\le \frac{M}{1+t}\qquad(t\in I)
\]
for some \(M\ge0\). Then the one-shell cyclic triangle sign follows for the compact profile \(h(v)=e^{-\lambda (v-1)}\) on \(1\le v\le1+R\) with \(\lambda\ge M L_R\). Positive definiteness separately requires \(Q\) to have nonnegative Gegenbauer coefficients.

## Proof

Write the ordered squared sides as \(T,T(1+x),T(1+z)\) with \(0\le x\le z\le R\) and \(T\ge1\). If the longest squared side exceeds the support, the only potentially surviving angular term is evaluated at \(t\le1/2\), where \(Q(t)<0\).

Otherwise put \(b=\sqrt{1+x}\), \(c=\sqrt{1+z}\). The cosines \(t,\alpha,\beta\) opposite the sides in decreasing length order lie in \(I\). Factoring the cosine rule gives
\[
 \log\frac{1+\alpha}{1+t}
 =2\operatorname{atanh}(c-b)-\log(c/b),\qquad
 \log\frac{1+\beta}{1+\alpha}
 =2\operatorname{atanh}((b-1)/c)-\log b.
\]
We have \(c-b\le(z-x)/2\) and \((b-1)/c\le x/2\), and both differences are at most \(D\). The function \(\operatorname{atanh}(y)/y\) increases on \([0,1)\), by its power series. Also
\[
  \log(c/b)\ge\frac{z-x}{2(1+R)},\qquad
  \log b\ge\frac{x}{2(1+R)}.
\]
Thus the two logarithmic ratios are at most \(L_R(z-x)\) and \(L_R x\), respectively.

Divide the cyclic sum by the positive product of the two short-side radial features. Its angular terms are \(Q(t)+A Q(\alpha)+E Q(\beta)\), where \(A=e^{-\lambda T(z-x)}\) and \(E=e^{-\lambda Tz}\). Set
\[
   U=A\,w(\alpha)/w(t),\qquad V=E\,w(\beta)/w(t).
\]
The two ratio bounds and \(\lambda\ge M L_R\) give \(0\le V\le U\le1\). The sum of the three cosines is \(1+r_{\rm in}/r_{\rm circ}\le3/2\), using Euler's inradius inequality. When \(\alpha\ge1/2\), it follows that
\((t-1/2)+U(\alpha-1/2)+V(\beta-1/2)\le0\).
When \(\alpha<1/2\), the same expression is at most
\((t-1/2)+V(\alpha+\beta-1)\le0\). The decrement
\(-\delta(1+A+E)\) makes the cyclic sign strict.

## Explicit family

For \(k\ge n\), the polynomial \((t-1/2)(1+t)^k\) has nonnegative Gegenbauer coefficients and positive constant coefficient. Indeed, let \(a_j(k)\) be the coefficient of degree \(j\) in \((1+t)^k\). The Rodrigues formula and integration by parts give \(a_j(k)>0\) for \(j\le k\) and
\[
 \frac{a_j(k+1)}{a_j(k)}
 =\frac{2(k+1)(k+(n-1)/2)}{(k+1-j)(k+n-1+j)}.
\]
The quotient is smallest at \(j=0\), where it exceeds \(3/2\) for \(k\ge n\). Subtracting a sufficiently small positive constant preserves all coefficient signs. This family satisfies the criterion with \(M=k\) and any \(0<R<1\).

At \(k=n\), normalizing the constant coefficient to 1 after subtracting half of it gives \(Q(1)=(8/(3\sqrt3)+o(1))^n\). This follows by maximizing \((1+t)\sqrt{1-t^2}\) at \(t=1/2\) in the Gegenbauer constant integral. The criterion addresses the angular and triangle proof. Obtaining a sharper packing exponent also needs a radial inequality with a controlled origin charge and a family with better angular normalization.
