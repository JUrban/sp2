# Radial averaging with finitely many local derivatives

This is a variant of [the logarithmic radial proof](../../weighted/README.md), itself based on the spherical projection and radial freedom cited there. It admits angles on either side of $s=1/2$. The only angular hypotheses are finite polynomial conditions. No special information on zeros is needed.

Let $n\ge6$, $0<s<1$, $N=n-1$, and let $p$ be a polynomial of degree at most $2L$ with $p\ge0$ on $[-1,1]$ and $p(s),p(1)>0$. Set $F(t)=(t-s)p(t)$. Use the probability measure
$$
 d\mu=c_n(1-t^2)^{(n-3)/2}\,dt,\qquad
 c_n=\Gamma(n/2)/(\sqrt\pi\,\Gamma((n-1)/2)).
$$
Suppose $F$ is positive definite on the sphere and $F_0=\int F\,d\mu>0$. Write $M_p=\int p\,d\mu$.

Choose $0<D<4<T$. If the checks below pass, the occupied fraction of every congruent ball packing in dimension $n$ satisfies
$$
 \boxed{\quad \Delta_n\le \frac{F(1)}{F_0}
 \left(\frac{1-s}{2}\right)^{n/2}
 \frac{2\exp[-Dn/(2N)]}{(1-(1+z)e^{-z})^2},\qquad z=Tn/N.\quad} \tag{1}
$$

## Angular control

Write $c=(1-s)/N$, $h=T/N$, $E=e^h$, $Q=\cosh(h)/(2(1-s)N)$. Check
$$
 QT<1,\quad 0<s-cTE,\quad s+4c<1,\quad
 \cosh(a h)-(1-s)e^{(aT-D)/N}<s\quad(a=1,2).
$$
We will use
$$
 \psi(t)=\frac{p(t)}{p(s)}
  \left(\frac{1-t^2}{1-s^2}\right)^{(n-3)/2}.
$$

For $s-cTE\le t\le s+4c$ put $g=(t-s)/c$, $\theta_0=\arccos s$, $\delta=\arccos t-\theta_0$. With $u_0=\sqrt{1-s^2}$, $u=\sqrt{1-(s+4c)^2}$ and $\omega=c/u$, we have $|\delta|\le\omega |g|\le W:=\omega TE$. Define the trigonometric polynomial
$$
 f(\delta)=p(\cos(\theta_0+\delta))\sin^{n-2}(\theta_0+\delta).
$$
Its frequencies have absolute value at most $b=2L+n-2$. Each complex Fourier coefficient has magnitude at most $M_p/(\pi c_n)$, since the integral of the absolute value over one period is $2 M_p/c_n$. This includes odd $n$.

Let $a_j$ be the Taylor coefficients of $f(\delta)/f(0)$ at zero through degree $M\ge2$. The derivative bound from those $2b+1$ frequencies and Taylor's formula give
$$
 |f(\delta)/f(0)-1|\le |a_1\delta|+H_0\delta^2,\quad
 H_0=\sum_{j=2}^M|a_j|W^{j-2}+
 \frac{(2b+1)M_p}{\pi c_n f(0)}
 \frac{(bW)^{M+1}}{(M+1)!\,W^2}.
$$
As $\psi(t)=f(\delta)u_0/(f(0)\sin(\theta_0+\delta))$, the sine Lipschitz bound yields
$$
 |\psi(t)-1|\le \ell |g| + H g^2,\qquad
 \ell=(1+u_0|a_1|)\omega/u,\quad H=H_0\omega^2u_0/u. \tag{2}
$$

## Pair integral and two tests

Assume unit balls, and set $R=\sqrt{2/(1-s)}e^{D/(2N)}$. Use the weight $\log(R/r)$ only on the annulus $R e^{-h}<r<R$, zero elsewhere. For two centers at distance $d\ge2$ write $r_i$ for their distances from a variable observation point and $t$ for the angle cosine there. As in [the change of variables](../../weighted/README.md), the integral of the product of their two weights times $F(t)$ has the sign of
$$
 \iint_{\substack{0<a,b<T\\ |t|\le1}} ab e^{-x}\,g\psi(t)\,da\,db,
$$
where
$$
 a=N\log(R/r_1),\quad b=N\log(R/r_2),\quad x=a+b,\quad y=a-b,\quad
 v=D-2N\log(d/2)\le D,\qquad t=\cosh(y/N)-(1-s)e^{(x-v)/N}.
$$
Here $b$ denotes a radius variable, unrelated to the frequency cutoff.

The inequality $t\le s$ follows from
$$
 (1+w^2)/2-sw\le (1-s)e^{-v/N},\qquad w=e^{-x/N},
$$
using $|y|\le x$. For $v\le0$, convexity and the endpoint tests at $1,e^{-2h}$ suffice. For $0\le v\le D$, the tests at $e^{-h},e^{-2h}$ suffice on $x\ge T$. All these pairs contribute nonpositively. On the triangle $x\le T$ with $0\le v\le D$, the elementary exponential tangent and the Taylor bound for $\cosh$ give
$$
 -E(x-v)_+\le g\le v-x+Q y^2\le D.
$$
Thus the triangle is feasible and (2) applies throughout.

Use the probability element $ab e^{-x}da\,db$ on the unbounded positive quadrant, and let $\langle\cdot\rangle$ denote unnormalized integration over $x\le T$. Check at $v=0,D$ that
$$
\begin{aligned}
0>&\ \langle v-x+Qy^2\rangle\\
 &+\ell\langle E^2(x-v)^2+2DQ y^2+Q^2 y^4\rangle\\
 &+H\langle E^3|x-v|^3+3D^2Qy^2+3DQ^2 y^4+Q^3 y^6\rangle .
\end{aligned} \tag{3}
$$
This suffices since the right side is convex in $v$ and bounds $\langle g\psi\rangle$ from above. Indeed $g\psi\le g+\ell g^2+H|g|^3$. For $g<0$ use the lower bound on $g$, and for $g\ge0$ use $g\le (v-x)_++Qy^2$ with $(v-x)_+\le D$ in the cross terms.

Under this measure $x$ has density $x^3e^{-x}/6$ and the conditional expectation of $y^{2j}$ is $3x^{2j}/((2j+1)(2j+3))$. These give the formulas in [radial.py](radial.py), integrating by parts for the integer moments and splitting the absolute cube at $v$.

## Density

For ball volume $V_n$, the weight integral is $V_n R^n (1-(1+z)e^{-z})/n$, and the squared-weight integral is at most $2 V_nR^n/n^2$ by extending to the whole ball. Apply the spherical addition formula, or center the equivariant Gram map of $F$, at every observation point with these weights. The double sum is at least $F_0$ times the squared sum of the weights. Integrate and discard the nonpositive off-diagonal pair integrals proved above. Cauchy–Schwarz on the union of supports enlarged to a ball of radius $L_0+R$ for centers in a ball of radius $L_0$ gives (1) on taking the upper density limit. This argument applies to arbitrary packings.
