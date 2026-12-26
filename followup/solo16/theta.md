# A modular Fourier function in dimension 16

**Theorem under review.** For unit balls in sixteen dimensions suppose that all squared distances between distinct centers lie in
\[
  \bigcup_{m=1}^\infty [4m,4m+2].
\]
Then the upper number density is at most $1/16$, and hence the fraction of volume occupied is at most $\pi^8/(8!\,16)$. The Barnes–Wall lattice attains this bound. Every periodic equality case has all squared distances even, so the list in [Theorem 5](sharp16.pdf) applies.

This is an infinite set of intervals with nonempty interior. The local positive-tolerance theorem in the linked paper has a finite range and permits errors of either sign. Neither theorem disposes of the sign changes in the unrestricted problem.

## The function

Use the Fourier kernel $e^{-2\pi i x\cdot y}$. We construct radial Schwartz functions $f,g$ on $\mathbb R^{16}$ with $\widehat f=g$ such that
\[
 f(0)=\frac{\pi}{2},\qquad f(\sqrt2)=\frac{\pi}{64},\qquad
 g(0)=8\pi,\qquad g(1)=\frac{\pi}{4}.
\]
Here and below the argument of a radial function can be a radius. The function $g$ is strictly positive except for double zeros at squared radii $2,3,\ldots$. For $s>2$, $f(\sqrt{s})$ has the sign of $-\sin(\pi s/2)$, including simple zeros at $4,6,8,\ldots$.

The choice of different multiplicities on the two sides corresponds to the different radii in Barnes–Wall and its dual. The starting point is the contour method of [Viazovska](https://arxiv.org/abs/1603.04246). The calculation below uses the logarithm of the elliptic modular lambda function.

## Theta identities

In the upper half-plane put $q=e^{\pi i z}$ and
\[
 a=\theta_2(z)^4,\qquad b=\theta_3(z)^4,\qquad c=\theta_4(z)^4=b-a ,
\]
where the theta sums have terms $q^{(n+1/2)^2},q^{n^2},(-1)^n q^{n^2}$ respectively, with $n$ ranging over $\mathbb Z$. All three fourth powers are nonzero. Put $\ell=\log(a/b)$, using the holomorphic branch real on the positive imaginary axis. The theta transformation laws give
\[
 (a,b,c)(z+1)=(-a,c,b)(z),\qquad
 (a,b,c)(-1/z)=-z^2(c,b,a)(z).
\]
In particular $\ell(z+2)=\ell(z)+2\pi i$ by the expansion at infinity. For $V z=z/(1-z)$ one has
\[
 (a,b,c)(Vz)=(1-z)^2(b,a,-c)(z),\qquad
 \ell(Vz)=-\ell(z).
\]
Indeed $V=STS^{-1}$ for $S z=-1/z$, $T z=z+1$. The sum of the two logarithms is a constant multiple of $2\pi i$. It tends to zero as $z=it$ tends to zero because $\ell(Sw)=\log(c(w)/b(w))$ with the branch tending to zero at infinity, and $V(Sw)=S(w+1)$.

Use
\[
 \Phi=\frac{a+b}{abc^2},\qquad
 \psi=-\Phi\ell-\frac{2}{abc}.
\]
The two identities that will control the contour are
\[
 \psi(z+2)=\psi(z)-2\pi i\Phi(z),\qquad
 (1-z)^6\psi(Vz)=-\psi(z).
 \tag{1}
\]
In particular $\psi(z+2)+\psi(z-2)-2\psi(z)=0$.

At $z=it$, $t>0$, this $\psi$ is positive. In fact $0<a/b<1$ and
$-\log x>2(1-x)/(1+x)$ for $0<x<1$ by differentiation. As $t\to0$, $\psi(it)=O(t^6 e^{-\pi/t})$. To see this, use $S$ and note that
\[
 C(w)=w^6\psi(-1/w)=\frac{(b+c)\log(c/b)+2a}{bca^2}=O(q)
 \qquad(\operatorname{Im}w\to\infty),
 \tag{2}
\]
where the numerator vanishes to third order in $a/b$. The estimate is uniform for bounded real parts.

Write $L=\log16$. As $t\to\infty$ we have
\[
 \psi(it)=\frac{e^{\pi t}}{16}(\pi t-L-2)+2(\pi t-L)+\frac12
             +O((1+t)e^{-\pi t}).
 \tag{3}
\]
This follows from $a=16q+64q^3+O(q^5)$ and $b,c=1\pm8q+24q^2+O(q^3)$ with the indicated signs.

## Frequency side

Along paths with vertical approach to the initial cusps, put
\[
 g(\sqrt{s})=i\left(
 \int_2^i\psi(z-2)e^{\pi i s z}\,dz+
 \int_{-2}^i\psi(z+2)e^{\pi i s z}\,dz-
 2\int_0^i\psi(z)e^{\pi i s z}\,dz\right).
 \tag{4}
\]
By (2) these Gaussian integrals define a radial Schwartz function. Every Schwartz seminorm of the Gaussian grows at most polynomially in $1/\operatorname{Im} z$ along the initial vertical paths. The endpoint $i$ may be replaced by any common point by (1).

For $s>1$ take it to $i\infty$. The horizontal joins disappear by (3) and its expansion in a bounded strip. Consequently
\[
 g(\sqrt{s})=4\sin^2(\pi s)\int_0^\infty \psi(it)e^{-\pi st}\,dt .
 \tag{5}
\]
To continue past 1, subtract the first term of (3) from the integrand before the exponential factor and add its transform
\[
 \frac1{16\pi}\left(\frac1{(s-1)^2}-\frac{L+2}{s-1}\right).
\]
The new integral converges for $s>0$. This formula after multiplication by the sine square agrees with (4) by analytic continuation. It gives $g(1)=\pi/4$. The linear term $2\pi t$ in (3) gives $g(0)=8\pi$.

For $0<s<1$ the displayed rational term is positive. The subtracted integrand is positive as well. If $\pi t\le L+2$ this follows from $\psi(it)>0$. Otherwise use the Jacobi products, here at $0<q=e^{-\pi t}<1$, to obtain
\[
 \frac{a}{b}=16q\prod_{m\ge1}
    \left(\frac{1+q^{2m}}{1+q^{2m-1}}\right)^8<16q,\qquad
 \frac{ac^2}{16q}=\prod_{m\ge1}
    (1-q^{2m})^{12}(1+q^{2m})^8(1-q^{2m-1})^{16}<1 .
\]
Thus $\Phi>1/(16q)$ and
$\psi=\Phi(-\ell-2c/(a+b))>(\pi t-L-2)/(16q)$.
This proves all assertions on $g$.

## Physical side

Take $f=\widehat g$. Fourier inversion gives $\widehat f=g$. The Gaussian transform in dimension 16 replaces $z$ by $-1/z$ with prefactor $z^{-8}$. With $w=-1/z$, the transformed differentials in (4) have functions
\[
 A(w)=w^6\psi(-1/w-2),\qquad B(w)=w^6\psi(-1/w+2),\qquad
 C(w)=w^6\psi(-1/w).
\]
Their initial endpoints are $-1/2,1/2,i\infty$ respectively. We have $A+B=2C$ and
\[
 A(w-1)=-B(w).
 \tag{6}
\]
Indeed for $z=2-1/w$ one has $Vz=-1/(w-1)-2$ and $1-z=(1-w)/w$. Apply the second identity of (1). The paths from $\pm1/2$ may be made vertical at the start. In the original variable this changes vertical approaches at $\pm2$ by horizontal errors of order the square of the height, on which the cusp estimate (2) still holds after translation. Thus the connecting integrals vanish.

For $\operatorname{Im}w\to\infty$ in a bounded strip,
\[
 w^6\Phi(-1/w)=-\frac{b+c}{bca^2}
 =-\frac{1}{128q^2}-\frac14+O(q^2).
\]
As $B=C-2\pi i w^6\Phi(-1/w)$, (2) gives
\[
 K(t)=i B(1/2+it)=\frac{\pi}{64}e^{2\pi t}-\frac{\pi}{2}+O(e^{-\pi t})
 \quad(t\to\infty).
 \tag{7}
\]
For $s>2$ move the common endpoint to $i\infty$ as before. The integral with $C$ disappears. The other two combine by (6) to give
\[
 f(\sqrt{s})=-2\sin(\pi s/2)\int_0^\infty K(t)e^{-\pi st}\,dt.
 \tag{8}
\]
Continuing by subtracting the first two terms of (7), the integral has polar part $1/(64(s-2))-1/(2s)$, giving $f(\sqrt2)=\pi/64$ and $f(0)=\pi/2$.

To check the sign, take $w=1/2+it$, $z=2-1/w$, and $w'=-1/z=-1/2+i/(4t)$. Then $B(w)=(2it)^6 C(w')$ by (2). At $w'$ the theta powers have
\[
 b=U-iV_0,\qquad c=U+iV_0,\qquad a=-2iV_0
\]
with $U,V_0$ real and $V_0>0$. Indeed the first two series are conjugates, and $a$ is nonvanishing with negative imaginary part at high imaginary argument on this line. Put $\alpha=\arg(U+iV_0)\in(0,\pi)$. By continuity from the cusp, $\log(c/b)=2i\alpha$ on this entire vertical line. Substitution gives
\[
 K(t)=64t^6\frac{V_0-U\alpha}{V_0^2(U^2+V_0^2)}>0 .
\]
When $U\le0$ positivity is immediate. Otherwise it follows from $\tan\alpha>\alpha$. This proves (8) with strictly positive Laplace kernel.

## Density and equality

For a finite set of centers in $B_R(y)$ let $\nu$ be their counting measure, of mass $N$, and $\sigma$ be volume measure on $B_{R+\sqrt R}(y)$. The form
\[
  [\mu,\eta]=\iint f(x-z)\,d\mu(x)\,d\eta(z)
\]
is positive semidefinite by $g\ge0$. Since all permitted off-diagonal terms are nonpositive, $[\nu,\nu]\le N f(0)$. Also
$[\nu,\sigma]=N(g(0)+o(1))$ by the tail of $f$, and
$[\sigma,\sigma]=\operatorname{vol}(B_{R+\sqrt R})(g(0)+o(1))$ by dominated convergence applied to ball overlaps. The errors are uniform in the center. Cauchy–Schwarz gives upper number density at most $f(0)/g(0)=1/16$. This avoids periodization across gaps in the distance condition.

In the periodic case Poisson summation gives the same bound, and equality forces every off-diagonal term to vanish. Hence all squared distances are even. The [classification](sharp16.pdf) now applies, and its equality patterns including Barnes–Wall all meet the interval condition.

This is a proof draft. The interval condition excludes $(6,8),(10,12),\ldots$ in squared distance. It cannot be dropped from this particular Fourier test, since (8) is strictly positive on exactly those intervals above squared radius four.
