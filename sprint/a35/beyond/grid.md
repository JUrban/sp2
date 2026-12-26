# An explicit interlacing grid

This is the continuous calculation for [the finite upper bound](upper.md).
The poles and zeros below are both given by elementary formulas.
The log-uniform poles are related to [Astra 57's construction](../../a57/hierarchy.md).
We use half-step zeros, an estimate of the entropy error from
differentiating the log transform, and a quantitative spacing estimate
for the finite sampling.

Let $L=\log n$, $h=1/L$, $k=\lfloor L(L-2\log L)\rfloor$,
$p=2k+1$, $d_0=e^{-kh}\asymp L^2/n$. For $-k\le i\le k$ put
$$
 x_i=e^{ih},\quad a_i=\sqrt{x_i+1/4}-1/2,\qquad
 y_i=e^{(i+1/2)h},\quad b_i=\sqrt{y_i+1/4}-1/2 \quad(i<k).
$$
Here $i$ is an integer index. The displayed order is increasing.
Reverse it for highest weights. Define
$$
 R_i=\frac{\prod_j(x_i-y_j)}{\prod_{l\ne i}(x_i-x_l)},\quad
 G(s)=s\frac{\prod_j(s+y_j)}{\prod_i(s+x_i)}
     =\sum_i R_i\frac{s}{s+x_i},\quad
 F_i=\frac{\sqrt{x_i}}{1+2a_i}R_i.
$$
The partial fraction identity gives $\sum R_i=1$ and interlacing
gives $R_i>0$. Also let
$$
 H(a)=(1+a)\log(1+a)-a\log a,\quad
 u_i=H'(a_i)=\log(1+1/a_i),\quad
 U=\sum H(a_i)-\sum H(b_j),\quad
 Z=1-2\sum F_i,\quad T=\frac{\sum F_i u_i^2}{2Z}.
$$
We will prove
$$
 Z\asymp\sqrt{d_0},\qquad
 U+\tfrac12\log(Z/2)=-\Lambda+O(d_0),\qquad
 T=\pi^2/6+O(\sqrt{d_0}). \tag{1}
$$

## Transform and moments

Use the cut from [the moment proof](moments.md) with $b=1/2$ and
$$
 W(z)=\sqrt{z^2-1/4}\,
 \frac{\prod_j(z^2-1/4-y_j)}{\prod_i(z^2-1/4-x_i)}.
$$
The residues at $\pm(a_i+1/2)$ are $F_i$. The density from the
cut is
$$
 \omega(t)=\frac{G(s)}{\pi\sqrt s},\qquad s=1/4-t^2,\quad |t|<1/2 .
$$
As in the moment proof, integration of $W$ and $W\Psi^2$ gives
$$
 \int\omega=Z,\qquad
 T=\int_{-1/2}^{1/2}(\pi^2/4-\psi(t)^2)\frac{\omega(t)}Z\,dt,
 \qquad \psi(t)=\tfrac12\log\frac{1/2+t}{1/2-t}.
$$
This uses $\Psi(a_i+1/2)=u_i/2$.
The log integral is elementary. For $r=a(a+1)$ one has
$\int_{-1/2}^{1/2}\log(s+r)\,dt=2H(a)-2$, also at $a=0$ by continuity.
Consequently
$$
 D=\log Z-\int\log\omega(t)\,dt
   =2(U+\tfrac12\log(Z/2)+\Lambda).
$$
For $R=\omega/Z$ one has $\int (R-1)^2/(1+R)\ll D$.
As in the rational-function argument after (1) of
[the moment proof](moments.md), $R$ is bounded by four times
the arcsine density. The fourth moment of $\psi$ under that density
is finite. By Cauchy–Schwarz and the second moment $\pi^2/12$
of $\psi$ under the uniform distribution this gives
$|T-\pi^2/6|\ll\sqrt D$.

## Entropy error

Put $f(u)=e^u/(1+e^u)$.
For $d_0\le e^u\le1$,
$$
 \frac d{du}\left(\log G(e^u)-\tfrac12u\right)
 =
 \tfrac12-\sum_{j=-k}^{k-1}
 \big[f(u-jh)-f(u-(j+1/2)h)\big]-f(u-kh).
$$
Extending the sum to all integers costs $O(d_0e^{-u}+d_0e^u)$.
Indeed the summands integrate $f'$ on disjoint intervals of length
$h/2$, and the omitted intervals lie in the two tails. The infinite
sum is $1/2+O(L e^{-2\pi^2 L})$, uniformly in $u$.
To see this, periodize $f'$ at period $h$ and integrate on an
interval of length $h/2$. Its Fourier transform
$\int e^{-i\xi v}f'(v)\,dv=\pi\xi/\sinh(\pi\xi)$ follows from the
beta integral, and the Fourier series is absolutely convergent.
The last term in the derivative is $O(d_0 e^u)$. Integrating from
$0$ to $u$ therefore gives
$$
 \log A(s)=O(d_0/s),\qquad
 A(s)=\frac{G(s)}{\sqrt s\,G(1)},\qquad d_0\le s\le1.
$$
Below $d_0$, the partial fraction formula gives
$A(s)\asymp\sqrt{s/d_0}$ since $x_i\ge d_0$.
This shows $Z\asymp G(1)$ and
$$
 D=\log\int A\,dt-\int\log A\,dt
 \le\int(A-1-\log A)\,dt\ll d_0 .
$$
Indeed on $s\ge d_0$ use $O(d_0^2/s^2)$ and on $s<d_0$
use $O(1+|\log(s/d_0)|)$. Near the endpoints $s$ is comparable
to distance to the nearer end. The density factor $dt/ds$ is
bounded there.

Finally $\log G(1)$ is $-\log(1+e^{kh})$ plus the sum of the
integrals of $f$ on $[jh,(j+1/2)h]$ for $-k\le j<k$.
By monotonicity this sum differs from half the integral on
$[-kh,kh]$ by $O(h)$, proving $G(1)\asymp \sqrt{d_0}$.
This proves (1).

## Bounds on individual edge factors and spacings

Put
$$
 B_r=\prod_{j=1}^r\frac{1-e^{-(j-1/2)h}}{1-e^{-jh}}.
$$
Factoring the residue products gives
$R_i=e^{-(k-i)h/2}B_{k-i}B_{k+i}$.
For $r\le L$,
$B_r\ll (1+r)^{-1/2}$ by taking out the product
$\prod_{j=1}^r(1-1/(2j))$. The remaining factor is bounded since
$\log((1-e^{-x})/x)$ has bounded derivative on $[0,1]$.
For larger $r$ use monotonicity. Since
$\sqrt{x_i}\sqrt{d_0}=e^{-(k-i)h/2}$ and $x_i=a_i(1+a_i)$,
$$
 \frac{F_i}{a_i Z}\ll B_{k-i}B_{k+i},\qquad
 \sum_i\frac{F_i}{a_i Z}\ll L,\qquad
 \frac{F_0}Z\ll L^{-1}. \tag{2}
$$
In the last inequality the subscript $0$ denotes $x_0=1$.
For the sum, all but $O(L)$ endpoint terms are $O(1/L)$ each,
and the remaining terms are bounded.

For $a(s)=\sqrt{1/4+s}-1/2$, the log derivative
$d\log a(s)/d\log s=(1+a)/(1+2a)$ lies between $1/2$ and $1$.
Thus consecutive entries of the interlacing list have distance
at least $c/L$ times the larger for an absolute $c>0$.
More generally
$$
 |a_i-b_j|\gg a_i\min(1,|i-j-1/2|/L),
 \qquad
 \sum_j |a_i-b_j|^{-2}\ll L^2/a_i^2 . \tag{3}
$$
The last estimate uses $p\le 3L^2$. The same distance estimate
holds for $a_i,a_j$ with nonzero index difference.
Also
$$
 \sum_i \sqrt{a_i}\,u_i+\sum_i a_i u_i^2\ll L,\qquad
 \max_i u_i\ll L .
$$
These follow by geometric summation, since for $x_i\ge1$ the first
summand is $O(x_i^{-1/4})$, while for $x_i\le1$ it is
$O(x_i^{1/2}(1+|\log x_i|))$.
