# A polynomial dual envelope and a finite one-sided gap

For the normalized crossing pairs of [Peng and Wu, §§1–2](https://zenodo.org/records/25408059) (PW), we obtain an effective replacement for both of their Propositions 1 and 2. The approach is to integrate the scaled kernel against a continuous range of dilations and bound its primitive through the turning point. This avoids accumulation of losses over a descending grid. We then compare two moving cutoffs directly.

**Theorem.** Suppose $m\ge10^{24}$ is real, $p=2/\pi$, and $\mu,\nu$ are positive measures on $[q,\infty)$ and $[0,\infty)$, respectively, with $q>0$ and finite Laplace transforms
$$
 f(t)=\int e^{-mtx}\,d\mu(x),\qquad G(t)=\int e^{-mtx}\,d\nu(x)
 \qquad(t>0).
$$
Assume
$$
 G(t)=t^{-m}(1+f(1/t)),\qquad \sup_{t>0}R(t)=1,\qquad R(t)=t^m f(t).
$$
Then
$$
 q<p+4\sqrt{\frac{\log m}{m}},\qquad
 \int_{[0,p]}e^{-mB(x)}\,d\nu(x)+\int_{[p,1]}(ex)^{-m}\,d\nu(x)\le m^2.
 \tag{1}
$$
In particular $q<p+10^{-48}$ for $m\ge10^{100}$, since $(\log m)/m$ decreases. The threshold is chosen for elementary error estimates. There is no integrality or parity requirement on $m$, and no restriction on the mass at zero.

## Notation

Write
$$
 T=1/p,\quad Z(w)=\frac{w}{1-w}\cot(Tw),\qquad
 P(w)=w/Z(w),\quad D(0)=0,\quad D'=PZ',\qquad W(w)=e^{w^2}.
$$
As in PW §§3–4 we use the strip $0\le\Re w\le1$, filling removable singularities. The reflection identities are $Z(1-w)=1/Z(w)$ and $D(w)-D(1-w)=\log Z(w)$. The logarithm is real on the real axis. We have $\Re Z>0$ throughout, $Z(0)=Z'(0)=p$, $D'(0)=0$, $D''(0)=1$, and
$$
 Z(1+iy)=(1+iy)A(y),\qquad A(y)=\tanh(Ty)/y,
 \qquad \Re D(1+iy)=\log A(y),\qquad \Re D(iy)=-\tfrac12\log(1+y^2).
$$
For $0\le x\le p$, let $P(s_x)=x$ on $[0,1]$ and $B(x)=xZ(s_x)-D(s_x)$. Both $Z$ and $P$ increase strictly on $[0,1]$. We use the [strip bounds and descent](../a12/descent.md), in particular $|D'|\le7$, $|D'''|\le88$, $|Z'|\le8$, $|Z''|\le38$ and
$$
 \Re(D(s_x+iy)-xZ(s_x+iy))\le -B(x).
$$
All crossing identities extend holomorphically to $\Re t>0$. For fixed $m$ and any fixed dilation the contours below close horizontally because $\Re Z(s+iy)\ge\Re Z(iy)=y\coth(Ty)/(1+y^2)$, $\Re D$ differs by at most $7$ from its right-edge value, and $|W(s+iy)|\le e^{1-y^2}$. The normalization gives the needed absolute bounds $|f(z)|\le(\Re z)^{-m}$, $|G(z)|\le1+(\Re z)^{-m}$.

## Dual envelope

Let
$$
 K_m(t)=\int_{\Re w=1}W(w)e^{m(D(w)-tZ(w))}\,\frac{dw}{2\pi i},
 \qquad H=\int_{[p,1]}(ex)^{-m}\,d\nu(x).
$$
The following estimates are PW (31)–(35) with $e/(2\sqrt\pi)$ rounded up to $1$. For $b>0$,
$$
 b^m\int_{[1,\infty)} e^{-mbx}\,d\nu(x)\le 2.
$$
Indeed use $G(b)\le1+b^{-m}$ for $b\le1$ and extract $e^{-m(b-1)}$ from $G(b)$ for $b\ge1$. For $C\ge1$ this gives
$$
 C^{-m}\int_{[1,\infty)}|K_m(x/C)|\,d\nu(x)\le2,\qquad
 C^{-m}|K_m(x/C)|\le(ex)^{-m}\quad(x>0)
 \tag{2}
$$
from $b=A(y)/C$ and the maximum of $b e^{-bx}$. These bounds apply also when modulus is taken inside the defining contour integral.

On integrating the identity
$$
 C^{-m} e^{mD(w)}G(Z(w)/C)=e^{mD(1-w)}(1+f(CZ(1-w)))
$$
against $W(w)\,dw/(2\pi i)$ on $\Re w=1$, leave the constant term on this line and shift the $f$ term to $\Re w=0$. The first costs at most $1$, the second at most $C^{-m}$. Hence
$$
 C^{-m}\int_{[0,\infty)} K_m(x/C)\,d\nu(x)\le2.
 \tag{3}
$$
All interchanges with $1\le C\le2$ are absolutely convergent since $(A(y)/C)^m G(A(y)/C)\le1+T^m$.

By (2)–(3) the integral over $[0,1]$ on the left of (3) is at most $4$. Now integrate against $dC/C$ on $[1,2]$. For $0\le x<p$ the averaged kernel is nonnegative by the [uniform saddle lemma](saddle.md). For $p\le x\le1$ the [dilation average lemma](mellin.md) gives
$$
 \int_1^2 C^{-m}K_m(x/C)\,\frac{dC}{C}
 =(ex)^{-m}\int_{x/2}^x(et)^m K_m(t)\,\frac{dt}t
 \ge\frac{.009}m(ex)^{-m}.
$$
Thus $H\le4m\log(2)/.009<500m$. With $C=1$ the contribution from $x>p$ in (3) is bounded in absolute value by $H+2$ by (2). The [saddle lemma](saddle.md) therefore implies
$$
 \int_{[0,p]}e^{-mB(x)}\,d\nu(x)
 \le1000\sqrt m\,(4+H).
$$
Together these prove the second assertion of (1). Including an endpoint in both upper bounds is harmless.

## Reconstruction and the gap

For $1/m\le u\le3/4$ and $t=1/Z(u)$ we claim
$$
 \left|R(t)-\int_{[0,P(u))} e^{-mxZ(u)}\,d\nu(x)\right|
 \le m^4e^{-mD(u)} .
 \tag{4}
$$
This is PW §6 with explicit constants. Apply Cauchy's formula to
$$
 L(w)=W(w)e^{mD(1-w)}f(Z(1-w))
 =W(w)\big(e^{mD(w)}G(Z(w))-e^{mD(1-w)}\big).
$$
On $\Re w=0$ the first expression has modulus at most $|W|$. On $\Re w=1$ the subtracted term and the part from $x\ge p$ have combined modulus at most $(3+H)|W|$ by (2) and its pointwise estimates. The pole factor $1/(w-u)$ costs at most $m$ on either line. For each $0\le x<p$ move its individual right-side integral to $\max(0,s_x-1/m)$ if $s_x<u$ and $\min(1,s_x+1/m)$ otherwise. Each new line is at distance at least $1/m$ from $u$ and at most $1/m$ from $s_x$. Since $|D'-xZ'|\le15$, the shifted integral is bounded by $m e^{15-mB(x)}$ by descent. Exactly when $x<P(u)$ the shift also produces the residue $W(u)e^{mD(u)-mxZ(u)}$. At equality no pole is crossed. The piecewise dependence of the contours on $x$ is measurable and all integrations over $[0,p]$ are against a finite measure. The total error before division is at most $m(4+H)+m e^{15}m^2\le m^4$. Dividing by $W(u)e^{mD(u)}$ proves (4).

Set $d=\sqrt{(\log m)/m}$, $u_0=4d$ and $t_0=1/Z(u_0)$. We have
$$
 D(u_0)\ge7d^2,\qquad Z(u_0)\le p+2.6d
$$
by Taylor's formula and the above derivative bounds. Suppose $q\ge p+4d$. Then $q t_0\ge1+2d$. For $t\ge t_0$,
$$
 R(t)\le e^{-m I(qt)}\le m^{-1},\qquad I(v)=v-1-\log v,
$$
by extracting $e^{-mq(t-1/q)}$ from $f(t)$ and using $I(1+2d)\ge d^2$.

For $u_0\le u\le3/4$ the contribution in (4) up to but excluding $P(u_0)$ is at most that at $u_0$ by monotonicity of $Z$. On $P(u_0)\le x<P(u)$,
$$
 B(x)-xZ(u)=-D(s_x)+x(Z(s_x)-Z(u))\le -D(u_0)
$$
since $u_0\le s_x\le u$ and $D$ increases on $[0,1]$. By the envelope and (4),
$$
 R(1/Z(u))\le R(t_0)+(2m^4+m^2)e^{-mD(u_0)}<2/m.
$$
Finally $t_*=1/Z(3/4)=(1+\sqrt2)/3<.81$, and for $0<t\le t_*$ monotonicity gives $R(t)\le G(1/t_*)=t_*^m+R(t_*)$. These estimates contradict $\sup R=1$, proving (1).

## Application and replay

The separate [finite slit theorem](slit.md) uses only the envelope part of (1). Its effective packet step uses [a finite spherical-code estimate](radial.md). The scalar checks use Arb via python-flint. From the project root run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for proof in a04/check a12/check a14/slit_check a15/check
do
  taskset -c 11 venv/bin/python "sprint/$proof.py" || exit 1
done
```

[Replay output](replay.log) records the margins at the indicated thresholds. The analytic proofs establish the uniform bounds, including monotonicity beyond those thresholds. These numerical checks do not constitute a formal verification.
