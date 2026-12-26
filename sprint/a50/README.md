# A fixed tilted rectangle gives a uniform packing bound

[The sharper threshold proof](threshold.md) covers every integer $n\ge27936$.
The argument below uses an explicit sine vector and only python-flint.

For **every integer $n\ge30000$** the unrestricted sphere packing density satisfies
$$
 \Delta_n < e^{-.55-.00188(n-30000)}2^{-3n/5}.
$$
The certificate uses 2201 vertices, independent of dimension. It translates a
single tilted graph vector by rounded multiples of $n-5$. The angular and
dimension terms have almost cancelling first derivatives under these
translations. Keeping their linear dependence on rounding errors until the
last step costs less than .038 in the log bound.

## Input and witness

Use [the two-row graph](../lead/paths/README.md) with
[the arbitrary-vector radial improvement](../a34/blocks.md). Write
$J$ for the symmetric transition matrix. For any nonnegative nonzero vector
$v$ supported on $i\ge k\ge j\ge0$, with $k$ fixed and $3(i+j+1)\le n-4$
throughout, put
$$
 N=\sum v^2,\quad \lambda=v^TJv/N,\quad
 P=\frac{(\sum v\sqrt{D_{ij}/d})^2}{N}.
$$
Here $D_{ij}$ and $d$ are the vertex and stabilizer dimensions. The cited
theorem gives for $n\ge1000$
$$
 \log\Delta_n\le 1+\log((n+2)/3.76)+\log P+
 \frac n2\log((1-\lambda)/2),
 \tag{1}
$$
using $\frac n2\log(1+2/n)\le1$.

Let $m=n-5$, $n_0=30000$, $m_0=n_0-5$, and
$y=(a,c,b)=(.1875,.00155,.0208)$. For integer offsets $(x,z)$ set
$$
 (i,j,k)=\operatorname{round}(my-(3/2,1/2,1))+(x,z,0)
 =my-(3/2,1/2,1)+(x,z,0)+\theta
$$
with $|\theta_l|\le1/2$. Define $t=\pi(41+x+7z/2)/82$.
Take
$$
 v_{xz}=(\sin t-.35\sin(2t))\cos(\pi z/28)
 \quad (|z|<14,\ 0<t<\pi)
$$
and zero otherwise. The tilt approximates the ratio of the two dimension
growth rates. The second harmonic concentrates weight closer to the
high-degree boundary. All support conditions are checked directly by
intervals on $1/m\in[0,1/m_0]$.

## Midpoint estimate for the graph

Define $A(x)=x(1+x)$, $H(x)=(1+x)\log(1+x)-x\log x$ and
$$
 F(y)=\frac{\sqrt{A(a)}\,(a-b)(1+a+b)}{(1+2a)(a-c)(1+a+c)},\qquad
 G(y)=\frac{\sqrt{A(c)}\,(b-c)(1+b+c)}{(1+2c)(a-c)(1+a+c)}.
$$
On any retained edge let $u=(x+1/2,z,0)$ for the $i$ increment and
$u=(x,z+1/2,0)$ for the $j$ increment, using the lower vertex offsets.
Write $V=F,G$ respectively. The exact symmetric edge is at least
$$
 V\big(y+(u+\theta)/m\big).
 \tag{2}
$$
Indeed, in [the exact transitions](../lead/paths/verify.py) take the
geometric mean with the reverse edge. For the $i$ increment the numerator is
$(i-k+1)(i+k+n-2)\sqrt{(i+n-3)(i+2)}$. The three denominator
geometric means are bounded above by their arithmetic means
$2i+n-1,i-j+3/2,i+j+n-5/2$. Dividing all linear factors by $m$
gives $F$ at the stated midpoint. For the $j$ increment the numerator is
$(k-j)(j+k+n-3)\sqrt{(j+n-4)(j+1)}$ and the three means are
$2j+n-3,i-j+1/2,i+j+n-5/2$, giving $G$.

Put $g=\nabla\log V(y)$, $w=2v_{xz}v_{\rm next}V(y)/N$ on each
edge. For every numerator factor $L^p$ of $V$ with $L$ affine and
$p\in\{1/2,1\}$, let $r_L=\nabla L\cdot(u+\theta)/L(y)$.
Choose $E_e$ to bound
$$
 \frac12\sum_{L^p} p\,
 \frac{r_L^2}{\min(1,1+r_L/m_0)}
$$
from above for all allowed $\theta$. All factors are positive.
For $s>-1$ the inequality
$\log(1+s)\ge s-s^2/(2\min(1,1+s))$ follows by integrating
$1/(1+s)$. Apply this to numerator factors and $\log(1+s)\le s$
to denominator factors. Then $e^r\ge1+r$ in (2) gives
$$
 \lambda\ge \lambda_0+(q+B\cdot\theta)/m-E/m^2,
 \quad
 (\lambda_0,q,B,E)=\sum_e w(1,g\cdot u,g,E_e).
 \tag{3}
$$
Each edge is included once. The tangent line at $\lambda_0$ bounds the
last term of (1) by
$$
 \frac n2\log((1-\lambda_0)/2)-
 \frac{1+5/m}{2(1-\lambda_0)}(q+B\cdot\theta-E/m).
 \tag{4}
$$

## Dimension estimate

Write $I=i/m$, $Z=j/m$, $K=k/m$. For each vertex choose $W_{xz}$ to
bound from above
$$
 (1+2I)(1+I)^2(1+2Z)\frac{(1+I)(1+Z)}{1+K}
 \sqrt{\frac{A(K)}{2\pi A(I)A(Z)}}\,
 \exp((1+1/K)/(12m_0)).
$$
The dimension formulas of the graph yield
$$
 \frac{D_{ij}}d\le
 \frac{W_{xz}}{\sqrt m}
 \exp\big(m(H(I)+H(Z)-H(K))\big).
$$
Indeed, the two-row dimension correction is at most one. For the first
harmonic bound $\binom{m+i+2}i\le(1+I)^2\binom{m+i}i$.
The second harmonic uses $\binom{m+j}j$, and $d\ge\binom{m+k}k$.
By the Robbins bounds the Stirling remainder for $\log(l!)$ is between
$1/(12l+1)$ and $1/(12l)$. It decreases on integers, so the binomial with index $mX$ is at most
$(1+X)e^{mH(X)}/\sqrt{2\pi m A(X)}$ and at least this quantity times
$\exp(-(1+1/X)/(12m))$.

Let $U=H(a)+H(c)-H(b)$, $h=\nabla U$, $d_0=(3/2,1/2,1)$, and
$K_*=b-3/(2m_0)$. Concavity of $H$ and $-H''(X)=1/A(X)$ imply
$$
 \log P\le nU-\tfrac12\log m+C+h\cdot\theta,
 \quad C=-5U-h\cdot d_0+\frac{9}{8m_0K_*}
 +\log\frac{(\sum v_{xz}\sqrt{W_{xz}}e^{(xh_1+zh_2)/2})^2}N.
$$
Here the positive curvature from $-H(K)$ uses $|k-mb|\le3/2$.

## Verification

Let $T=[0,1/m_0]$ and $L=2(1-\lambda_0)$. Combining (1) and (4),
$$
 \log\Delta_n+.6n\log2\le
 n S+C+R+Q+1+\log((n+2)/3.76)-\tfrac12\log(n-5),
$$
where
$$
 S=U+.6\log2+\tfrac12\log((1-\lambda_0)/2),\quad
 R=\tfrac12\sum_l\max_{t\in T}|h_l-(1+5t)B_l/L|,\quad
 Q=-\min_{t\in T}(1+5t)(q-E/m_0)/L .
$$
[check.py](check.py) uses python-flint Arb with 128 bits to compute
upper bounds for all errors. It gives $S<-.0019172$, $C<67.540$,
$R<.038$, $Q<-15.439$ and the right side at $n_0$ below $-.551$.
The derivative is at most $S+1/(n_0+2)<-.00188$. This proves the
claim simultaneously for the entire range. Reproduce from the root with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 15 venv/bin/python -B sprint/a50/check.py
~~~
