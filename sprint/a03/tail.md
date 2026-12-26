# Uniform quarter-factor comparison

For every $n\ge4096$ and every integer $0.060 n\le k\le0.06125 n$, let $s_0$ be the largest zero of the endpoint kernel $K_k$. Then
$$
 \boxed{\displaystyle \Delta_n <\frac14 K_k(1)\left(\frac{1-s_0}2\right)^{n/2}.}
$$
This compares a weighted interior angle to the ordinary **endpoint** for the same degree. It does not assert this factor relative to the optimal interior angle. The [finite table](README.md) has the same factor for $1054\le n\le4096$ with the earlier table's degrees.

Use the [interior family and radial certificate](README.md) with $b=0$, $u=1$, and denote its largest root by $s$. Take $D=3.98955$ for $4096\le n<4600$ and $D=3.9904$ for $n\ge4600$. All scalar checks below are in [tail.py](tail.py), run by **python sprint/a03/tail.py**. See [output](tail.log).

## The roots and their moments

Write $d=n+2k-2$, $p=k/d$, $\sigma=2\sqrt{p(1-p)}$. In this note $p$ denotes a number. The degree assumptions give
$$
 \frac{.06}{1.12}\le p\le\frac{.06125}{1+.1225-2/4096}<.055,\qquad
 .45<\sigma<.455.
$$
The Jacobi matrix has diagonal entries $-w_j$ and positive off-diagonals $\sqrt{z_j}=f(j/(n-2))$ for
$$
 f(x)=\sqrt{x(1+x)}/(1+2x).
$$
The last diagonal is decreased by $p$. Since $f$ is increasing, row sums give $s\le s_0<2f(k/(n-2))=\sigma$.

Use a Rayleigh test supported on the final $\ell=\lfloor z n^{1/3}\rfloor$ rows, $z=1.38$, with components $v_i=\sqrt{2/(\ell+1)}\sin(i\theta)$, $\theta=\pi/(\ell+1)$, $1\le i\le\ell$. This has norm one and $\sum v_i v_{i+1}=\cos\theta$ from the sine addition formula, summing over the $\ell-1$ internal edges. On those edges $j=k-\ell+i$ and $j/(n-2)\ge.06-z n^{-2/3}$, where
$$
 f'(x)=\frac{1}{2(1+2x)^2\sqrt{x(1+x)}}<1.73.
$$
The symmetry of $v_iv_{i+1}$ gives the weighted mean of $k-j$ equal to $\ell/2$. Consequently
$$
 s\ge\left(\sigma-\frac{1.73\ell}{n-2}\right)\cos\theta
        -\frac1n-\frac{2p\pi^2}{(\ell+1)^3}.
$$
Here $w_j\le1/n$ and the final shift costs $p v_\ell^2$. Thus
$$
 0\le \sigma-s\le q(n)=
 \frac{1.73z n/(n-2)+.455\pi^2/(2z^2)}{n^{2/3}}
 +\frac{1+.11\pi^2/z^3}{n}<.015.
$$
In particular $.435<s<.455$.

In the notation of the local shape formulas, $e=pd/Y$, and $Y\ge dp(1-p+s)$ so $0<e\le1/1.38$. This implies $L\le4$ and $L(1-s)\le (1+3\cdot.455)/(1+.455)+.565/1.38<2.04$. With $\lambda=k(k+n-1)$, $A=1-s^2$, $B=1+ns$, the inverse second moment satisfies
$$
 V=\frac{4(\lambda-n)A-B^2-8sB}{12A^2}
   +\frac{e(B-4s-2X)}{6A}+\frac{e^2}4
 \le \frac{d^2(\sigma^2-s^2)}{12A^2}.
$$
Indeed $X\ge(d-k)s\ge ns$, so the sum of the last two terms is negative. Use $\lambda-n\le k(d-k)$ and $B\ge(n-2)s$. Also $W\le V^{3/2}$ by positivity of the inverse gaps.

## Uniform radial test

Let $n_*$ be the smallest dimension for the chosen $D$, either 4096 or 4600, and let $q_*=q(n_*)$. Set
$$
 v_*=\frac{1.123^2\cdot.91\,q_*}{12(1-.455^2)^2},\qquad
 c_*=(.55+q_*)\frac{n_*}{n_*-1}.
$$
The preceding bounds imply $V\le n^2 v_*$, $nc\le c_*$ and
$$
 Hc^2\le(v_*+1/n_*)c_*^2<.00078,\qquad Wc^3\le v_*^{3/2}c_*^3.
$$
Here $H=V+(n-3)(1+s^2)/(2A^2)\le V+n$. The positive-side coefficient in (2) admits $P\ge.91 H$, since $J\ge H(1-2D\sqrt{Hc^2}/3)>0$ and
$$
 \frac{P}{H}\ge 1-\frac{2D}3\sqrt{Hc^2}
  -\tfrac12\exp\!\left(\frac{2.04D}{n_*-1}\right)
    \max\left(\frac{32}{n_*-3},D^2 Hc^2\right).
$$
Use $H\ge(n-3)/2$. The geometric checks follow from $1-s>.545$, $s>.435$, $1-s<.565$ and $\cosh h-1\le h^2\cosh h/2$ with $h=T/(n-1)$.

Use $P=.91H$ in the affine tangent version of the radial majorant. In all positive error terms bound $C,Q,Lc,S$ from above by substituting $n_*$ for $n$, $.545$ for $1-s$ in $Q$ and $2.04$ for $L(1-s)$. For $S$ this uses
$$
 0<S=\frac{L(1-s)-e^{-D/(n-1)}/2}{n-1}
 \le\frac{2.04-e^{-D/(n_*-1)}/2}{n_*-1}.
$$
In the negative affine correction, bound $(1-D/(2N))^3$ from below by its value at $n_*$ when the integrated tangent is positive ($v=D$), and from above by one when negative ($v=0$). The integrated multiplier of $Hc^2$ after combining the cubic and the correction is checked to be positive. Now replace $Hc^2$ and $Wc^3$ by the bounds above. For both choices of $D$ the result at zero is below $-3.87$, and the result at $D$ is below $-.00075$. Thus the entire sign certificate holds uniformly.

## Comparing the angles

Vary the final shift $a$ from $0$ to $p$, with largest root $t=t(a)$. Implicit differentiation gives $-t'(a)=(1-t^2)/Y$ using the earlier $Y$ with $s$ replaced by $t$. Explicitly,
$$
 Y=d[p(1-p)+ta+a^2]+p(1-p)+(1-2p)a-a^2.
$$
The terms outside the brackets sum to a positive number since $0\le a\le p<.055$. The function $(1+t)/(p(1-p)+ta+a^2)$ is increasing in $t$ since $p(1-p)-a(1-a)\ge0$. Bound $t$ by $\sigma$ and integrate to find
$$
 \frac n2\log\frac{1-s}{1-s_0}
 \le\frac{n(1+\sigma)}{2d}\int_0^p\frac{da}{(\sqrt{p(1-p)}+a)^2}
 =\frac{n}{2d}(1+r),\qquad r=\sqrt{\frac{p}{1-p}}.
$$
The angular multiplier is $(K_k(1)+K_{k-1}(1))/2$, where $K_{k-1}(1)/K_k(1)=r^2(d-1)/(d+1)$. The weighted ratio to the endpoint is therefore at most
$$
 (1+r^2)\exp\left[\frac{4096}{4094}\frac{(1+r)(1-r^2)}{2(1+r^2)}
                       -\frac{Dn}{2(n-1)}\right].
$$
Here $n/d=(n/(n-2))(1-2p)$. The displayed expression is increasing in $r$ for $0\le r\le1/4$. Indeed its log derivative multiplied by $2(1+r^2)^2$ is
$$
 4r(1+r^2)+\frac{4096}{4094}(1-4r-4r^2-r^4),
$$
which is positive by $1-4r\ge0$ and $4r\ge(4096/4094)(4r^2+r^4)$ (strict for $r>0$). Substitute $r\le\sqrt{.06125/(1+.06125-2/4096)}$ and $Dn/(n-1)\ge3.98955\cdot4600/4599$ or $3.9904$ respectively. Both resulting ratios are below $.249986$, proving the theorem.
