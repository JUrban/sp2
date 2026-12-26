# Radial gain for arbitrary trial vectors, including block certificates

This is a direct strengthening of the bound computed by
[blocks.py](../lead/paths/blocks.py). It requires no change to the trial
vector, interpolation or underlying numerical method.

**Theorem.** For a two-row graph assume $n\ge1000$ and
$\max_{(i,j)}(i+j+1)\le(n-4)/3$. For **any** nonzero $v\ge0$ write
$$
 \lambda=\frac{v^T Jv}{v^Tv},\quad
 P=\frac{(\sum_i\sqrt{D_i}v_i)^2}{d\,v^Tv},\quad
 s=\lambda-\frac{2(1-\lambda)}n .
$$
Then the occupied density of every packing satisfies
$$
 \boxed{\displaystyle
 \Delta_n\le\frac{1}{1.88}\,\frac{n+2}2 P
              \left(\frac{1-s}{2}\right)^{n/2}.}
$$
In particular a block with $3\max(i+j+1)\le n_{\min}-4$ can use this
formula with any certified upper bound for $P$ and lower bound for
$\lambda$. Omit the old inner-radius denominator.

## Uniform spectral bound

From (81), $p_{i,-}\le(i+1)/(2i+n-2)$ because
$(i-k)(i+k+n-3)\le(i-j)(i+j+n-3)$.
Also $p_{j,-}\le j/(2j+n-4)$ by $k\le i$. Hence the sum of the two
decreasing probabilities is at most $(i+j+1)/(n-4)\le1/3$.
Applying $T$ to the positive vector $2^{-(i+j)/2}$ gives ratios at most
$\sqrt{2}/3+2/(3\sqrt{2})=2\sqrt{2}/3<0.95$. This remains true
after omission of edges. Similarity to $J$ yields $\lambda<0.95$
for every vector.

## Variational step

Normalize $\sum_i\sqrt{D_i}v_i=1$ and maximize
$(v^Tv)(1-\lambda)^{-n/2}$ over the resulting compact simplex.
The desired bound decreases when the objective increases, so it suffices
to prove the theorem at a maximizer. In what follows $v,\lambda,P,s$
denote that maximizer and its parameters. Differentiating the logarithm
on the support gives
$$
 \frac{2v_i}{v^Tv}+\frac{n((J-\lambda I)v)_i}{(1-\lambda)v^Tv}
 =2\sqrt{D_i}.
$$
The multiplier is 2 by pairing with $v$. Thus $(J-sI)v\ge0$ on the
support and automatically off it. Put $b=1-s$ and
$\delta=\lambda-s=2b/(n+2)$.

## Two contributions to the constant coefficient

Using the kernels of [the finite proof](README.md), take
$K=\sum_i\sqrt{D_i}v_i K_i$, $G=\|K\|_{HS}^2$ and $H=(t-s)G$.
Writing $g=d^2v^Tv$, one has
$$
 G\succeq g\mathbf1\mathbf1^T,\qquad
 H\succeq g\delta\mathbf1\mathbf1^T,\qquad G(x,x)=gP .
$$
For the first inequality apply the trace estimate to the diagonal
blocks of the squared Gram norm. The second follows by the same trace
estimate for the mixed product, using $(J-sI)v\ge0$ and
$v^T(J-sI)v=\delta v^Tv$. Both hold for arbitrary real weights because
the sums of Gram terms are squared norms.

Apply the geometry of [the radial proof](radial.md) with $s$ in place
of its parameter $\lambda$. Thus $R=\sqrt{2/b}$, $u=r/R$,
$\sqrt{\max(s,0)}<u<1$ and $q^2=b(1-u^2)/u^2$. The same cosine
comparison holds for $s\le0$ because the squared difference in that proof
is automatically at least $s(r-r')^2$.
The kernel $F=H+q(r)q(r')G$ has nonpositive off-diagonal entries and
dominates $g(\delta\mathbf1\mathbf1^T+q q^T)$. By projecting these
two components onto the unit vector $(1,1)/\sqrt{2}$, it dominates
$g\,h h^T$ for $h=(\sqrt\delta+q)/\sqrt2$. Use weights
$h/(b+q^2)$ as before. This gives
$$
 \sum_{\rm centers\ in\ annulus}
 \frac{h^2}{b+q^2}\le P,\qquad
 \frac{h^2}{b+q^2}
 =\frac12\left(\sqrt{\frac{2}{n+2}}u+\sqrt{1-u^2}\right)^2=:w(u).
$$
Averaging now gives $\Delta_n\le P R^{-n}/I$, where
$I=n\int_{\sqrt{\max(s,0)}}^1 w(u)u^{n-1}\,du$.

## Uniform numerical factor

Since $0\le w\le 1$, extending to zero costs at most $0.95^{n/2}$.
The two squared terms integrate exactly, and the cross term integrates
by the beta integral. For $x=(n+1)/2$ use
$\Gamma(x+3/2)\le\sqrt{\Gamma(x+1)\Gamma(x+2)}
=x\sqrt{x+1}\,\Gamma(x)$ by Cauchy–Schwarz. This gives
$$
 \begin{aligned}
 \frac{n+2}2 I
 &\ge \frac{n+1}{n+2}
 +\frac{n+2}2\sqrt{\frac{2}{n+2}}\frac n2
 \frac{\Gamma((n+1)/2)\Gamma(3/2)}{\Gamma((n+4)/2)}
 -\frac{n+2}2 (0.95)^{n/2}\\
 &\ge \frac{n+1}{n+2}
 +\frac{\sqrt\pi}2\frac{n}{n+1}\sqrt{\frac{n+2}{n+3}}
 -\frac{n+2}2(0.95)^{n/2}>1.88 .
 \end{aligned}
$$
For the last inequality the positive terms increase in $n$ and the
subtracted term decreases for $n\ge1000$. At 1000 the first two terms
exceed $0.999$ and $0.884$ respectively, and the last term is below
$10^{-6}$. This proves the theorem.
