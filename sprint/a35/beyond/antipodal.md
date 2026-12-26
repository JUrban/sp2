# Antipodal doubling and mixtures below the turning degree

There is a range of **arbitrary positive harmonic mixtures** for
which the actual threshold is sufficient. Componentwise estimates
of the supremum can be much larger, especially for even degrees.

Take $s\ge .13$, $M=(n-1)/2$ and let $W=\sum b_k W_k$ with
$b_k\ge0$, $\sum b_k=1$, and $W_k$ the normalized degree $k$
zonal harmonic on $S^{n-1}$. Suppose
$$
 b_k>0\quad\Longrightarrow\quad
 \boxed{\quad k(k+n-2)\le M^2 s^2/(1-s^2).\quad} \tag{1}
$$
This is precisely the condition that $s$ belongs to the principal
interval $[\sigma_k,1]$ in the [harmonic proof](harmonic.md).
For the quotient of [the spectral proof](spectral.md) use any
$c\ge W(s)$ with $\overline W>c$. In particular the actual
supremum on $[-1,s]$ is allowed when admissible.
Then both estimates of [the polynomial loss theorem](uniform.md)
hold, including the Airy term in the row-restricted case.
We allow both even and odd degrees. For $s<.13$ the trivial
$(.87/2)^{n/2}$ bound suffices.

## A doubled kernel

For a block kernel $K$ on the sphere as in [the universal proof](universal.md)
define
$$
 \widetilde K(x,y)=\tfrac12
    (K(\epsilon x,\eta y))_{\epsilon,\eta=\pm1}.
$$
It is positive semidefinite by simultaneous sampling on antipodal
pairs. The integrated squared norm $N$ is unchanged by substitution.
The price satisfies $\widetilde P\le P$ by the block Cauchy–Schwarz
bound in that proof. The angular probability measure for
$\widetilde K$ is the even part of the one for $K$.
For any scalar $D$ it therefore has expectation
$\mathbb E[(D(|t|)+D(-|t|))/2]$, where $\mathbb E$ uses $K$.

In the row-restricted case choose a rotation $R$ with $Ro=-o$,
so $R$ normalizes the stabilizer. The new embedding into the same
ambient module uses the two blocks $(\Phi,\rho_V(R)\Phi)/\sqrt2$,
choosing the frame at $-x$ to be $g_x R$ in the second block
whenever the first uses $g_x$. The second fiber action is
conjugated on its argument by $R$, hence it has the same row bound.
For example choose $R$ as a half-turn on a plane containing $o$.
On $o^\perp$ it is a reflection. The real tensor representations
with the zero tails used here extend to the orthogonal group,
so this reflection preserves their equivalence classes.
Equivalently the stabilizer weights in the last position that
could change sign are zero. Arbitrary frame choices only conjugate
fiber blocks by orthogonal transformations and do not affect
the squared norms.

## Transfer with only the endpoint constraint

We first show the uniform estimates separately for each $k\ge1$
satisfying (1), with $c=W_k(s)$ and $\overline W_k>c$.
We explain the changes to [the polynomial loss proof](uniform.md),
writing $W$ for this individual harmonic. Thus $s_0=s$ throughout.
In the reduction $c=W(s)\ge g^M>0$ by (5) of the harmonic proof.
The even-degree exclusion there is dropped.
For $x$ bounded below, (7) of that proof holds for both parities
with this new $c$. Indeed the first part follows from $c\ge g^M$.
For the second, the bound (8) on the oscillatory interval still holds
and the needed (9) is automatic since $W(s)\ge W(\sigma)$.
All remaining uses of parity in these estimates concern $|W|$ only.
The same moment argument follows.
For $x\to0$, $Mx^2/\log M\to\infty$, the proof with explicit errors
in [the polynomial loss theorem](uniform.md) is unchanged because
it only uses $|W(t)|\le W(s-.005d)$ on $|t|\le s-.005d$,
positivity at $s$ and the estimates on the principal interval.

It remains to consider $x\to0$, $Mx^2=O(\log M)$.
Take $\rho,D_*,j,C_0$ as in (3) and (4) of that theorem.
Set $\epsilon=d/(10n)$, $s'=s-\epsilon$.
For $0\le u\le1$ let
$$
 F(u)=\left(\frac{1+u}{1+s}\right)^{2l},\qquad
 G(u)=\left(\frac{1-u}{1+s}\right)^{2l}.
$$
Choose the least nonnegative integer $l$ with
$$
 F(\sigma)\le1/2,\qquad
 \left(\frac{1-s/2}{1+s/2}\right)^{2l}\le\epsilon/2,\qquad
 F(s/2)\le1/12 .
$$
We still have $((1+s)/2)^{2l}\ge n^{-O(1)}$ since
$s-\sigma\gg d$ and $l=O(1/d+\log(n/d))$.
Using (3) and (4) there for $u\ge\sigma$ and
$|W(u)|\le W(s)/2$ for smaller $u$, we have
$$
 |W(u)|-W(s)\le C_0(u-s)u^{2j}F(u) .
 \tag{2}
$$
For $u\ge s/2$ we have $\epsilon F(u)\ge(u+s')G(u)$, so
the right side of (2) is at most
$C_0 u^{2j}((u-s')F(u)+(-u-s')G(u))$.
For $u<s/2$, $G(u)\le F(u)\le1/12$, so the absolute value
of the two negative coefficients together is at most
$2s'/12\le (s-u)/2$.
Use (4) in the principal range and
$C_0(s-u)u^{2j}\le W(s)$ elsewhere. This proves for all $t$
with $u=|t|$
$$
 W(t)-W(s)
 \le C_0 u^{2j}\left((u-s')F(u)+(-u-s')G(u)\right).
$$

Integrate and use the even angular measure of $\widetilde K$.
The right side equals
$2C_0((1+s)/2)^{-2l}$ times the expectation of
$(t-s')h_1(t)^2$ for the doubled kernel, where
$h_1(t)=t^j((1+t)/2)^l$. Thus as in the final transfer of
[the polynomial loss proof](uniform.md),
$$
 \mathcal B_W(K,s,W(s))\ge n^{-O(1)}
                  \mathcal B(\widetilde K_{h_1},s').
$$
This proves the individual estimates with an absolute polynomial
loss and no parity restriction.

## Mixtures

The individual estimates bound
$(\overline W_k-W_k(s))/(1-W_k(s))$ from above uniformly.
The same estimates are automatic for components with nonpositive
numerator. Taking a weighted average with weights
$b_k(1-W_k(s))$ proves the claimed inequalities for the mixture at
$c=W(s)$. A constant component cancels. Increasing $c$ decreases
$(\overline W-c)/(1-c)$, proving the assertion in full.
