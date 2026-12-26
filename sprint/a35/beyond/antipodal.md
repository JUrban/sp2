# Antipodal doubling and exact angular moments

For a positive semidefinite block kernel $K$ on the sphere use the
angular law $\mathbb E$, price $P$ and ordinary quotient $\mathcal B$
of [the spectral argument](spectral.md). Write
$$
 b_j=\mathbb E |t|^{2j},\qquad \alpha_j=\sqrt{b_{j+1}/b_j},\qquad
 t=x\cdot y .
$$
For each integer $j\ge0$, there is another positive semidefinite
kernel $K_j$ with **exact** angular mean and controlled price,
$$
 q_j=\alpha_j,\qquad
 P_j\le\frac{(1+1/\alpha_j)^2}{2}\frac{P}{b_j}. \tag{1}
$$
This avoids any loss from comparing the two signs of the inner
product, including at the scale of adjacent moments.
The operation also preserves the ambient row restriction in
[the latitude theorem](latitude.md).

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

## An exact tilt

Multiply $\widetilde K$ by the scalar kernel
$$
 h_j(t)=t^j\frac{1+t/\alpha_j}{1+1/\alpha_j}.
$$
The moments are positive because the angular law is absolutely
continuous with respect to the ordinary angular distribution.
The scalar kernel is positive semidefinite and preserves the row
restriction as in [the spectral proof](spectral.md). Before division
by $(1+1/\alpha_j)^2$ the new mass relative to $N$ is
$b_j+b_{j+1}/\alpha_j^2=2b_j$. The corresponding first moment
is $2b_{j+1}/\alpha_j=2\alpha_j b_j$.
This proves (1).

In particular, for a multiplier $W$ and $0<s<1$ suppose
$$
 W(t)-W(s)\le C_0 (|t|-s)|t|^{2j}\qquad(-1\le t\le1), \tag{2}
$$
with $C_0>0$ and $W(s)\le c<\mathbb E W(t)\le W(1)=1$.
Then Cauchy–Schwarz gives
$\mathbb E W-W(s)\le C_0 b_j(\alpha_j-s)$, so $\alpha_j>s$.
Using (1) and monotonicity of the quotient in $c$ yields
$$
 \boxed{\quad \mathcal B_W(K,s,c)\ge
 \frac{2(1-W(s))}{C_0(1+1/s)^2(1-s)}\,\mathcal B(K_j,s).\quad} \tag{3}
$$

## Positive mixtures below the turning degree

Apply the [uniform harmonic theorem](uniform.md) with $s\ge.13$,
$M=(n-1)/2$ and $W=\sum b'_k W_k$, where $b'_k\ge0$,
$\sum b'_k=1$, and $W_k$ is the normalized degree $k$ zonal harmonic.
Suppose
$$
 b'_k>0\quad\Longrightarrow\quad
 \boxed{\quad k(k+n-2)\le M^2 s^2/(1-s^2).\quad} \tag{4}
$$
This is precisely the condition that $s$ belongs to the principal
interval $[\sigma_k,1]$ in the [harmonic proof](harmonic.md).
For the quotient use any $c\ge W(s)$ with $\overline W>c$.
In particular the actual supremum on $[-1,s]$ is allowed when
admissible, even if the componentwise suprema are much larger.
Then both estimates of [the uniform theorem](uniform.md) hold.
This includes mixtures of even and odd degrees.

Indeed that theorem applies to each degree satisfying (4) at the
endpoint threshold $c_k=W_k(s)$, including the even degrees.
This bounds $(\overline W_k-W_k(s))/(1-W_k(s))$ from above uniformly,
and the same estimates are automatic for components with nonpositive
numerator. Taking a weighted average with weights
$b'_k(1-W_k(s))$ gives the result for the mixture at $c=W(s)$.
A constant component cancels. Increasing $c$ decreases
$(\overline W-c)/(1-c)$, proving the assertion in full.

## Extending the endpoint criterion past the turning point

For arbitrary degrees define
$$
 c_k^{\rm ref}=
 \begin{cases}
  W_k(s) & s\ge\sigma_k,\\
  e^{-M^{3/4}}W_k(\sigma_k) & s<\sigma_k.
 \end{cases}
$$
Use $c_0^{\rm ref}=1$. The same conclusions hold for every mixture
with $c\ge\sum b'_k c_k^{\rm ref}$ and $s\ge.13$.
Indeed in the second case of this definition the parameter $x$
in the [harmonic proof](harmonic.md) is bounded away from zero,
since $\sigma_k\ge.13$ and
$a(-\log\sigma_k)$ is bounded below.
The only use of parity beyond the reflection identity and the
only need for the full supremum there was to give (9).
Here take the stated reference value as the individual threshold.
Its $M$th root still gives $\gamma\ge g-o(1)$.
Replace $M^{-1/4}$ in the last paragraph proving (7) there by
$M^{-1/8}$. Now the factor $\exp(-c_1 M^{7/8})$ from (8) absorbs
$\exp(M^{3/4})$, and the tangent error remains $o(1)$.
Thus (7) and the moment argument give both uniform estimates
with this individual threshold, for either parity. Take the
weighted average as above.

In particular the actual threshold is sufficient if every degree
in the mixture satisfies
$$
 \sigma_k-s\le\frac75 (1-\sigma_k^2) M^{-2/3}. \tag{5}
$$
We need only check the case $\sigma_k>s$. Omit $k$ from the
subscripts. Use $\theta_*=\arccos\sigma$, $U,D,\nu$ as in
[the harmonic proof](harmonic.md), and put
$$
 y=\frac{M^{2/3}(\theta-\theta_*)}{\sin\theta_*},\qquad
 V(y)=U(\theta)/U(\theta_*).
$$
For $\theta=\arccos s$, condition (5) gives $0\le y\le7/5$
by integration of $\sin\theta$.
On this whole $y$ interval
$$
 V''=-L(y)V,\quad
 0\le L(y)=M^{-4/3}\sin^2\theta_* D(\theta)
       \le 2y+O(M^{-1/3}),\qquad
 V'(0)\ge-\tfrac12 M^{-2/3}.
$$
Indeed $D(\theta_*)=O(M/\sin^2\theta_*)$ and
$D'(\theta)\le2M^2/\sin^3\theta_*$.
For the derivative at zero use $w_M(\tau_*)\le2a$ from (5)
of the harmonic proof, so
$U'(\theta_*)/U(\theta_*)\ge-\sigma/(2\sin\theta_*)$.

Until any first zero, concavity gives $V(y)\le1+V'(0)y$.
In the integral formula
$$
 V(y)=1+V'(0)y-\int_0^y(y-z)L(z)V(z)\,dz
$$
substitution of this upper bound gives
$$
 V(y)\ge 1-y^3/3-O(M^{-1/3})
       +V'(0)y(1-y^3/6-O(M^{-1/3})).
$$
The coefficient multiplying $V'(0)$ is nonnegative. Thus
$V(y)\ge .05$ on the entire interval for large $M$, since
$1-(7/5)^3/3>.08$. No first zero can intervene.
Returning to $W$ yields
$$
 W(s)\ge .05(1+(7/5)M^{-2/3})^{-\nu} W(\sigma)
                    \ge c_k^{\rm ref}
$$
for large $M$. Therefore $c\ge W(s)$ for the mixture gives the
required reference inequality under (5).
