# A two-direction shift of the packet overlap

This improves the unit-circle threshold to $D=3.96$ for $q\ge .6366$. It uses the spherical-code bound and short/long split of [Astra 13](../a13/packets.md), with a different estimate on the long part. The other packet definitions and identities are those in [the lead proof](../lead/exponent/arc.md). The numerical inequalities below are certified by [check.py](check.py), using Arb through python-flint.

**Lemma.** For all sufficiently large $n=2m$, if $q=\pi r^2/m\ge .6366$, $a,b>0$, $a^2+b^2=1$ and $D=b/a\ge3.96$, then any nonempty finite $r$-separated family of $N$ points satisfies
$$
 [2(1-b)]^{m/2}|S(a+ib)|\le 3MN .
$$
Thus the top edge of the interpolation strip can start at $x_0=4.023$, since $x_0-1/(4x_0)>3.96$.

## Radial estimates

Write $|v|_*^2=\pi\|v\|^2/m$ and $K_c(v)=e^{-mc|v|_*^2}$. For any center $p$ and each fixed $L>0$, the number of $j$ with $|X_j-p|_*^2\le L$ is bounded above by $e^{m(B(L)+o(1))}$, where
$$
 B(L)=2[(1+u)\log(1+u)-u\log u],\qquad
 u=\frac12\left(\frac1{\sqrt{1-c^2}}-1\right),\qquad
 c=\max(0,1-.3183/L).
$$
Use $0\log0=0$. Indeed the hemisphere lift and Kabatyanskii–Levenshtein estimate in [Astra 13](../a13/packets.md) apply with the new separation parameter.

Put $\kappa=1.118$. Uniformly in $p$ for all sufficiently large $n$,
$$
 \sum_{|X_j-p|_*^2\le .67} K_{.92}(X_j-p)\le 2,\qquad
 \sum_{|X_j-p|_*^2\ge .085} K_\kappa(X_j-p)\le M e^{-.0936m}.
 \tag{1}
$$
There is at most one center of squared energy $\le .15$ by the separation. On the mesh of size $.0001$ in $[.15,.67]$ each interval $[l,L]$ satisfies $B(L)<.91l$ by the directed check. Hence all terms in this range sum to $o(1)$. Likewise $B(L)<\kappa l-.0938$ on the mesh of the same size in $[.085,4]$. The $o(1)$ in the spherical-code estimate is uniform over these finitely many endpoints. For the remaining tail apply the scaled shifted bound in [weighted.md](weighted.md) at $.75$, giving
$$
 e^{-4m(\kappa-.75)}M(1+(2/.75)^m)\le 2M e^{-.0938m}.
$$
This proves (1).

## Four choices of a corner

For $D\ge2+\sqrt5$ use the lead proof. Otherwise let
$$
 t=1/D,\qquad \ell=1/(D+\sqrt{1+D^2}),\qquad C=(D-t)/4,
$$
$$
 P=X_i-X_j,\quad Q=X_k-X_l,\quad V=X_i-X_k,\quad W=X_j-X_l,\quad G=P-Q=V-W .
$$
The summand for $\|H\|^2$ after taking absolute values, including the two packet coefficients and removing $D^{-m}$, is
$$
 e^{-mE},\qquad E=C|G|_*^2+\tfrac t2(|P|_*^2+|Q|_*^2)+\tfrac\ell2(|V|_*^2+|W|_*^2).
$$
For $|G|_*^2\le.67$ the first estimate in (1) and $C>.92$ give the short-part bound $8M^2 N\ell^{-m}$ after restoring $D^{-m}$. Explicitly replace $K_{t/2}(P)K_{t/2}(Q)$ by the average of $K_t(P),K_t(Q)$, use symmetry, and for fixed $i,j$ apply Schur's test in $k,l$ with row and column sums at most two. Sum the remaining $K_t(P)r_i r_j$ as in the lead proof, where $r_i^2=\sum_k K_\ell(X_i-X_k)$.

For the long part define
$$
 \alpha=.117,\quad\beta=.058,\quad t'=t-\kappa\alpha^2,\quad \ell'=\ell-\kappa\beta^2,
 \quad C_0=\kappa(1-\alpha-\beta+\alpha\beta/2).
$$
Both primed parameters are positive and $C\ge C_0$. Independently choose $A$ from $P,-Q$ and $B$ from $V,-W$, each with equal probabilities. Both have mean $G/2$. Consequently
$$
 E=(C-C_0)|G|_*^2+\mathbb E\left[t'|A|_*^2+\ell'|B|_*^2
                      +\kappa |G-\alpha A-\beta B|_*^2\right].
$$
Apply the arithmetic–geometric mean inequality to the four exponentials. The sums for the four choices agree by the two flips of the array $\left(\begin{smallmatrix} i&j\\ k&l\end{smallmatrix}\right)$. It suffices to bound the sum for $A=P$, $B=V$. Write
$$
 U=t'|P|_*^2+\ell'|V|_*^2,\qquad R=G-\alpha P-\beta V .
$$
Here $R$ varies by translation of $X_l$ when $i,j,k$ are fixed. The long-part contribution to $\|H\|^2$ is at most
$$
 D^{-m}e^{-.67m(C-C_0)}
 \sum_{i,j,k,l:\ |G|_*^2>.67} e^{-mU}K_\kappa(R). \tag{2}
$$

## Bounding the remaining sum

For $|R|_*^2\ge.085$ the row sum in $l$ costs $M e^{-.0936m}$ by (1). For arbitrary $0<c,d\le1$,
$$
 \sum_{ijk}K_c(P)K_d(V)\le4M^2 N(cd)^{-m}.
$$
This follows by Cauchy–Schwarz on the two row-sum vectors, since the nonnegative symmetric matrices have operator norms at most $M(1+c^{-m})$ and $M(1+d^{-m})$ by the real bound. Apply it at $c=t',d=\ell'$.

For $|R|_*^2<.085$ there is at most one $l$. By Cauchy–Schwarz,
$$
 U\ge\frac{(\sqrt{.67}-\sqrt{.085})^2}{\alpha^2/t'+\beta^2/\ell'}
 >\frac{(\sqrt{.67}-\sqrt{.085})^2}{.092}>3.
$$
Thus $e^{-mU}\le e^{-.9m}e^{-.7mU}$. Apply the row-vector estimate at $.7t',.7\ell'$. Since $.9+2\log(.7)>.18$ this part saves more than the other. Together (2) is bounded by
$$
 8 M^3 N\ell^{-m}\exp\!\left(m\left[\log\frac{t\ell}{t'\ell'}-.0936-.67(C-C_0)\right]\right).
$$
The bracket is negative. At $D=3.96$ its logarithm term is below $.0933$ and $C>C_0$. For $3.96\le D\le4.237$ the derivative of the logarithm term is below $.03$ by direct differentiation, while $.67 C'\ge.67/4$. The same endpoint $4.237$ bounds $\alpha^2/t'+\beta^2/\ell'$ by monotonicity.

This proves $\|H\|^2\le16 M^3 N\ell^{-m}$. The bound for $F$ and the overlap in the lead proof now give the lemma because $32^{1/4}<3$.

## Weighted version

For the two-class argument of [weighted.md](weighted.md), the $H$ indices range over one class $I$. If $u_i\in(h,2h]$ on $I$, the four weight factors cost at most $16h^4$ after absolute values. Since $|I|h^4\le\|u_I\|_4^4$, the same argument works with an absolute constant in place of $2\sqrt2$ there. Thus all weighted results remain valid with the lower threshold and an enlarged polynomial prefactor.

## Variable widths and the operator norm

The [Astra 13 operator argument](../a13/packets.md#operator-norm-without-partitioning-the-weights) also works directly. Let $A_z=(K_z(X_i-X_j))_{ij}$ and $\rho=|z|$. For $1\le\rho\le D$, $a\le1$, $D=b/a\ge3.96$, the following sharper statement holds:
$$
 [2(\rho-b)]^{m/2}\|A_z\|_{2\to2}\le3M. \tag{3}
$$
In the weighted $H$ norm the fourfold product becomes $|u_i u_j u_k u_l|$. Include this product inside the geometric mean in the four-corner argument by assigning $|u_j|^2|u_k|^2$ to the term for $A=P$, $B=V$ and assigning the corresponding flipped weights to the other three terms. The product of these four weights is indeed $|u_i u_j u_k u_l|^4$. Thus the $l$ sum still has no weights. The row-vector argument now pairs the two matrices applied to the vector $(|u_j|^2)_j$, replacing $N$ by $\|u\|_4^4$.

Apply the unit-circle identity on $\sqrt\rho X_i$ at $z/\rho$ as in [Astra 13](../a13/packets.md#variable-widths-beyond-the-unit-circle), writing $\ell=(\rho-b)/a$. In all the estimates for the overlap replace $C,t,\ell$ by $\rho C,\rho t,\rho\ell$ with $C,t$ as in the lemma. The first increases, and the latter two are still at most 1 since $\rho\le D$, $\rho\ell=a\rho/(\rho+b)\le1$. Their primed values increase, so the displacement denominator and logarithmic cost only decrease. All other estimates are unchanged. This gives
$$
 \|H\|^2\le16M^3(\rho^2\ell)^{-m}\|u\|_4^4
$$
for $D<2+\sqrt5$, and the lead comparison gives the same for larger $D$. Now use $v=A_z u$, the weighted $F$ estimate $\|F\|^2\le2M\ell^{-m}\|v\|_4^4$ and the identity $\langle H,F\rangle=(2a/\rho)^m\|v\|_4^4$. As in Astra 13 this gives (3) first for $4\to4$, then for $2\to2$ by symmetry.

For the curved interpolation boundary, (3) also holds when $D<3.96$, $a\le1$, $1\le\rho\le D$ and $\rho(D-1/D)/4\ge .9268$. Indeed $\rho t$ and $\rho\ell$ are at least their unit-circle values at $D=3.96$, so the primed parameters are still favorable and the logarithmic cost is below $.0933$. The scaled $C$ exceeds $C_0$; no monotonicity in $D$ is needed for the final estimate in this case.
