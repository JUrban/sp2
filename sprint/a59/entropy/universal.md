# Audit of the universal graph obstruction at b80c5cf

The two quantitative inequalities in [universal.md](../../a35/beyond/universal.md) follow from the [audited matrix inequality](sharp.md). They are uniform in finite matrix size, representation ranks, row counts and numbers of types. For (2) one may take
$$
 c=\frac{e^{-1/8-1/12}}{2\sqrt\pi}(1-e^{-1/\sqrt2}).
$$
The scope is the numerical upper-bound expression in (2), and also any larger expression obtained by reducing its angular quotient. An arbitrary positive kernel alone need not supply all the hypotheses of a spherical code theorem. The obstruction does not assert a packing lower bound.

A minor measurability convention matters. Interpret the kernel as bounded Borel measurable of fixed finite matrix size, or explicitly assume bounded Hilbert–Schmidt norms and measurability of the two-point norm and the diagonal norm. The product of the two factor sigma algebras suffices. If one used only the **completion** of the product measure, diagonal measurability would require an extra assumption. For example $K(x,y)=1+\mathbf1_{x=y\in E}$ is positive on all finite sets for any subset $E$, and is measurable for the completed product measure even when the diagonal function is nonmeasurable. This does not affect the representation applications. The last link to `spectral.md` does not resolve at b80c5cf and is unused in the argument.

## Modulation, sampling and constants

For a fixed finite positive block matrix, write $U(\xi)$ for the block diagonal unitary with entries $e^{i\xi\cdot z_j}I$. Then $B=gUCU^*/\sqrt{N_C}$ has squared $L^2$ norm one. The derivatives of the scalar entries have squared multiplier $(\partial_i g)^2+g^2(z_{ji}-z_{ki})^2$ because $g$ is real. This verifies the energy and normalization exactly. The squared Hilbert–Schmidt norm of $\int B$ is the Fourier-weighted sum divided by $N_C$, so the power required in (3) is $2/n$.

For $n\ge2$, almost every pair has inner product strictly between $-1$ and $1$. Thus $N>0$ implies $0<\delta<2$ and $w=\sqrt{\delta/n}<1$. In a sample of size $m$ the sums normalized by $m^2$ each have diagonal contribution $O(1/m)$ and variance $O(1/m)$ because only $O(m^3)$ pairs of summands can share an index. The bounds here may depend on fixed $g$ and fixed matrix size. Since $N_C/m^2$ converges in probability to $N>0$, any event of a zero sample denominator may be discarded in the limit. The simultaneous limits are deterministic, so the inequality survives for each $g$.

Independence of the two radii from the directions yields the exact limiting spatial energy
$$
 2\mathbb E r^2 -2q(\mathbb E r)^2
 = 2\operatorname{Var} r+2\delta(\mathbb E r)^2
 \le 2\delta(1+1/(4n))
$$
by $\operatorname{Var}r\le w^2/4$. For each pair, factor the positive two-point matrix as a block Gram matrix with maps $L_x,L_y$. Then
$$
 \|K(x,y)\|_{\rm HS}^2
 =\operatorname{tr}(L_x L_x^* L_y L_y^*)
 \le \|K(x,x)\|_{\rm HS}\|K(y,y)\|_{\rm HS}.
$$
Only pairwise factorizations are needed here. Arithmetic averaging, integration in the other variable at fixed $z$ and Plancherel with angular frequency give the bound $(2\pi)^n P/V$. Dilating $g$ by $g_R(\xi)=R^{-n/2}g(\xi/R)$ preserves this upper bound and reduces its Dirichlet energy by $R^{-2}$. The sample limit precedes this dilation.

Rearranging (3) now gives
$$
 P(\delta/2)^{n/2}\ge \frac{V n^{n/2}}{(2\pi)^n}(1+1/(4n))^{-n/2}.
$$
The last factor is at least $e^{-1/8}$ and $V\ge V_n(1-e^{-\sqrt{n\delta}})$. Stirling's bound with upper log remainder $1/(6n)$ gives
$$
 \frac{V_n n^{n/2}}{(2\pi)^n}
 \ge \frac{e^{-n\Lambda-1/(6n)}}{\sqrt{\pi n}} .
$$
For the log consequence divide by $\sqrt{\delta/2}$ and use $1-e^{-\sqrt{n\delta}}\ge (1-e^{-2})\sqrt{\delta/2}$, by $n\ge2$ and concavity on $[0,2]$.

With $r=(1-s)/\delta>1$ and $t=n\delta$, the annular denominator is at most $\min(1,2rt)\le r\min(1,2t)$. The threshold factor is $r/(r-1)$ and the radius-change factor is $r^{n/2}$. Bernoulli gives the stated $n/(2\min(1,2t))$. For $t\le1/2$, concavity of $1-e^{-x}$ on $[0,1/\sqrt2]$ gives $1-e^{-\sqrt t}\ge (1-e^{-1/\sqrt2})\sqrt{2t}\ge (1-e^{-1/\sqrt2})2t$. For $t\ge1/2$ use monotonicity. This proves (2) with the explicit constant above. For [the fixed-factor refinement](../../a35/blocks.md), $\delta>.05$ and $s=q-2\delta/n$ ensure a uniform positive annular mass factor in (1) and a threshold factor proportional to $n$. Division by $1.885$ retains the claimed order.

## Graph applicability, including omitted edges

A Borel section sending $o$ to $x$ exists explicitly. For $x\ne-o$ take the product of the two reflections with respective normals $o$ and $o+x$, applied in that order. At $-o$ take a fixed half-turn. The section gives a bounded block Gram kernel for every finite-dimensional equivariant map $\Phi$. Haar integration in the spherical variables gives the same norms as integration over the group, since the fiber stabilizer acts unitarily.

For a nonnegative single-type trial $v_\lambda$ and stabilizer dimension $d$, the kernel $K=\sum_\lambda\sqrt{D_\lambda}v_\lambda K_\lambda$ has
$$
 N=d^2\sum_\lambda v_\lambda^2,
 \qquad PN=d\left(\sum_\lambda\sqrt{D_\lambda}v_\lambda\right)^2 .
$$
Indeed $\int\phi_{\lambda,x}\phi_{\nu,x}^*d\sigma$ is zero for inequivalent types and equals $(d/D_\lambda)I$ on the diagonal, by self-adjointness, intertwinement and trace. The angular integral uses the same orthogonality after multiplication by $x\cdot y$. Exact equality of angular quotients holds with the full multiplication identity. If positive graph terms are omitted, only $q_{\rm graph}\le q(K)$ is needed. A residual Gram kernel contributes a nonnegative integrated Hilbert–Schmidt pairing with $K$. For maps $U_x,V_x$ the pairing is $\|\int U_x V_x^*d\sigma(x)\|_{\rm HS}^2$. The upper-bound expression decreases with the angular quotient at fixed $s$, so the same obstruction follows. This argument also covers compressed graphs whenever the retained terms have a positive residual.

For [the mixed graph](../../a57/matrix.md) use the positive kernel $\sum_\lambda v_\lambda K_\lambda(Y)$ from that proof. Orthogonality gives $N=N_v\operatorname{tr}(Y^2)$ with $N_v=\sum v_\lambda^2$ and $PN=(\sum\sqrt{D_\lambda}v_\lambda)^2\sum_\mu1/d_\mu$. The multiplication identity with its Gram remainder gives
$$
 q(K)\ge\frac{\operatorname{tr}(Y M)}{N_v\operatorname{tr}(Y^2)},\qquad
 M=2\sum_{e=\{\lambda,\nu\}}v_\lambda v_\nu C_eY C_e.
$$
Restricting all vertex vectors to the same $z$ gives $q_{\rm mix}\le\min_{z\ne0}z^TMz/(N_v z^TYz)$. The latter minimum is bounded by the trace ratio since $M-N_v\lambda_{\min}Y$ is positive semidefinite for that minimum $\lambda_{\min}$ and has nonnegative trace pairing with $Y$. This verifies the comparison using only the supplied mixed graph identities. No new assertion about representation formulas outside their own hypotheses is required.

Finally, the obstruction gives an upper limit $\Lambda$ on the natural-log decay exponent achievable by the indicated graph estimates. The reverse inequality uses the separate construction theorem as an input. Either [the mixed upper estimate](../../a35/beyond/mixture.md) or [the single-type upper estimate](../../a35/beyond/upper.md) suffices since each has error $o(n)$ for the graph bound itself. I did not rederive the Airy constructions.
