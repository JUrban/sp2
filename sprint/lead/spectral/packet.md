# Spectral packets on both sides of the unit circle

This note extends the [product packet](../../a37/product.md) near the tip of a slit. It also works for the [quartic packet](../../a51/quartic.md) with its corresponding constants. Inside the unit circle one can compensate for the change in modulus by a small increase of the ratio of imaginary and real parts.

## Statement

Let $n=2m$, $m\ge10^{14}$. Write $|v|^2=(\pi/m)\|v\|^2$, $K_t(v)=e^{-mt|v|^2}$ and $A_t(i,j)=K_t(X_i-X_j)$ on a finite family of points with mutual squared distances $|X_i-X_j|^2\ge .6366$. Suppose $\|A_t\|_{2\to2}\le M(1+t^{-m})$ for all real $t>0$, $M\ge1$. For $z$ in the first quadrant put $\sigma=|z|$, $D=\Im z/\Re z$. Use either $D_0=2.070$ with the two extra cap bounds of the product proof or $D_0=2.084$ with only its classical bounds. Then
$$
 .99\le \sigma\le1.01,\qquad D\ge D_0+1.53(1-\sigma)_+
 \quad\Longrightarrow\quad
 [2(\sigma-\Im z)]^{m/2}\|A_z\|_{2\to2}\le 10^4M .
 \tag{1}
$$
With the quartic proof one can use its rows $D_0\in[2.0875,2.1025]$ and constant $9M$.

## Identity and norms

Put $R=\sqrt{1+D^2}$, $\ell=R-D$, $L=\sigma\ell$, $c=(D_0-1)/2$ and
$$
 \gamma=\frac{\sigma(D-\sigma)}2-c,\qquad
 \delta=\gamma+\frac{\sigma^2-1}4
        =\frac{2\sigma D-\sigma^2-1}4-c.
$$
Both are nonnegative. For $\sigma\ge1$ this follows by monotonicity on $[1,1.01]$. For $\sigma=1-r<1$,
$$
 2\gamma\ge(1.53\sigma+2-D_0-r)r,\qquad
 2\delta\ge(1.53\sigma+1-D_0-r/2)r.
$$
Let $p$ be the corresponding spectral density with transform $\psi$, $p_c(y)=c^{-m}K_{1/c}(y)$, and $e_x$ unit vectors with Gram kernel $K_\gamma$. The inner product is linear in its first argument. For $V=X_i-X_k$ use
$$
 F_j(x,y)=K_{L/2}(x)e^{2\pi i\sigma\langle X_j,x\rangle}
     \frac{p_c(y)}{\sqrt{p(y)}} e_0,
$$
$$
 H_{ik}(x,y)=K_{L/2}(V)K_{\sigma^2/2}(x-V)
     e^{\pi i\sigma\langle X_i+X_k,x\rangle}
     \sqrt{p(y)}e^{2\pi i\langle y,x-V\rangle}e_{x-V}.
$$
For $v=A_z u$ form $F=\sum_j |v_j|^2 F_j$ and $H=\sum_{ik}\overline{u_i}u_k H_{ik}$. In the mixed integral the width on $x-V$ becomes $\sigma^2/2+c+\gamma=\sigma D/2$. Thus the $x$ integral has width $\sigma R/2$ and center $DV/R$. Completing the square gives $\overline{K_z(X_i-X_j)}K_z(X_k-X_j)$ times $(2/(\sigma R))^m$. In particular
$$
 \langle H,F\rangle=(2/(\sigma R))^m\|v\|_4^4,\qquad
 \|F\|^2\le2\cdot10^{13} M L^{-m}\|v\|_4^4 .
$$
Indeed the $F$ Gram matrix is $L^{-m}A_{\sigma^2/L}\int p_c^2/p$, with $\sigma^2/L>1$ and the reciprocal integral at most $10^{13}$.

Set $P=X_i-X_j$, $G=X_i-X_j-X_k+X_l$. The $x$ integral in the absolute $H_{ik},H_{jl}$ overlap, apart from the two $V$ coefficients, gives
$$
 \sigma^{-2m} K_{\sigma^2/4}(G) K_1(P-G/2).
$$
Hence that absolute overlap is
$$
 \sigma^{-2m}|\psi(G)|K_\delta(G)
 \sqrt{K_1(P)K_1(G-P)K_L(V)K_L(G-V)} .
 \tag{2}
$$
Here the correction $(\sigma^2-1)/4$ in $\delta$ is essential. On $|G|^2\le .45$ the Schur bound in the product proof applies directly since $\delta\ge0$, with $L$ in place of $\ell$. The cost in units of $M^2\sigma^{-2m}L^{-m}\|u\|_4^4$ is at most 30.

## Comparison of all long residuals

On $|G|^2>.45$ use the same Cauchy circle for $p$ as in the product proof, with its weights $W,C$. In particular $0<C<1.2$ since $C\le c/((1+\alpha)\cdot .26)$ there. The corresponding quartic circles have real part below $.75$ and also give $C<1.2$. Put
$$
 g=(1+L)/4,\qquad h=C+\delta+g,\qquad \kappa=h+g.
$$
Denote by subscript 0 the values at $(D_0,1)$ for the same point on the Cauchy circle. We claim
$$
 \kappa\ge\kappa_0,\qquad \kappa/h\le \kappa_0/h_0 .
 \tag{3}
$$
Indeed $4(\kappa-\kappa_0)=2(\sigma R-R_0)-\sigma^2+1$. This is nonnegative when $\sigma\ge1$, and otherwise $R-R_0\ge .9(D-D_0)\ge .9\cdot1.53(1-\sigma)$, while $R_0<2.331$. Thus $2\sigma(.9\cdot1.53)>2(R_0-1)+(1-\sigma)$ suffices. For the ratio one needs $C(g-g_0)\le g_0\delta$. This follows at once for $L\le\ell_0$. Otherwise $\sigma>1$ and
$$
 4C(g-g_0)\le 1.2\cdot .23(\sigma-1)
 < (1+\ell_0)\delta ,
$$
since $2\delta\ge (D_0-1-.005)(\sigma-1)$.

Apply the [opposite residual estimate](../../a42/laguerre.md#the-middle-range-of-the-mixture) to (2) with parameters $L$ and $C+\delta$. The matrix of the two remaining path differences is bounded above by $\operatorname{diag}(1,L)\preceq I$ and has determinant $Lh/\kappa$. For each center $p'$ the quantity to be bounded is
$$
 e^{mW}(\kappa/h)^m
 \sum_{|X_l-p'|^2\ge.45(h/\kappa)^2} K_\kappa(X_l-p').
$$
By (3) it decreases term by term from the certified bound at $(D_0,1)$, regardless of the shift. Thus the cost of the long part is below one unit, with all prefactors exactly as in the product proof. Cauchy–Schwarz gives
$$
 (2L/R)^{2m}\|v\|_4^4\le 62\cdot10^{13} M^3\|u\|_4^4 .
$$
Use $L/R=\sigma-\Im z$ and $\|A_z^*\|_{4\to4}=\|A_z\|_{4\to4}$ to bound the spectral radius of $A_z^* A_z$, giving (1). For the quartic version the reciprocal estimate is $175$, and the short and long parts cost 11 and 1, so $350\cdot12<9^4$ suffices.
