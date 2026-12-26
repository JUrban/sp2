# Radial transfer from sparse Casimir moments

For the three-row construction one can prove a gain near $2/e^2$ on the unweighted angle bound using three integer vectors and only sparse graph operations. This is a separate argument from the [uniform gain](blocks.md) and from the [two-row evaluation of matrix coefficients](../a36/radial.md). Its ingredients are a commutator formula for the angular derivative, a Hardy inequality giving a lower bound at the angle, and a second auxiliary vector that controls the derivative nearby. Two rows are included by choosing $m=0$.

## Angular Hilbert space

Assume the setup of [the formulas](README.md), including the orthogonal representations, and $n\ge8$. Use the **full** transition graph with symmetric weights $J$ and fix a unit vector $o$. Let $\phi_i$ denote the stabilizer embedding at $o$ and write $\rho_i$ for the representation indexed by a vertex $i$. Use the matrix functions on $SO(n)$
$$
 K_i(g)=\phi_i^*\rho_i(g)\phi_i,\qquad t=\langle o,g o\rangle.
$$
For finite real sequences $v$ set $K_v=\sum_i\sqrt{D_i}v_i K_i$. With $d$ the stabilizer dimension, take
$$
 f_v(t)=d^{-1}\sqrt{\omega_n(t)} K_v(g_t),\qquad
 \omega_n(t)=c_n(1-t^2)^{(n-3)/2},
$$
where $c_n$ normalizes the integral to one and $g_t$ is the planar rotation of angle $\arccos t$ from $o$ toward a fixed orthogonal unit vector. Use the real part of the Hilbert–Schmidt inner product throughout. The inner product of two $K_v$ values is invariant under left and right stabilizer multiplication and hence depends only on $t$. Group averaging gives
$$
 \int_{-1}^1 \langle f_v,f_w\rangle\,dt=\langle v,w\rangle.
$$
Indeed, the average of $\rho_i(g)\phi_i\phi_j^*\rho_j(g)^*$ vanishes for distinct representations, and equals $(d/D_i)I$ on the diagonal. Moreover $f_{Jv}(t)=t f_v(t)$. To see equality in this identity, at $o$ decompose $o\otimes\phi_i$ using (54) and (76) of *Ten Advances*, Ch. 2. Formula (77) says the squares of the retained coefficients sum to one on the full graph, so no remainder survives. Multiplying by $g$ on the tensor product gives $tK_i=\sum_j T_{ij}K_j$. Reciprocity gives the stated symmetric action. In particular $\|J\|\le1$.

Let $C$ be the diagonal positive Casimir, with
$$
 C_u=\sum_{a=1}^3 u_a(u_a+n-2a),\qquad
 D=(JC-CJ)/2.
$$
The positive Casimir of the group is minus the sum of squares of infinitesimal rotations in coordinate planes in the normalization of [the principal-minor derivation](../a34/casimir.md). Its value on the coordinate representation is $n-1$. Apply its product rule to $tK_v$. At $g_t$, among the left derivatives of $t$ in coordinate planes only the derivative in the chosen rotation plane is nonzero, of magnitude $\sqrt{1-t^2}$. The gradient cross term for $t$ and $K_v$ thus uses $(1-t^2)dK_v(g_t)/dt$. Consequently
$$
 K_{Dv}(g_t)=(1-t^2)\frac{dK_v(g_t)}{dt}-\frac{n-1}{2}tK_v(g_t),
 \qquad f_{Dv}=(1-t^2)f_v'-t f_v.
$$
All finite combinations are smooth inside the interval. At either endpoint the group coefficients remain bounded and their angle derivatives remain bounded. The weight ensures the zero endpoint values and square integrability needed below.

## Two test vectors

Fix $0<s<1$, $N=n-1$, $c=(1-s)/N$, $s+4c<1$. Put $z=(t-s)/c$ and
$$
 U(z)=\sqrt c\,(1-t^2) f_v(t),\qquad g_v=(D-J)v.
$$
Extend $U$ by zero. Then $U'=c\sqrt c\, f_{g_v}$ and $\|U'\|_2^2=c^2\|g_v\|^2$. The following lower bound on $\|U(0)\|^2$ uses an arbitrary nonzero signed test vector $w$ and any $a>0$.
$$
 Y=\frac a{10}\left[
 \frac{\langle v,(I-J^2)w\rangle^2}
 {\|(J-sI)w\|^2/c^2+a^2\|w\|^2}
 -4c^2\|g_v\|^2\right]\le\|U(0)\|^2. \tag{1}
$$
In fact the fraction is bounded by $\int\|U(z)\|^2/(z^2+a^2)\,dz$ by pairing $U$ with $\sqrt c\,f_w$ and using weighted Cauchy–Schwarz. The remaining estimate is the Hardy inequality
$$
 \int_{\mathbb R}\frac{\|U(z)\|^2}{z^2+a^2}\,dz\le
 4\int_{\mathbb R}\|U'(z)\|^2\,dz+\frac{10}{a}\|U(0)\|^2 .
$$
Here are details. Rescale to $a=1$. On $x\ge0$ use the positive function
$$
 y(x)=(1+x^2)^{1/4}P(1-x/\sqrt{1+x^2}),\qquad
 P(q)=1-3q/8-15q^2/256-3q^3/64.
$$
It satisfies $4y''+y/(1+x^2)\le0$. After the substitution this is the sign of
$$
 q(2-q)P''+2(1-q)P'+3P/4
 =-9q^2/1024-135q^2(1-q)/256\le0.
$$
Also $8y'(0)/y(0)=8\cdot162/133<10$. Writing $U=yV$ on each half-line and integrating by parts gives $\int \|U'\|^2\ge\int(-y''/y)\|U\|^2-(y'(0)/y(0))\|U(0)\|^2$ on each half-line in its positive coordinate. This proves the inequality.

Require $Y>0$. For any finite vector $u$, the squared norm of $f_u$ satisfies
$$
 \frac d{dt}[(1-t^2)\|f_u(t)\|^2]=2\langle f_u,f_{Du}\rangle.
$$
Integrating from each endpoint, taking the half difference and applying Cauchy–Schwarz shows $(1-t^2)\|f_u(t)\|^2\le\|u\|\|Du\|$. Use a second arbitrary signed test vector $b$, and put
$$
 e=g_v-(J-sI)b,\qquad
 L_0^2=\frac{c^3\|e\|\|De\|}{Y(1-(s+4c)^2)},\qquad
 L_1^2=\frac{c^5\|b\|\|Db\|}{Y(1-(s+4c)^2)} .
$$
Since $f_{g_v}=f_e+cz f_b$, one has $\|U'(z)\|/\|U(0)\|\le L_0+L_1|z|$ where $0\le t\le s+4c$. Both numerical tests allow arbitrary vectors. In the search $w$ approximates a regularized inverse of $(J-sI)^2$ applied to $v$ in a small transverse space. A least squares fit makes $e$ small.

## Packing and the radial sign check

Take nonzero $v\ge0$ with $(J-sI)v\ge0$ componentwise and $v^T(J-sI)v>0$. This part needs the componentwise condition on the actual vector. The [finite graph theorem](../lead/paths/README.md) applies to $F(t)=(t-s)\|K_v(g_t)\|^2$, which is positive definite with constant coefficient $F_0=d^2 v^T(J-sI)v$ by the angular identities. In detail $F$ is the inner product of $K_{(J-sI)v}$ with $K_v$. Each summand is a nonnegative multiple of the real part of a matrix coefficient of $\rho_i\otimes\overline{\rho_j}$ with the same vector on both sides, namely $\sum_r\phi_i e_r\otimes\overline{\phi_j e_r}$ for an orthonormal basis of the stabilizer space. This is a positive definite kernel on group elements, descending to their images of $o$. Subtracting the constant coefficient removes the orthogonal projection to the invariant space, so $F-F_0$ remains positive definite.

Choose $0<D_*<4<T$, put $R=\sqrt{2/(1-s)}e^{D_*/(2N)}$, and use weight $\log(R/r)$ only on $Re^{-T/N}<r<R$. By [the radial averaging argument](../../weighted/README.md) and the [annular variant](../a36/radial.md), if every pair integral is nonpositive then
$$
 \Delta_n\le\frac{(1-s)(\sum\sqrt{D_i}v_i)^2}{d\,v^T(J-sI)v}
 \left(\frac{1-s}{2}\right)^{n/2}
 \frac{2\exp(-D_*n/(2N))}{(1-(1+Z)e^{-Z})^2},\qquad Z=Tn/N. \tag{2}
$$
Indeed the integral of the weight is the unit ball volume times $R^n(1-(1+Z)e^{-Z})/n$, and the integral of its square is at most the unit ball volume times $2R^n/n^2$.

For clarity, let $H_1,H_2$ be these two integrals and $V_n$ the unit ball volume. Choose $M$ packing centers in a ball of radius $A$. At every observation point form the sum of $F$ over pairs of directions to the centers, weighted by the two radial weights. The sum dominates $F_0$ times the squared sum of the radial weights. Integrate over the ball of radius $A+R$. Nonpositive integrated off-diagonal terms and Cauchy–Schwarz give
$$
 M F(1)H_2\ge F_0(MH_1)^2/(V_n(A+R)^n).
$$
Taking the upper density limit yields $\Delta_n\le V_n F(1)H_2/(F_0 H_1^2)$, proving the displayed implication since $F(1)=d(1-s)(\sum\sqrt{D_i}v_i)^2$.

Write $h=T/N$, and for centers separated by $d_0\ge2$ let $v_0=D_*-2N\log(d_0/2)\le D_*$. In logarithmic radial variables $a_i=N\log(R/r_i)$, $0<a_i<T$, put $x=a_1+a_2$ and $y=a_1-a_2$. The angle cosine is
$$
 t=\cosh(y/N)-(1-s)e^{(x-v_0)/N}.
$$
The pair integral has the sign of the integral of $z\psi(z)$ against $a_1a_2 e^{-x}da_1da_2$ over feasible radii, with $\psi(z)=\|f_v(t)\|^2/\|f_v(s)\|^2$. Indeed the distance $\rho$ to the center line satisfies $d_0\rho=r_1r_2\sqrt{1-t^2}$. The change from axial displacement and $\rho$ to $r_1,r_2$ gives volume proportional to
$$
 \frac{r_1r_2}{d_0}\rho^{n-3}\,dr_1dr_2
 \ \propto\ (r_1r_2)^{n-1}\omega_n(t)\,da_1da_2.
$$
The factor $\omega_n$ combines with the squared matrix coefficient, and $(r_1r_2)^{n-1}=R^{2N}e^{-x}$. The remaining constants are positive. Check
$$
 \cosh h-(1-s)e^{(T-D_*)/N}<s,\qquad
 \cosh h-(1-s)e^{1/N}<s.
$$
As $|y|\le T$, the first discards $x\ge T$ and the second discards $v_0\le-1$, always with nonpositive contributions.

On the retained triangle put $u=v_0-x$, $Q=\cosh(h)/(2(1-s)N)$ and $E=e^{(T+1)/N}$. Taylor bounds give
$$
 u-\frac E{2N}u^2\le z\le u+Q y^2 .
$$
Check $QT<1$ and $s-c(T+1+E(T+1)^2/(2N))>0$. Then $z\le D_*$ and $0<t<1$, so there is no feasibility restriction on the triangle. Write
$$
 l=L_0+\frac{c(2s+4c)}{1-(s+4c)^2}(1+4L_0+8L_1),\qquad p=L_1/2.
$$
Integrate the derivative bound on $U$, then use
$\sqrt{\psi(z)}=(\|U(z)\|/\|U(0)\|)(1-s^2)/(1-t^2)$.
For $z\ge0$ this gives $\sqrt\psi\le1+lz+p z^2$, using $z\le4$. For $z\le0$ it gives $\sqrt\psi\ge\max(0,1+lz-p z^2)$, since the ratio of the two quadratic factors is at least $1+2scz/(1-s^2)$. Consequently $z\psi(z)\le H(z)$ where
$$
 H(z)=\begin{cases}
 z(1+lz+p z^2)^2&z\ge0,\\
 z\max(0,1+lz-p z^2)^2&z<0.
 \end{cases}
$$
For $z\le4$ its derivative lies between $-4/5$ and $K=(1+4l+16p)(1+12l+80p)$. On the active negative side set $P=1+lz-pz^2\in[0,1]$. The derivative lies between $P(5P-4)$ and $1$. Thus
$$
 H(z)\le H(u)+KQy^2+\frac{2E}{5N}u^2.
$$
Finally $H(u)\le u+2lu^2+(l^2+2p)|u|^3+2lp u^4+p^2|u|^5$ by expansion on the two signs. This majorant works also on the clipped negative side since $2l|u|+2p u^2\ge2$ there.

The marginal measure is $d\nu=x^3e^{-x}dx/6$ with conditional mean of $y^2$ equal to $x^2/5$. It suffices to check negativity at $v_0=-1,D_*$ of the following convex function of $v_0$,
$$
 \int_0^T \left[
 u+(2l+2E/(5N))u^2+(l^2+2p)|u|^3+2lp u^4+p^2|u|^5+KQx^2/5
 \right]d\nu(x).
$$
All moments use finite incomplete gamma sums. This proves (2).

## Directed arithmetic

The [verifier](radial.py) works with integer inputs $v,w,b$ and rational $s$. It forms $\bar J$ with weights rounded down to multiples of $2^{-72}$ and $\bar D=(\bar J C-C\bar J)/2$. All matrix actions include every outgoing edge. The integer arrays returned by `action` represent $2^{72}\bar J$ and $2^{73}\bar D$. For an increasing edge the Casimir difference is $X_a+1$. The row sum bound gives $\|J-\bar J\|\le\epsilon=6\cdot2^{-72}$ and $\|\bar J\|\le1$ by entrywise domination. Hence the error on $\langle Jv,Jw\rangle$ is at most $(2+\epsilon)\epsilon\|v\|\|w\|$. The residual norm $\|(J-sI)w\|$ uses an upper correction $\epsilon\|w\|$.

Put $B=n+2\max i+8$ over the support of $v$, which contains the support of $b$. On inputs supported within one step of this set, entrywise domination by $BJ$ gives $\|D\|\le B$, and the same row sum argument gives $\|D-\bar D\|\le B\epsilon$. The errors of $\bar g_v$ and $\bar e$ are bounded respectively by $(B+1)\epsilon\|v\|$ and that quantity plus $\epsilon\|b\|$. For $De$ add the two error terms $B\epsilon\|\bar e\|+B\|e-\bar e\|$ to the computed norm. These bounds, integer sums and Arb enclosures suffice for (1), the derivative constants and the final sign check. The untrusted numerical proposals are in [propose_radial.py](propose_radial.py), [fit.py](fit.py) and [relax.cpp](relax.cpp).

After building as in [the README](README.md), run `taskset -c 8 venv/bin/python sprint/a35/radial.py` with the stated thread limits. One may append a dimension for a single comparison. The [parameter file](radial.json) includes the regularizer $a$, transverse interpolation parameters, $D_*$ and $T$ for each trial, and a strict upper bound. The checker recomputes all angular and radial inequalities before accepting any endpoint.
