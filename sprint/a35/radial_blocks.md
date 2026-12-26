# Uniform angular tests over short dimension blocks

Here we combine the [Casimir radial argument](radial.md) with [interpolation](blocks.md). This requires the componentwise supersolution, the test-vector overlap and the derivative estimates at **every** integer dimension in a block. This note details the extra interpolation error bounds. The file [radial_blocks.jsonl](radial_blocks.jsonl) is checked by [radial_blocks.py](radial_blocks.py).

Use the same finite $v\ge0$, $w$ and $b$ over $l\le n\le h$, with the support of $b$ contained in that of $v$. Let $d=h-l$, $r=d^2/8$, and write $[X]$ for the linear interpolation of two endpoint values. The unbarred $J(n),D(n)$ are the full graph operators in the radial proof. At the two endpoints use their rounded versions $\bar J_i,\bar D_i$ with $\epsilon=6\cdot2^{-72}$ as there. All bounds below concern actions on the necessary finite supports.

## Operator estimates

The norm bound $\|J(n)\|\le1$ extends to noninteger $n$ in the block. Indeed the outgoing probabilities in (76) remain nonnegative with the same allowed neighbors. Their sum and detailed balance with the dimension ratios are rational identities that hold for infinitely many positive integer dimensions. The dimension products stay positive on the whole block. Thus weighted Cauchy–Schwarz for the stochastic matrix gives contraction in the weighted space and hence the result for its symmetric conjugate.

Bound the absolute first and second derivatives of $\log J_e$ by $R$ and $C_0$ on every relevant edge using the factor lists in [the interpolation proof](blocks.md). Here the absolute second derivative uses both the previous upper bound and the bound obtained by exchanging numerator and denominator. Take $C=C_0+R^2$. The box of possible rows includes every vertex within two steps of the supports of $v,w$, with coordinates clipped to the interlacing ranges. Thus
$$
 |J_e'|\le R J_e,\qquad |J_e''|\le C J_e .
$$
Each entry of $D$ is the corresponding entry of $J$ times a signed half Casimir difference, bounded in absolute value by $B=h+2\max i+8$ with $i$ the first row in this box. The derivative of that factor is $\pm1/2$. Therefore $|D_e'|\le(BR+1/2)J_e$, $|D_e''|\le(BC+R)J_e$. Entrywise domination by the nonnegative contraction also bounds the operator norms.

By linear interpolation and the endpoint rounding bounds, we can use
$$
\begin{array}{ll}
 \|J-[\bar J]\|\le E_J=Cr+\epsilon,
 & \|\bar J_1-\bar J_0\|\le F_J=Rd+2\epsilon,\\
 \|D-[\bar D]\|\le E_D=(BC+R)r+B\epsilon,
 & \|\bar D_1-\bar D_0\|\le F_D=(BR+1/2)d+2B\epsilon .
\end{array}
$$
In the second derivative estimates one can apply ordinary scalar interpolation to every bilinear form between unit vectors. For an additional **entrywise** lower bound put $\eta=Cr e^{Rd}$ and check $0<\eta<1$. The maximum of $J_e$ on the interval is at most $e^{Rd}$ times its minimum. Thus $J(n)\ge (1-\eta)[\bar J]$ entrywise by scalar interpolation on each edge.

## Angular estimates

The checker chooses rational $s_i$ such that $\bar J_i v\ge s_i v$ on both ends. Use $s=(1-\eta)[s_i]$. The supersolution condition holds at each dimension. Also, writing $\lambda_i=\langle v,\bar J_i v\rangle/\|v\|^2$,
$$
 \frac{\langle v,J(n)v\rangle}{\|v\|^2}\ge\lambda=(1-\eta)[\lambda_i].
$$
Check $0<s<\lambda<1$. For the dimension sum, interpolate its log cost linearly in $\log(n-7)$. Indeed the last stored interval $M$ encloses $(\max\sum u_i+9)/(l-7)^2$, and the code checks $2M(l-7)^2<l-7$. Thus the [dimension convexity criterion](longer.md) applies with $p=3$. The angular quantities still use linear interpolation in $n$. For the three-row trials ($m>0$), sharpen the scalar denominator in (2) by taking the larger of the above $\lambda$ and the [log-coordinate lower chord](blocks.md) for the Rayleigh quotient, using $\lambda_i$ as the endpoint lower bounds. The code checks the same support conditions as in that proof. This last sharpening leaves $s$ and all the derivative tests unchanged. We keep the original Rayleigh estimate in the two-row comparison series. These are sufficient scalar inputs for (2) of [the radial proof](radial.md), once we verify the angular sign test on the whole block.

Write $V=\|v\|,W=\|w\|,M=\|b\|$, $g=(D-J)v$, $e=g-(J-sI)b$. Bars on these vectors mean the corresponding rounded matrices at the endpoints and the unscaled $s_i$ there. Directly,
$$
 \|g-[\bar g]\|\le(E_D+E_J)V,\qquad
 \|e-[\bar e]\|\le E=(E_D+E_J)V+(E_J+\eta)M,
$$
$$
 \|\bar e_1-\bar e_0\|\le F=(F_D+F_J)V+(F_J+|s_1-s_0|)M.
$$
The product of two interpolants differs from the interpolation of the products by minus $t(1-t)$ times the product of endpoint differences, where $t=(n-l)/d$. In particular
$$
 \|De\|\le\max_i\|\bar D_i\bar e_i\|+BE+E_D\max_i\|\bar e_i\|+F_D F/4 .
$$
For $Db$ simply use $\max_i\|\bar D_i b\|+E_D M$. The same product estimate for $\langle Jv,Jw\rangle$ gives
$$
 \langle v,(I-J^2)w\rangle\ge
 \min_i\big(\langle v,w\rangle-\langle\bar J_i v,\bar J_i w\rangle\big)
 -((2+E_J)E_J+F_J^2/4)VW .
$$
Require this lower bound to be positive. Finally
$$
 \|(J-sI)w\|\le\max_i\|(\bar J_i-s_i I)w\|+(E_J+\eta)W .
$$
With these bounds, apply the Hardy and derivative tests in the radial proof. The checker uses Arb intervals enclosing all $n,s$ of the block in that step and in the two scalar sign tests. The saved `proof` consists of eight intervals enclosing the two log costs, two $\lambda_i$, two $s_i$, $\eta$ and the positive log cost curvature bound. After checking containment, use those intervals for the printed bounds. This makes the table reproducible even if the numerical solver changes a few least significant bits of the proposed vectors.

After building as in [the README](README.md), run `taskset -c 8 venv/bin/python sprint/a35/radial_blocks.py` with the thread limits specified there. Its function `stream` yields each integer dimension and its upward-rounded upper bound. The option `verify=False` reads only the saved intervals.
