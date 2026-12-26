# A further improvement from the angle between two displacements

With $q\ge .6366$ the [weighted packet bound](packets.md#variable-widths-and-the-operator-norm) on the unit circle holds for
$$
 D=b/a\ge3.9465 .
$$
Thus the slit in [Astra 14](../a14/slit.md) may start at $Y_0=4.009$. All checks use the unchanged [check.py](check.py) plus [angle.py](angle.py). The weighted estimate has the same constant $3M$ as in (3) of the packet note.

## An exact triangle bound

Set $P=X_i-X_j$, $V=X_i-X_k$ and $U=t'|P|_*^2+\ell'|V|_*^2-2h\langle P,V\rangle_*$ with the scaled inner product $\langle P,V\rangle_*=(\pi/m)\langle P,V\rangle$. Assume $h>0$, $t',\ell'>0$, $h^2<t'\ell'$ and $t'+h,\ell'+h\le1$. For any real nonnegative vector $v$,
$$
 \sum_{ijk}v_j v_k e^{-mU}\le4M^2(t'\ell'-h^2)^{-m}\|v\|_2^2. \tag{1}
$$
This captures the correlation of the two displacements at no loss in the exponential rate.

Indeed, average in $g\in\mathbb R^{2m}$ with probability density $e^{-\pi\|g\|^2}$. Put $c=t'+h$, $d=\ell'+h$. Write
$$
 e^{-mU}=\mathbb E_g K_c(P) K_d(V)
          e^{2\pi\sqrt h\langle g,P+V\rangle}.
$$
By the two-copy comparison in [the lead argument](../lead/exponent/arc.md), the matrix with entries $K_c(X_i-X_j)e^{2\pi\sqrt h\langle g,X_i-X_j\rangle}$ has operator norm at most
$$
 M(1+c^{-m})e^{\pi h\|g\|^2/c}\le 2M c^{-m} e^{\pi h\|g\|^2/c}.
$$
Complete the square to see the translation $\sqrt h\,g/c$. Apply Cauchy–Schwarz to the vectors obtained by applying the two matrices at $c,d$ to $v$. Integration yields (1) because $cd(1-h/c-h/d)=t'\ell'-h^2>0$. The same result applies after multiplying $U$ by $.7$, with an additional factor $.7^{-2m}$ on the right.

## Modification to the four-corner argument

It suffices to handle $3.9465\le D\le3.96$. Use the notation of [packets.md](packets.md) and change only these constants:
$$
 \alpha=.1168,\qquad\beta=.0575,\qquad\kappa=1.118048,\qquad h=.0073.
$$
Write $t'=t-\kappa\alpha^2$, $\ell'=\ell-\kappa\beta^2$ and
$$
 C_0=\kappa(1-\alpha-\beta+\alpha\beta/2)-h/2.
$$
As $C>.92$, the short part $|G|_*^2\le.67$ is unchanged. For the long part, use $U$ from (1) in place of its diagonal version in the four-corner average. Since the choices of $A$ and $B$ are independent with means $G/2$ each, the expected change is $-h|G|_*^2/2$, exactly accounting for the new $C_0$. As before $C>C_0$. After arithmetic–geometric mean, for one of the four equal terms we need to bound
$$
 D^{-m} e^{-.67m(C-C_0)}
 \sum_{i,j,k,l:\ |G|_*^2>.67} |u_j|^2|u_k|^2 e^{-mU}K_\kappa(R),
 \qquad R=G-\alpha P-\beta V .
$$

For $|R|_*^2\ge.085$ the row sum over $l$ costs $M e^{-.094025m}$ for sufficiently large $m$. This follows as in (1) of [packets.md](packets.md), replacing the mesh by the 2410 fixed intervals $[l,L]$ certified in [angle.py](angle.py) with $B(L)<\kappa l-.09403$ and using the same real tail estimate. For $|R|_*^2<.085$ there is at most one $l$, and
$$
 U\ge.95(t'|P|_*^2+\ell'|V|_*^2)
 \ge\frac{.95(\sqrt{.67}-\sqrt{.085})^2}{\alpha^2/t'+\beta^2/\ell'}
 >\frac{(\sqrt{.67}-\sqrt{.085})^2}{.092}>3,
$$
because $h<.05\sqrt{t'\ell'}$. As before extract a factor $e^{-.9m}$ and apply the triangle bound at the remaining scale $.7$. In both ranges we may use (1) with $v_j=|u_j|^2$ since $t'+h,\ell'+h\le1$. This gives the long-part bound
$$
 8 M^3\ell^{-m}\|u\|_4^4
 \exp\left(m\left[\log\frac{t\ell}{t'\ell'-h^2}-.094025-.67(C-C_0)\right]\right).
$$
At $D=3.9465$ the logarithm is below $.094020$. To check its derivative, set $L=D+\sqrt{1+D^2}$ and write the logarithm as $-\log((1-D\kappa\alpha^2)(1-L\kappa\beta^2)-h^2DL)$. Since $0<L'<2$, the derivative is bounded above by
$$
 \frac{\kappa\alpha^2+2\kappa\beta^2+h^2(L+2D)}
 {(1-D\kappa\alpha^2)(1-L\kappa\beta^2)-h^2DL}
 < .03 < .67 C',
$$
evaluating the increasing ratio at $3.96$. Thus the bracket is negative throughout. The short and long parts together give the same bound on $H$ as in [packets.md](packets.md), and the rest of the operator proof is unchanged.

## Constants and replay

From the repository root, run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 0 venv/bin/python sprint/a04/check.py
taskset -c 0 venv/bin/python sprint/a04/angle.py
```

These verify the finite numerical inequalities by directed ball arithmetic, without formalizing the analytic or asymptotic inputs.
