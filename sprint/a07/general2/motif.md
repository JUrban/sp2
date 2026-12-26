# A six-layer obstruction to an individual ordinary-cell proof

Write $e=e_1$ and $w=(1,1,1,1,1,1,1)$. Choose the exact values
$$
 b=0.047,\qquad u=0.3055,\qquad v=0.9742,\qquad a=0.26278.
$$
Place complete parallel translates of $D_7$ as follows.

| Planar position | Internal shift |
|---|---|
| $(0,0)$ | $0$ |
| $(1/2,b)$ | $w/2$ |
| $(-1/2,b)$ | $w/2-e$ |
| $(0,1)$ | $e$ |
| $(u,-v)$ | $e+aw$ |
| $(-u,-v)$ | $e-aw$ |

[The exact checker](motif.py) verifies minimum separation $\sqrt2$ by integer rounding with a parity correction. In particular two complete layers may be tested with a single shift difference modulo $D_7$.

Write $h=1/4+b^2$, $X=u^2+v^2$. The full projected ordinary cell at zero is given by
$$
 Y\le1/2,\quad |Z|\le h-2bY,\quad u|Z|\le X/2+vY
$$
in planar coordinates $(Z,Y)$. The last two right-side bounds on $|Z|$ meet at height $-y$ with half-width $x$, where
$$
 x=\frac{h+bX/v}{1+2bu/v},\qquad y=\frac{X/2-ux}v.
$$
The resulting trapezoid and triangle have total area
$$
 (h-b+x)(1/2+y)+x^2u/v=\frac{1944722184025886721}{3908166965600000000}<0.49761.
$$
Thus the sharp target $1/2$ requires a redistribution or a different allocation. This example does not obstruct the target for the mean. Run `venv/bin/python -B sprint/a07/general2/motif.py` from the repository root.
