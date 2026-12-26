# Both two-sided product packets from $m=2\cdot10^9$

The [spectral packet](../../lead/spectral/packet.md) with $D_0=2.070$ or $2.084$ and the operator constant $10^4M$ holds at every integer $n=2m\ge4\cdot10^9$. Here are the changes to the earlier [finite proof](../product.md) and [wide-contour update](../../a52/lower/packet.md).

Use the original sixteen factors. In [reduced.py](reduced.py) the rounding intervals now include $[c_j,c_j+5\cdot10^{-10}]$, the range of $\alpha$ is unchanged, and the real and angular inequalities of a37 persist. In particular all long comparisons on the original cap error table have margin $.0002$. The greater errors needed at this endpoint are accounted for below.

## Coefficient positivity

Restrict the local comparison to $|v|\le60$ for $v=\sqrt m\theta$. Use the enlarged bound
$$
 D_j=d_j/(1-.001342 d_j)
$$
from $60/\sqrt m<.001342$. Thus $|f''|<10$ and $|f'''|<81$ there. The curvature check at zero still gives $-f''(0)>.15$ using 2048 equal intervals as in the earlier finite proof. Hence the real curvature satisfies $-\Re f''(\theta)>.15-81\cdot.001342>.041$, giving $|U|\le e^{-.0205 v^2}$. The absolute phase on $|v|\le17$ is bounded above by $81|v|^3/(6\sqrt m)<\pi/2$. On $|v|\le.25$ this is below $.001$, giving $\Re U>.72$. The two absolute tail integrals over $17\le |v|\le60$ and $60\le |v|\le\pi\sqrt m$ are respectively below $.008,.015$ by applying the Gaussian tail inequality to $e^{-.0205 v^2}$ and $e^{-.0018 v^2}$. This proves the normalized integral bound $.05/\sqrt m$ by $(.36-.023)/(2\pi)>.05$. The gamma estimates for normalization and reciprocal density still hold at this $m$.

## Caps and transfer

Use [a51](../../a51/README.md) with $N=2m+1$ and $\epsilon=1.5\cdot10^{-7}$. For the four classical radii $.337,.40,.52,.583$ increase the original errors by $.00002$ to
$$
 .10032,\qquad .03555,\qquad .00900,\qquad .00747.
$$
Use $w=3000$, $a=((1-u^2)^{-1/2}-1)/2+2\cdot10^{-6}$ and $t_0=a-7.51\cdot10^{-7}$. The script checks $(w+2)/N<7.51\cdot10^{-7}$, all four spectral comparisons against $u+\epsilon$, the entropy comparisons including $\epsilon$, and $1+\log(w/\epsilon)<m\epsilon$. The first radius retains $1+\log(.337)+.10032<.013$.

For the other two radii $.65,.75$, retain the same parameter vectors and scale factor of the earlier proof except that the first rows are $.092701388$ and $.13962348$, respectively. Set $w=1000$, $\eta=5.03\cdot10^{-7}>(2w+10)/N$. This controls every scaled difference in the two grids. All gaps and the lower bound on the smallest denominator row persist. The product test gives spectral excess above $.0000415$ and $.0000276$. Increase the corresponding original errors by $.00014$ to $.00255,.00050$. The entropy slacks after the scale change and $\epsilon$ exceed $.0000449$ and $.0000145$, respectively. The prefactor $10^{80}N^3$ is below $e^{m\epsilon}$ at the first endpoint and its logarithm increases more slowly.

The two short comparisons with errors still have margin $.003-.00002$, leaving the $.002$ exponent after partial summation. The first long estimate retains the $.013$ bound while all others use only one row, so their margins are at least $.0002-.00014=.00006$. Thus one can use $.00004$ in place of $.0001$ in the [operator proof](../../a37/product.md#operator-bound-and-replay), since $10^9m^5<e^{10^{-7}m}$ at this endpoint and above. The packet identities and the uniform comparison of the translated radial sums with the threshold sums are unchanged. This gives both claimed estimates.

Run from the root with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 13 venv/bin/python -B sprint/a55/wide/reduced.py
~~~
