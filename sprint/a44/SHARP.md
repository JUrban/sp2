# A radial improvement of the four-cap term

Use the notation and hypotheses of [a31's baseline](../a31/README.md) and [refinement](../a31/PLUS.md). For finite sets of centers of mutual distance at least two in dimension five, the volume of the union of radius-$1.3$ balls is at least the number of centers times
$$
 C=1.3^5 V-t/2+0.0011548>10.43612664706035,\qquad V=8\pi^2/15 .
$$
Here $t$ is the bottom right entry of the matrix $M_0$ in [Li's data](../a31/README.md). Consequently the density is **strictly below $0.504381480977622$** from the crop alone, or **$0.504377445925774$** with [a19's independent exterior estimate](../a19/README.md) of $8\cdot 10^{-6}$.

[Run the independent checks](README.md) for all constants and polynomial comparisons. This adjustment reuses a31's six refined marked witnesses, angular witnesses and frame witnesses. It increases the nonedge payments and keeps one additional factor in the four-cap integral.

## The integral

In [the four-cap calculation](../a31/CLIQUES.md#lower-bound-on-a-four-cap-intersection), with the sharper estimates of [PLUS](../a31/PLUS.md#a-tighter-four-cap-lower-bound), let $a$ be the sum of the four radial excesses and the six positive cosine gaps from $1/2$. Suppose $0\le a\le1/28$. Write $c=\delta q$, $z=z(c)=2/(1+\sqrt{1+c})$. After the substitution $r=zt$ in the radial integral, the ratio there is
$$
 z^4\frac{\int_0^1 t^3(1-t)^{1/2}(1+(1-z)t)^{1/2}\,dt}
              {\int_0^1 t^3(1-t)^{1/2}\,dt}.
$$
By the chord on $[0,1]$, $\sqrt{1+x}\ge1+(33/80)x$, since $(1+33/80)^2<2$. The mean of $t$ in the denominator is $8/11$ by integration of beta powers. The ratio is at least
$$
 f(z)=z^4[1+0.30(1-z)].
$$
This polynomial is increasing and convex on $[0,1]$. Thus $f\circ z$ is decreasing and convex for nonnegative $c$. The first two derivatives of $z$ have signs $-,+$ by direct differentiation. Use Jensen's inequality, $\delta\le0.09$ and $\mathbb E q\le 2.5+35a$ from PLUS. At $z_*=0.9493$ we have $z(0.225)>z_*$, and $|z'(c)|\le 1/4$. The mean ratio is therefore at least
$$
 f(z_* -0.09\cdot 35a/4)
 \ \ge\ f(z_*)\big(1-0.09\cdot 35a/z_*\big).
$$
Indeed the linear factor in brackets in the definition of $f$ only increases under this decrement, and $(1-x)^4\ge1-4x$.

All other losses in PLUS are unchanged. The sum of the four relative loss coefficients is bounded by
$$
 0.8+0.92+\tfrac92\,\frac{0.456}{0.09}+\frac{0.09\cdot35}{z_*}<28.
$$
The constant term now satisfies
$$
 \frac{2(0.09)^{9/2}f(z_*)}{945\cdot 0.5591\cdot(0.4)^4}
 >v=2.399\cdot10^{-6}.
$$
Hence $V_4\ge v(1-28a)$, which also holds for $a>1/28$ by nonnegativity. Deduct the five-cap correction using $h=2.383\cdot10^{-6}\le v-(7/5)11\cdot10^{-9}$.

## Payments and constants

Use the same $R$, edge part $0.003(1/2-u)_+$ of $W$, middle-neighbor payments and count threshold $0.42$ as in PLUS. For $u<0.46$ take
$$
 W(u)=\frac{h}{24}\left(208(y_0(u))_++126(y_1(u))_++144(y_2(u))_+\right).
$$
[The pair tests](refined.py) with this $h$ verify every required payment including the amounts transferred from near-near corners opposite a middle side. [The clique estimates](cliques.py) give the constant $4889$ before charging the errors in (6). Inserting the new $v,h$, we have
$$
 5600h/24+28v\cdot36<0.003,\qquad
 28v\cdot204+(4800h/24+0.12/45)17/4<0.03 .
$$
Thus the four-clique inequality (5) holds with constant $4889h/24$.

Use the new threshold $\tau=0.0011548$ in the contradiction argument. The six marked lower bounds exceed it, including the smallest one above $0.00115487818$. The radial bounds for $n\le44$ and $n\ge46$ exceed $0.0029$. At $n=45$ the intercept in the $w_4$ test is greater than $-0.046764717>\tau-0.04792$, and the degree-two and degree-four moment errors are still below $0.215,0.24$. Thus the frame and angular proof of PLUS remains valid. The angular term contributes at least $0.000670$, and $0.000670+4889h/24>\tau$. This proves the claimed finite inequality by the transfer accounting of a31.

The density conclusion follows by taking expanding windows as in a31. In a saturated periodic packing the exterior fraction $p$ bounds the mean volume of the crop union per unit volume by $1-p$. Hence the density is at most $(1-p)V/C$. The passage to saturated periodic packings is the one in [the flag proof](../../flags/README.md#1-geometric-setup).
