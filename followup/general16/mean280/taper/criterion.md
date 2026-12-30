# A cyclic bound for a linearly decreasing weight

[Earlier cyclic bound](../marked/README.md) · [Projected weighted cap](cap.md)

At one center of a packing in dimension sixteen, write $4+x_i$ for the
squared lengths of the legs to the other sites. Put
$w_i=(1-x_i/h)_+$, $0<h\le .15$, and use only positive weights.
Let $u_i$ be the unit directions and $t_{ij}=u_i\cdot u_j$, $i\ne j$.
Then $t_{ij}\le c=1-2/(4+h)$ and
$$
 \frac{w_i+w_j}{2}\le d(t_{ij}),\qquad d(t)=1-\frac8h(t-1/2)_+.
$$
This follows by the [angular product bound](cap.md). We have
$M=\sum_i w_i\le N=8319$ by the [full weight theorem](../../angular/soft/whole/proof.md).
Indeed set $x=x_i/2\le .075$ in $W_{1/30,1/3}(x)$. The product of its
five factors is at least $1-5x$. Use
$(1+x/2)^{-5}\ge1-5x/2$ and $1/(1+x/30+x^2/3)\ge1-x/10$,
then add the losses. This lower bound dominates $w_i$.

Let $\sigma(t)$ be any score, possibly negative. Choose $B,F,g,v,b_j$,
$\eta\ge0$ as in the earlier cyclic test, with $F$ positive semidefinite
at each pole and $g,v$ belonging to its augmented zeroth block.
The edge features $b_j$ can be arbitrary real functions. Choose a
nonnegative price $R(t)$. Use
$e(t)=\mathbf1_{t\ge1/2}$ and the bound $U(t)$ in the projected cap.
Set
$$
 D(t)=\sigma(t)+B(t)-\eta+d(t)F(1;t,t)-2v^\top b_0(t)+U(t)R(t).
$$
The two sufficient tests are
$$
 D(t)\le0,\qquad
 \sum_{\mathrm{cyc}}
 [D(x)+N(F(x;y,z)-R(x)e(y)e(z))]\le0
$$
on the same pair and triple domains as before with the new $c$.
Then
$$
 \sum_{i\ne j} w_i w_j\sigma(t_{ij})
 \ \le\ \big(g+B(1)+N\eta\big)\sum_i w_i .
$$

Indeed sum the second test over distinct ordered triples with product
weights, then divide by $3N$. The weight on $D(t_{ij})$ becomes
$w_iw_j(M-w_i-w_j)/N$, which may be increased to $w_iw_j$ since $D\le0$.
This also covers sets with fewer than three members. The net price per pair
is at least zero by the projected cap. The sum of $B$ is at least
$-B(1)\sum_i w_i^2$, and the negative constant costs at most $MN\eta$.

For the projected blocks at pole $i$, give the direction $u_j$ weight
$w_j$ in the quadratic form, then weight the whole form by $w_i$.
The zeroth block uses $(-1,\sum_{j\ne i}w_j b_0(t_{ij}))$.
The missing diagonal of the projected term has weight $w_iw_j^2$.
On averaging the two orders the multiplier of $w_iw_j$ is
$(w_i+w_j)/2\le d(t_{ij})$. Since $F(1;t,t)\ge0$, the term in $D$
pays this diagonal. Thus the kernel and linear terms contribute at
least $-gM$, proving the inequality.

One may add other prices. If for every pair
$$
 \sum_{k\ne i,j} w_k Q(t_{ij};t_{ik},t_{jk})\le H(t_{ij}),
$$
add $H(t)P(t)$ to $D(t)$ and subtract $NQ(x;y,z)P(x)$ in the cyclic
sum, where $P\ge0$. This is useful for directional tests. The
cyclic inequality in this note is a sufficient condition. A favorable
numerical fit alone is insufficient to conclude a bound.
