# Extension to any fixed number of rows

This is a separate extension of [the interpolation argument](interpolate.md)
to the setting of (74)–(79) and (113) of *Ten Advances*, Ch. 2.
In particular it allows the [three-row graph](../a35/README.md)
to use two endpoint checks per block and the same radial gain.
It does not depend on the pilot table.

Let $p\ge1$ be the number of ambient rows, $u_1,\ldots,u_p$ their
lengths, $v_1,\ldots,v_{p-1}$ the fixed stabilizer lengths.
Use the coordinates

$$
 x=n-2p,\quad z=\log x,\quad
 a_i=u_i+p-i,\qquad b_i=v_i+p-i.
$$

Interlacing gives $a_i\ge b_i\ge a_{i+1}+1$.
Fix a finite graph and a nonnegative vector $w$ with positive energy.
Suppose at every vertex, at the smallest dimension of the block,

$$
 x\ge \max(24(p-1),4(a_1+1)).
$$

Then the log cost
$\log((\sum w_u\sqrt{D_u})^2/(d\|w\|^2))$ is convex in $z$
and $\sqrt{x}\,w^TJw$ is concave in $z$.
Chord interpolation gives upper cost and lower Rayleigh bounds
as in the two-row result, with $n-2p$ replacing $n-5$.
For the radial factor 1.885 additionally suppose $n\ge2000$ and
$3\sum_i a_i\le x$ at every vertex, also at the smallest dimension.

## Uniform spectral estimate

In (76) put $h_i=x/2+a_i$, $g_j=x/2+b_j-1/2$, and $\rho=x/2$.
The probability of decreasing row $i$ has prefactor
$a_i/(x+2a_i)$. Every remaining factor can be paired to have
magnitude at most one. For $j<i$, use $h_j\ge g_j+1/2$ and
$g_j\ge h_i+1/2$, so
$$
 g_j^2-(h_i-1/2)^2\le h_j^2-h_i^2 .
$$
For $j>i$ pair $h_j$ with $g_{j-1}$, which lies between
$h_j+1/2$ and $h_i-1/2$. Then
$$
 (h_i-1/2)^2-g_{j-1}^2\le h_i^2-h_j^2 .
$$
Thus total decrease probability is at most $\sum a_i/x\le1/3$.
Testing the directed transition matrix on $2^{-\sum u_i/2}$
gives row ratios at most $2\sqrt2/3<.95$. This is precisely
the graph-specific input in [a34's radial proof](../a34/blocks.md).

## Edge factors

Put $X_c=x/(x+c)$ and $Y_c=X_c(1-X_c)$. For an increasing edge
in row $i$ with $t=a_i$ at the lower end put
$e_j=1+\mathbf{1}_{j=i}$. By (76), after multiplying the forward
and reverse probabilities and discarding positive constants,
$$
 J_e^2\ \propto\
 \frac{(x+t)\prod_{j<p}(x+t+b_j)^2}
      {\prod_{j\le p}(x+t+a_j)(x+t+a_j+e_j)}.
$$
This follows by factoring all differences of squares, since their
difference factors are independent of $x$. Consequently
$$
 L=(\log J_e)'=
 \tfrac12 X_t+\sum_{j<p} X_{t+b_j}
 -\sum_{j\le p}\tfrac12(X_{t+a_j}+X_{t+a_j+e_j})
$$
where derivatives are with respect to $z$. All $X$'s lie in $[2/3,1]$.
Pair $b_j$ with $a_{j+1}$ and $a_{j+1}+e_{j+1}$ to bound the positive
sum by the last $p-1$ terms of the negative sum, by convexity and
monotonicity in the subscript. Thus $L\le1/2-2/3$.

Conversely, pair $b_j$ with $a_j$ and $a_j+e_j$, then $t$ with
$t+a_p$. This expresses $L+1/2$ as a nonnegative combination of
$X_c-X_d$ with $c\le d$ and $1-X_f$. Each such term has derivative
at most $-1/3$ times itself. Therefore
$0\le L+1/2\le1/3$ and $L'+(L+1/2)^2\le0$, proving the concavity
claim edge by edge.

## Dimension factors

Up to constants independent of $x$, the factored dimension formula
in [a35's notes](../a35/README.md) reads
$$
 D_u\ \propto\
 \prod_{i=1}^{p}
 \frac{\prod_{j=i}^p(x+a_i+a_j)\prod_{c=0}^{a_i-1}(x+c)}
      {\prod_{c=0}^{2(p-i)}(x+c)}.
$$
Indeed, for $q=p-i$ the harmonic binomial contributes the rising
product beginning at $x+2q$ of length $u_i$ and the correction
denominators contribute the rising product beginning at $x+a_i$
of length $q$. Both products end at the same shift. The harmonic
prefactor gives $(x+2a_i)/(x+2q)$.
For $d$ replace $p,x,a_i$ by $p-1,x+1,b_i-1$.

After cancellation in $D_u/d$ the last ambient row contributes
$H_{x+2}(u_p)$, log convex in $z$. For each earlier row $i$ with
$q=p-i$ the factors are
$$
 \prod_{c=b_i}^{a_i-1}(x+c)\ \cdot\
 \frac{\prod_{j=i}^{p}(x+a_i+a_j)}
      {(x+2q)\prod_{j=i}^{p-1}(x+b_i+b_j-1)} .
$$
Only the fraction needs attention. Its log second derivative is
$$
 Y_{a_i+a_p}-Y_{2q}+
 \sum_{j=i}^{p-1}(Y_{a_i+a_j}-Y_{b_i+b_j-1}).
$$
Regarded as a function of its subscript $c$,
$Y_c=xc/(x+c)^2$ is increasing and concave on $[0,x/2]$, which
contains all these subscripts. If $a_i\ge2q$, nonnegativity follows
termwise. Otherwise put $a_i=q+r$ with $0\le r<q$ and
write $\Delta Y_c=Y_c-Y_{c-1}$. Each difference in the sum is at
least $\Delta Y_{a_i+a_j}\ge\Delta Y_{2a_i-(j-i)}$ by interlacing
and concavity. Summing yields the lower bound
$$
 Y_{a_i}-Y_{2q}+Y_{2a_i}-Y_{a_i+r}.
$$
It is nonnegative because the interval $[2q,2a_i]$ has length $2r$
and $[a_i,a_i+r]$ has length $r$. On both intervals,
$0\le c\le4q\le x/6$ and
$$
 \frac1{2x}\le \frac{dY_c}{dc}=\frac{x(x-c)}{(x+c)^3}\le\frac1x.
$$
Thus the dimension ratio is log convex in $z$. The log-sum
argument for the total cost is unchanged.
