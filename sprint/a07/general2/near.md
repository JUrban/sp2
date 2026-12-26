# The close-pair case for the ordinary planar cell

Assume the setup of [the far case](far.md), now with two nearest projected neighbors $q,r$ at distances $g\le t$ from $p$, where
$$
 g+t\le9011/8192<1.10.
$$
Both distances lie in $[1/2,0.6]$. The anchors $q,r$ have the translation lattice at $p$ and their mutual planar distance is at least one. Use the smaller angle $\omega$ at $p$ between the anchors. Thus $\cos\omega\le-13/20$, since $\cos\omega\le((g+t)^2-1)/(2gt)-1$ and at fixed sum $g+t$ the product is minimized at $g=1/2$. We establish an ordinary cell area of at least $0.49545455>109/220$ inside a disk of radius $9011/16384$.

## Near opposite half shifts

Take the shift at $p$ as zero in the common frame. Write $a_i$ for the absolute coordinate rounding errors of $q$, and $e_i=1/2-a_i$. The rounding sum is at least $4-2g^2$, hence $\sum e_i\le2g^2-1/2\le0.22$. Put $z=\|e\|_2$. Rounding with a possible parity correction gives
$$
 g^2-1/4\ge\sum e_i-z^2-2\min e_i\ge z-z^2.
$$
The second step follows by subtracting $\min e_i$ from every coordinate and using $\sqrt7\le5$. Since $z\le0.22$,
$$
 z\le\tau(g)=1/2-\sqrt{1/2-g^2}.
$$
Thus the shift of $q$ is within $\tau(g)$ of an all-half-integral vector, and likewise for $r$. The two approximating vectors represent opposite classes modulo $D_7$. Indeed otherwise $(g+t)^2+(\tau(g)+\tau(t))^2\ge2$, impossible even at the upper bounds just given.

Let $e$ bound the distance of the shift difference $q-r$ to the odd integer coset. Use both the sum of their $\tau$ bounds and the [odd-coset estimate](far.md) using the maximum angle allowed between them. The corresponding rounding sum has upper bound $7-A(g_+)-A(t_+)$ by [the improved ordinary sums](far.md) with upper endpoints $g_+,t_+$. In particular the perturbations of the two half shifts have Euclidean distance at most $e$. Indeed their difference has norm at most $\tau(g)+\tau(t)\le0.26<1/\sqrt2$, so it realizes the distance to the odd coset.

Consider any further site at radius $x$ from $p$ through $9011/8192$. Choose a representative internal point and sort its absolute rounding errors as $M=a_1\ge\dots\ge a_7=m$. Write $S=\sum a_i$, $Q=\sum a_i^2$. If the translation lattice differs, choose the point with $M\ge1/4$, allowing closure modulo $D_7$. This is possible since at least one coordinate varies modulo one by [the dual axis test](../../../geometry/rotated-d8.md), and a translate of a nontrivial closed subgroup of the circle reaches rounding error at least $1/4$.

* In class $H$, $M\le1/8$. The rounding is odd since $Q\le7/64<2-x^2$. Thus $x^2\ge1+2M-7M^2\ge1$. With upper radius $X$ bound $M$ by $1/8$ and also by $(1-\sqrt{8-7X^2})/7$ when real. The distance to the odd coset is at most $\sqrt7 M$.
* In class $O$, $M>1/8$. The squared distance to either integer coset is at most $J=1-2M+Q$. We next give two lower bounds for $x$ and a stronger upper bound on $J$.

## A finite envelope for O

The squared internal distances of the representative to the two **approximating** half shifts are
$$
 7/4-S+Q,\qquad 7/4-S+Q+2m
$$
in some order. Suppose $x\in[l,X]$. Let $G$ denote the actual radius of an anchor in its interval, $G_+$ the upper endpoint, and $c$ a lower bound on the cosine of its angular distance to the site. Put
$$
 u=\max(G^2-2G x c),\qquad
 B=\tau(G_+),\qquad F=\min(B,e+\tau(G'_+)),
$$
where $G'_+$ is the upper radius for the other anchor. Thus $F$ bounds the norm of the perturbation. The maximum uses the two interval endpoints for $G$ and $l$ or $X$ for $x$ according to the sign of $c$. The squared planar gap is at most $x^2+u$. The squared internal distance to this approximating shift is therefore at least
$$
 2-x^2-u-\min\{2B+B^2,\ 2.65F+F^2,\ 2F\sqrt{[2-l^2-u]_+}\}.
$$
For the first error term take a shortest representative to the approximating shift. Its entries have magnitude $1/2-a_i$, with possibly one changed to $1/2+m$ to correct parity. The absolute perturbations $f_i$ of the half shift satisfy $\sum f_i-2\min f_i\le G^2-1/4+\tau(G)^2=\tau(G)\le B$ by the near-half estimate above. Thus $\min f_i\le B/5$ and $\sum f_i\le 7B/5$. The increase in the squared norm is at most
$$
 B^2+(1-2m)\sum f_i+4m\max f_i
 \le B^2+((1-2m)7/5+4m)B
 \le B^2+2B.
$$
For the second error term use the $D_7$ covering radius $\sqrt{7/4}$, and for the third apply the triangle inequality to the lower bound $\sqrt{[2-x^2-u]_+}$ at the actual shift.

For each anchor form $u-1/4$ plus this error term. Take upper bounds $U,V$ on the results and sort with $U\le V$. The larger internal distance can be assigned to the more restrictive bound. Consequently
$$
 x^2\ge \min_{1/2\ge a_1\ge\dots\ge a_7\ge0,\ a_1\ge1/8}
 \left(\max(1+2M,S-2m-U,S-V)-Q\right).
$$
The first entry of the maximum comes from $p$. Also
$$
 J\le\min(7/4,\max(1,X^2+V)).
$$
Indeed when $J>1$ the rounding estimate gives $J\le S/2\le S-Q$ and $S-Q\le x^2+V$.

[envelope.hpp](envelope.hpp) computes the minimum by splitting at $m=(V-U)/2$, keeping only applicable pieces. On either piece it remains to minimize the maximum of two affine forms minus $Q$. For $m$ in a prescribed interval the vertices of the sorted polytope occur at either endpoint of this interval or the all-equal vertex $m=M=1/8$. At each endpoint $M$ is $1/2$ or $\max(m,1/8)$, with all entries either $m$ or $M$. Indeed any other block of equal entries can vary freely until meeting another block or a bound. Also a free lower endpoint block can vary unless all entries equal $1/8$. Subdividing by equality of the two affine forms adds only intersections with edges. Enumerate crossings on all vertex pairs, harmlessly including nonedges. On each resulting part the objective is concave, so checking the vertices suffices.

Denote the computed lower envelope by $\Psi(U,V)$. It can also bound $J$ from above. For a trial upper bound $T$ on $J$, set $Y=2-T$, $d=X^2-Y$. If $J\ge T$, then $1+2M-Q\le Y$. The other two entries minus $Q$ are at most $X^2$, hence
$$
 Y\ge\Psi(U+d,V+d).
$$
Failure of this test certifies $J<T$. The checker uses bisection on trial values and only reduces the upper bound on a valid certificate.

## A second radial exclusion

For each comparison from a site of class $O$ at radius at most $X$ to an anchor of radius at most $G_+$, the sum of absolute coordinate rounding errors is at most $7-A(X)-A(G_+)$ by [the ordinary rounding sums](far.md) and the circle triangle inequality. For $X>1$ set $A(X)=E(X)$ from [the long-radius argument](sums.md). Here $M>1/8$ relative to $p$, as required there. Skip the following test unless both sum bounds are strictly below two.

With these sum bounds both planar gaps to the anchors must have squares at least one. If $a,b'$ are upper bounds for those squares, and $w_q,w_r$ the corresponding upper bounds on odd-coset norms, require
$$
 b'+(w_q+e)^2\ge2,\qquad a+(w_r+e)^2\ge2.
$$
Here $e$ bounds the odd-coset norm of the difference of the two anchors themselves. The inequalities follow by subtracting odd approximations. Upper endpoints for the two radii are valid in the cosine law as in [the far calculation](far.md), since $X^2-G^2<1$ and each relevant squared gap is at least one. This test is implemented in [short.hpp](short.hpp).

## Sector areas and the finite calculation

See [the sector calculation](cells.md) for the remaining proof.
