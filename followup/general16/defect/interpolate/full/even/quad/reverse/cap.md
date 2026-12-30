# A sharp cap test by a variance bound

05:30 UTC. In the complementary bands suppose a given star has no five mutually touching neighbors in any cap. For each vector $u$, the cap consists of $v_i$ with $u\cdot v_i=-3-s_i$, $0\le s_i\le1$. Let $m$ be its size, $L=\sum s_i$, $W=\sum s_i^2$. Pairwise products are at most two. Cauchy gives $m\le8$ and $L\le\sqrt{8m(m+1)}-3m$. In fact
\[
   W\le\min(L^2,(8-m-6L+L^2)/(m+1)).
\]
To see this take $t_i=3+s_i$ and weights $w_i=t_i-\sum t_j/(m+1)>0$. The norm of their weighted sum squared is bounded above by twice $\sum t_i w_i$ using the Gram matrix of a contact simplex. Projection on $u$ gives the bound.

Use $R(x)=(x-1)(x+39/5)x(x^2-1)(x^2-4)$, with positive coefficients in all zonal degrees 0 to 7, constant $136/15$. Its terms away from the cap and diagonal are nonpositive. We have $R(-4)=13680$ and
\[
 R(-3-s)\le2304+5357s+6100s^2 .
\]
Thus for $2\le m\le4$ the cap sum is below 13421 by evaluating two convex quadratics at endpoints and the switching point in $L$. For $m=1$ the maximum is attained only by the opposite. If $m\ge5$ and two cap points are not in contact, their product is at most one. Each such pair saves eight under the square root in the bound on $L$. Thus $m\ge7$ forces a clique, $m=6$ has at most one missing edge so still contains a five-clique, and at $m=5$ a missing edge gives $L<0.232$, sufficient for a strict margin. This proves the proposed bound of 4320 and forces an integral antipodal 7-design at equality. A radius-only condition that implies the cap test forbids squared lengths from 14 through $8+2\sqrt{48/5}$, about 14.197.
