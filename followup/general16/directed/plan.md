# Directed angular comparisons

December 27, 22:51 UTC. Numerical plan to bring the [density result](../cone/cone.pdf) to the same cutoff as the contact result, possibly with improved stability. The separation is two and the proposed squared cutoff is 11.75. Everything below needs rounding, proofs and checks.

## 1. New degrees of freedom

Use the modular pair from the [four-distance paper](../../solo16/annulus/twelve/twelve.pdf) and retain the high angular comparison of the [paired paper](../../solo16/annulus/paired/paired.pdf) starting at a larger squared distance $L$, at most 22. For a low partner $y$ at non-even square $s\in[11.75,L)$ and each actual contact $v$, use
\[
  Q_s(2v\cdot y)+A_s(2v\cdot y)
\]
where $Q$ is even of degree six as in the [seven means comparison](../marks/marks.pdf) and $A$ is odd of degree seven. In the Blichfeldt argument one can use a convex combination of radii and $\lambda_j=Z_j(\sqrt{1-2/11.75})$. Use separate prices $k_e,k_o$ on even and odd harmonic errors. The low estimate takes the form
\[
 4320\sum F\ \le\ \sum(Q+A)+b\delta+k_e D_e+k_o(D-D_e)
\]
since all positive even coefficients of $R$ equal those of $R_e$. The high constant term and harmonic error can be reduced by restarting the half-ball integral at $\sqrt L$. Choose the table by simultaneous optimization on the angular test, the complete line test and the endpoint tests.

## 2. Interior and distant terms

Use one maximal progression of actual contacts and one fixed partner. At an interior site the two odd terms cancel exactly. Keep the low terms at the nearest site and its immediate neighbors, counting two copies as in the seven means comparison. At any distance at least two steps from a closest site, a low term must have square $s\ge19.75$ and inward argument $u\ge12$.

To check this, at an interior closest site of square $a$, both its adjacent squares are $a+4\pm b$ with $0\le b\le4$. Two consecutive even squares imply all squares on the progression are even. Hence the possibilities are $a=8$ with $b\le1/4$, $a=10$ with $b\le9/4$, or $a\ge11.75$. Use $a+16-2b$ for the lower bound. If the nearest site is an endpoint, write $a'$ for the next square. For $a<11.75$ one needs $a'\ge11.75$. Otherwise $a'\ge a$. The following square is $2a'+8-a$.

Require both
\[
 2Q_s(u),\, Q_s(u)+A_s(u)
   \le .55 H(s)W(u/(2\sqrt s))
              \qquad(19.75\le s\le L,\quad 12\le u\le4\sqrt s).
\]
Treat these distant terms by the same upper estimate as distant high sources. If no retained low term exists, a distant low term on that progression would have the two nearer sites even, a contradiction. High transfers can reach a low site at most two steps from the closest and start up to two steps further out. Thus include high charges out to index four. Use the complete line comparison for interior nearest sites as before, adjusting for these possible charges and for the change in $L$.

## 3. Paying for the endpoints

Take $E$ at one end and let $v$ be the inward step. When the closest site $E+iv$ is $i=0$ or $1$, put
\[
 a=|y-E-iv|^2,\quad b=|y-E-(i+1)v|^2,\quad u=a+4-b.
\]
Write $Q$ and $A$ as zero at inactive squares. The following are signed upper costs for the retained terms, before a small allowance for changing the root of the configuration.

* At $i=0$ keep $Q_a(u)+A_a(u)$ and add $2Q_b(8-u)$ if the next site is interior. If the next site is itself an endpoint, instead add $Q_b(8-u)+A_b(8-u)$.
* At $i=1$ the copy truncated at $E$ has $Q_a(u)+Q_b(8-u)$. Assign to it also $A_{2a+8-b}(8+u)$, the actual odd term at $E$. Use different copies if both ends are adjacent to the closest site. The remaining even contribution of $E$ is already counted.

A common upper bound by shifted spherical means pays for the maximum over cases. Additionally, on each shell $a=4,6,8,10$ at $i=0$ use an auxiliary polynomial in $u$ with a bound on its sum. If $(c_j)$ is a Delsarte polynomial for that shell normalized by $c_0=1$, the sum of $\sum d_j\sqrt{c_j}Z_j$ is at most $(\sum c_j)(d_0+\|d\|)/2$. Indeed the vector of sums of $\sqrt{c_j}Z_j$ has squared length at most $(\sum c_j)$ times its first coordinate, by zonal positivity. Require the auxiliary polynomial nonnegative at all allowed products, including pairs with no charge. Initial numerical costs with both odd and even parts and these four extra polynomials are about 0.13 per unpaired contact for $L=22$, excluding the high and distant terms. In the latter calculation five positions suffice if a low term two steps out is paid by its direct comparison and high sources beyond index three are reassigned carefully. Check the count explicitly. Using six is also a possibility.

Two numerical obstacles matter. The old table has a large positive spike at large absolute argument for $s$ near 14. In the complete-line tests some of its values at small arguments must be negative to pay for incoming transfers near 20 and 22. This motivates increasing $L$. Also, the endpoint table sees even squares both as omitted terms and as limits of active terms. A polynomial check must include both possibilities and any isolated cases.

## 4. A shell comparison with three sets

Use $U$ (unpaired contacts), $P$ (paired contacts) and $T$ (neighbors at squared length six) separately, with sizes written as a column $Y$. Use the four counts and two prices $\ell,\kappa=(480\ell-1)/72$ of the [segments paper](../../solo16/annulus/segments/segments.pdf). Try $\ell$ around $0.0006$. Let $B_j$ be the three by three coefficient matrices for normalized zonals. The row and column of $P$ in odd degrees are zero. Assume $B_j\succeq0$ for $j>0$, and $B_0+\sigma vv^\mathsf T\succeq0$ with $v=(1,1,0)^\mathsf T$, $\sigma=0.006$. Let $D$ here be the vector of diagonal values, adding the opposite value also for $P$. With $\nu=(0,4320,61440)^\mathsf T$ put
\[
  q=2B_0\nu-D,\qquad q_T=1,\qquad s=\nu^\mathsf T(D-B_0\nu).
\]
Then the second shell excess $|T|-61440$ is at most
\[
 s+q_P\delta+(q_P-q_U)|U|+\sigma\delta^2
       +\text{sum off the diagonal and paired opposites}.
\]
This follows by expanding the constant matrix about $\nu$. For a different expansion point $\nu=(u,4320-u,61440)$ add $u(q_U-q_P)$ to $s$. Bound the off-diagonal terms by the triangle corrections, with the remaining polynomial on $U\times U$ paid via projected kernels. Products involving $P$ need only even averages over both signs. The $P,T$ products are all integral by the short-distance rule.

This looks promising when $|U|$ is close to 4320. For the other cases it must be combined with a bound on the number of marked lines and recalculation for small deficits, including the case $\delta=1$. An estimate charging every possible mark to the root itself might suffice and avoid the cost of the perpendicular pairs.
