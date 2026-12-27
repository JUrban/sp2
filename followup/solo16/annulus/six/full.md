# Contacts between points on the second shell

A preliminary proof for the case of 4320 contacts. See the [earlier lemma](../ten/ten.pdf). We use only its contact bound and elementary frame facts. No assumption of periodicity.

Assume that centers have mutual squared distances in $\{4,6,8,10\}\cup[12,\infty)$. At zero let $S,T$ denote the steps of squared lengths 4,6 respectively. Suppose $|S|=4320$ and put $m=|T|$. Write $Z$ for the number of ordered pairs in $T$ at squared distance four, i.e. product four. I get
\[
  Z\ \ge\ 480\,m^2/61440-102m
       \ \ge\ 378m+480(m-61440).
\]
The rightmost bound is the tangent at the Barnes–Wall count. This coefficient 480 is useful in combining with a different estimate at the other centers. The local statement by itself gives a lower bound for $Z$, not an upper bound for $m$.

## Dual classes

The paired integral set $S$ forms a spherical 7-design and $L=\mathbb Z S$ is even of full rank. Write $X$ for one representative per contact line. For squared length $q$ of an arbitrary $w$ the sums of powers $2,4,6$ of the products with $X$ are $540q,360q^2,360q^3$ respectively. Let $Q(x)=x^2(x^2-1)(x^2-4)$. If $w\in L^*$ then
\[
     q(q-2)(q-3)=\sum_{s\in X}Q(s\cdot w)/360
\]
is integral because $Q(j)=360(\binom{j+3}6+\binom{j+2}6)$. As $q$ is rational it is an integer. Also $q=1$ is impossible since the fourth moment would be smaller than the second. Hence $2L^*\subset L$ by polarization.

On $L^*/L$ the squared length modulo two is a nonsingular binary quadratic form with polar pairing $2u\cdot v\bmod 2$. Its dimension is $2k$ and it is split, because there is an even unimodular lattice $M$ containing $L$, by the frame and binary code argument of the earlier lemma. Indeed $M/L$ is totally singular of size the square root of the group order. In each nonzero class a shortest representative has absolute products at most two with $S$ and hence $q<4$ by the sixth and fourth moments. Equality at four would require all products $0,\pm2$, inconsistent with the second moment. So the nonzero singular classes all contain roots (squared length two).

Write $n=(2^k-1)(2^{k-1}+1)$ for the number of nonzero singular classes and $d=2^{2k-2}$ for the number of these pairing to one with any given one, for $k\ge1$. For example write the form as $x\cdot y$ on two binary $k$-spaces, and count by fixing $x$. To count the second set take the specified class as first basis vector of the first factor, which is possible by splitting off a hyperbolic plane. Alternatively the character sum of $(-1)^{q(x)}$ is $2^k$, unchanged after adding the polar pairing with a singular vector by translation.

## Root lines

Each root $r\in L^*$ belongs to a frame of 16 root lines in its own class, obtained from the 30 contact steps with product two with $r$. The other axes $r_i$ satisfy $r\pm r_i\in S$, as proved in the earlier lemma. The relation is symmetric, so the uniform distribution on the root lines in that class is the average of the uniform distributions on these frames. Indeed every line occurs in 16 of the frames indexed by their chosen first line.

The number $R$ of root lines in each nonzero singular class is exactly $256/2^k$. To see this, choose a frame from such a class $\alpha$, and an even unimodular extension of $L+\mathbb Zr$ obtained by extending the code in this frame, as before. In the frame coordinates there are 240 root lines, the 16 axes and eight lines on each of 28 tetrads. The tetrad count follows from the second moment of the weights of the self-dual code as in the final section of the earlier lemma. On tetrads changing the sign in one specified support position adds $\alpha$ in the quotient. Thus the numbers of lines in $\alpha$ and in the zero class on the tetrads are equal. The former class has 16 extra lines from the frame, so all nonzero singular classes have the same count $R$, the zero class having $R-16$. Summing in one unimodular extension gives $240=2^kR-16$. In particular $k\le4$.

## Half-integral products on the second shell

By the distance rule and pairing of $S$, every $u\in T$ has integer products of absolute value at most three with $S$. Thus $T\subset L^*$. Distinct vectors in $T$ have products in $\{-6,-5,-4,\ldots,4\}$ or in $\{-4.5,-3.5,-2.5,-1.5,-.5\}$. In fact nonintegral products are negative by the distance restriction, and $-5.5$ would give squared length one in $L^*$ by addition. Denote the number of ordered pairs of nonintegral product by $W$.

Use normalized Gegenbauer polynomials $P_i$ in dimension sixteen, and write $e_i(w)$ for unit feature vectors with product $P_i$ of the angular cosine. Write $M_i=\sum_{u\in T} e_i(u)$ and $S_i=\sum_{s\in S}e_i(s)$. We claim
\[
 W\le 164000\left(.044\|M_4\|^2+.152\|M_6\|^2\right).
\]
For $k=0$ this is immediate. Otherwise let $b$ count $u\in T$ in nonzero classes. Then $W\le b^2$.

Let $\alpha$ run over nonzero singular classes. On the axes of a root frame in $\alpha$ the products with a fixed $u\in T$ are all integral or all half-odd-integral, with sum of squares 12. For the frame based at any given root $r$ the sum of the absolute values at $r$ and at any other axis is at most three. In the integral case a product of absolute value three would force all others zero, impossible. In the fractional case a product of absolute value $5/2$ would give a sum of squares at most ten, again impossible. This argument applies to each root by taking it first. Therefore in the integral case $Q$ vanishes on the 16 products, and in the fractional case exactly four have absolute value $3/2$, the others $1/2$, and the sum of $Q$ is $-45/4$.

For $i=4,6$ set $V_i=(16/R)\sum_\alpha\sum_{r\in\alpha} e_i(r)$ with the inner sum over root lines. In the expansion $Q(\sqrt{12}\,z)=\sum q_i P_i(z)$ the constant is zero and degree two cancels in each frame. The remaining coefficients are $q_4=255,\ q_6=8721/11$. Hence
\[
    -(45/4)db=\sum_{i=4,6} q_i V_i\cdot M_i .
\]
For distinct classes pairing to one every interclass root product has absolute value $1/2$, using the exclusion of norm one. For classes pairing to zero, distinct root lines have absolute product zero or one. Against any root, the sum of squared products over a class is $R/4$ by averaging frames. Within a class the identical line accounts for four of that sum. Define
\[
 A_i=16+240P_i(0),\quad B_i=64P_i(1/2)+192P_i(0),\quad C_i=256P_i(1/4).
\]
Thus $\|V_i\|^2=n(16(A_i-B_i)/R+(n-d)B_i+dC_i)$. For $k=1,2,3,4$ the respective upper bounds on
\[
  \frac{q_4^2\|V_4\|^2/.044+q_6^2\|V_6\|^2/.152}{(45d/4)^2}
\]
are $163091,72884,22689,0$. Cauchy–Schwarz proves the claim.
## The angular inequality

Take
\[
  H(t)=\frac{3t-1}{1122}\binom{t+6}{10},
  \qquad H(6z)=\sum_{j=0}^{11} h_j P_j(z).
\]
Thus $H(6)=1,\ H(4)=1/102$ and $H$ is zero on integers from $-6$ through $3$. At the five possible fractional products it is less than $.0000056$. The coefficients are all positive, with $h_4>.044,\ h_6>.152$. For $j=8,10$ put
\[
 a_j=\frac{S_j\cdot M_j}{m},\qquad b_j=\|S_j\|^2
\]
when $m>0$. These numbers are fixed by the contact moments. The multiplicities of absolute product $0,1,2,3,4$ on the $2160$ contact lines against a contact are $(855,1024,280,0,1)$, and against a vector of $T$ are $(630,1080,378,72,0)$. Thus $a_j$ is twice the second row summed against $P_j(t/\sqrt{24})$ and $b_j$ is $8640$ times the first row summed against $P_j(t/4)$. Both $b_j>0$, and one obtains
\[
     h_0+\sum_{j=8,10} h_j a_j^2/b_j=1/13056.
\]
Using projection onto $S_j$ in the two degrees gives
\[
 m+Z/102+.0000056 W
 \ \ge\ \sum_{u,v\in T}H(u\cdot v)
 \ \ge\ m^2/13056+.044\|M_4\|^2+.152\|M_6\|^2.
\]
Since $.0000056\cdot164000<1$ the desired inequality follows. The case $m=0$ is immediate.

## Why this tangent

Use $C$ for the ordered pairs in $S$ of product one, $B$ for the pairs in $S\times T$ of product three, and $A$ for the pairs there of product two. At every full contact set $C=72\cdot61440,\ B=72m,\ A=378m$. Whenever $l\ge0$ and $1+72k=480l$ the result above gives
\[
      m-61440\le k(C-B)+l(Z-A).
\]
Both differences sum to zero over all centers in any finite or periodic packing by changing which center of a triangle is counted first. The next goal is an inequality at centers with fewer contacts, with the same $k,l$ and an additional term $q(4320-|S|)$ on the right, with $q$ small enough to use the next modular Fourier pair.
