# Half-integral products in the complementary bands

05:58 UTC. Work locally on a contact sphere. All integer squared distances allowed by the complementary bands give products
\[
             -4,-7/2,-3,-2,-3/2,-1,0,1/2,1,2.
\]
Let $S$ have size $n$, $M=\mathbb Z S$, $V=M/2M$. The form $2u\cdot v\bmod2$ has rank $r\le16$, radical $R$, and a symplectic quotient. Call the images in $V$ lifts, the images in the quotient labels. All nonintegral products are congruent to $1/2\bmod 2$. The odd-degree polynomial
\[
      (t-103/39)(t+3)(t+2)(t+1)t(t-1)(t-2)
\]
has constant term $56/117$, positive coefficients in degrees 1 through 7 except for zero in degree 5, and values at $4,-4,-7/2,-3/2,1/2$ of $89040/13,-62160/13,-1659735/1664,-33915/1664,-17535/1664$. All other permitted values vanish. Thus if $n\ge4320$ then the mean odd degree is at most $75776/167$ times the fraction of unpaired vectors. By the Walsh argument, with $k_c$ the label sizes,
\[
           2^{r/2}\sum k_c^2/n \ge n-2m\ge569888/167 .
\]
This needs almost-full lifts at high rank.

Suppose $M$ has no unit vector. Distinct lines in a lift are orthogonal since the half-differences and half-sums have integer squared norm at least two. For $k$ lines choose $x_i=2e_i$ in that lift, with the $e_i$ orthonormal. The $D_k$ lattice on these axes is contained in $M$. Its image in $V$ is totally isotropic of dimension at most $16-r/2$. Reducing $D_k\cap 2M$ modulo two in the integer coordinates gives a binary code of dimension $b$ with minimum weight at least eight, because a sign choice of the half-indicator is in $M$ (check the choice of sign). The image of $D_k$ has dimension at least $k-b$, including the nonzero class of $2e_i$. For $r=16$ the code bound gives $k\le9$. No paired lines are then possible, since a paired point has integral products with everything and a zero lift would give a unit. Thus $n\le3303$ by the polynomial, and for $r=14$ and the squared norm nonzero on the radical an analogous argument gives $n\le3538$ apart from the zero label which requires separate counting.

Further questions. On the radical the product modulo two is defined. The difference spaces on the radical of adjacent labels must be orthogonal under this second form, because the allowed half-integers are all congruent modulo two. For $r=14$ try bounding the number of large classes via these difference spaces. Also test the cost of unit vectors at a variety of projections. Preliminary Walsh relaxations with no arithmetic on the lifts leave a large gap.
