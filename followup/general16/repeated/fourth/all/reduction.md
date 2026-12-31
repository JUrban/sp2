# Arbitrary quarter squared distances

December 31, 22:36 UTC. Goal for the alternating sign is to extend [the two grids](../third/README.md) to all determinants. Suppose some odd quarter occurs, all distances squared are quarter-integral and we have mass at least 15.99. We can use [the four-fifths criterion](../../anchor/phase/quarter/README.md) on any even selection, giving $A<12.8$.

## Maximal lattices at the three stages

At stage $j=3,2,1$ take labels in a maximal even lattice $U_j$ containing the current sites scaled by $2^{j/2}$. Start by translating a site to zero and taking an even extension of $\sqrt8\,\mathbb Z(P-P)$, possible by polarization. At the next step include $\sqrt2 U_j$ as well as all rescaled accepted sites (translate an acceptance to zero). This is even integral because scaled accepted differences have squared norms divisible by four in $U_j$. Enlarge again maximally. This gives
$$
     2O\subset N,\qquad 2N\subset B,\qquad 2B\subset L,
$$
where $O=U_3/\sqrt8,N=U_2/2,B=U_1/\sqrt2,L=U_0$. Reverse inclusions are unnecessary. After translating to an actual final acceptance, the same statement holds on every site and label.

The determinants of these maximal lattices all have the same odd part $N_0$. Any odd prime in the index over $\sqrt2 U_j$ would give an element of order that prime, and on division by $\sqrt2$ an even extension of $U_j$, since the extra factors of two can be removed at odd denominator. Their valuations at two have constant parity. As in [the four-fifths proof](../../anchor/phase/quarter/anchor80.pdf) these valuations are $0,2,3$ with local Gram forms
$$
          G\perp 2H\perp 4K,
          \qquad (\dim H,\dim K)=(0,0),(2,0),(1,1)
$$
respectively. The blocks are nonsingular modulo two and $G$ is even. Work over the rationals of odd denominator, or on every finite quotient by a power of two using a basis there. Put $t=\dim H,f=\dim K$. Thus $f$ is common to all four lattices. If $N_0=1,f=0$ the first lattice is already even unimodular by the power of four embedding and maximality. If $N_0=1,f=1$ all four have determinant eight. The other cases have $N_0\ge3$.

## Labels and costs

Write $u=(x,y,z)$ in the three blocks, in the scaled variables. At the top and middle stages the quadratic label bit is $q=G(x,x)/2+H(y,y)\bmod2$. Use all three binary coordinates as labels at the top, just the first two in the middle. At the inner stage use the binary projection to $x$ and the bit $q$. Two labels conflict if the bit of their difference is one. Equivalently $2^{j-1}$ times squared distance is odd.

Use $k_i$ given by the rank of the differences to conflicting labels, with the following changes. At the top shift all differences by the characteristic vector of $K$. In the middle use that of $H$. Both shifts lie in the polar radical, and $q$ of the shift is zero except in the middle when $f=1$. At the inner stage use only differences of projections to $x$, unshifted. For a fixed label these still distinguish conflicting labels since their bits are determined by conflict.

The desired mass estimates are exponents $w_i$ with $b_i\le \mu 2^{-w_i}$ and $w_i+w_j\ge k_i+k_j$ on conflicts, allowing the latter to drop by one at the top for $t=2$. All $w_i$ integral. The scales from the outside inward are
$$
                 \mu,\ \mu,\ \mu/2^f,
               \qquad \mu=2^{f/2}/\sqrt{N_0}.
$$
Order by increasing $k_i+w_i$. In any assigned group at $i$, every member $j$ still satisfies $w_j\ge k_i$ by integrality. The half-count for every group after the first works with the shifted differences, by the polar pairing with a previous compatible acceptance. The first group takes at most three quarters when $q$ of the shift is zero and full quadratic labels are used, at most all otherwise. Thus the top and middle losses are at most
$$
            \mu(n/2+3/4),\qquad \mu(m/2+3/4+f/4).
$$
Use the actual ranks $n,m,h$ of linear parts on accepted sites. For inner prices the full edge inequality holds, with the first group allowed twice the ordinary cost. In reverse allow a charge $2x_i$ instead of $x_i$ at that scale for a constant-one test, which covers all the accepted mass by itself.
## Lift estimates

Notation below uses the bilinear form of each block, with $a,s$ the binary differences to a given conflicting label on $G,H$. Write $g=\dim G$.

* At the top, $t=0$ uses the paired first lifts of the [two-grid proof](../third/selections.pdf) unchanged, with all masses scaled by $1/\sqrt{N_0}$. For $t>0$ the last shifts $(8X,4Y,2Z)$ change squared distance modulo four by twice the product with the shifted difference indicated above. This costs $k_i$ bits. Between the coarse label and these shifts take first lifts changing by $(2a',0,0)$ and then second lifts by $(4X,2Y,0)$. Write $D_i$ for the direction span of first lifts in the first block and $d_i'=\dim(D_i+\langle a\rangle)$. A second difference changes squared distance by an integer of parity
$$
             \lambda(X,Y)=G(a,X)+H(s,Y)+H(Y,Y).
$$
  For this edge let $E_i$ be the span in $\mathbb F_2\oplus\mathbb F_2^t$ of the images $(\lambda,Y)$ of second differences within each first lift at $i$, over all first lifts. Then $E_i\perp E_j$ under $1\oplus H$ by taking the mixed difference of four cross distances. For fixed first lifts the two allowed residues differ by one, so the mixed difference modulo four is twice the product of the bits. This gives $e_i+e_j\le1+t$, writing $e_i=\dim E_i$. In one fiber of the image the difference has $Y=0$ and must annihilate $D_j+\langle a\rangle$ since its distance changes must be zero modulo four against all sites at $j$. Thus the fraction of second lifts is at most $2^{e_i-d_j'-t}$. Multiplying by the first fraction $2^{\dim D_i-g}$, the last $2^{-k_i}$ and ambient $2^{16}/\sqrt{\det U_3}$ gives $b_i\le 2^{-k_i+\dim D_i-d_j'+e_i-t/2}/\sqrt{N_0}$. Use the strongest cap on all incident edges. With the claimed scale, the edge deficit is at most $1-f$.

* In the middle, last shifts $(4X,2Y,0)$ again pay $k_i$ bits. The middle label has mass at most $2^{8-t/2}/\sqrt{N_0}$ before lift restrictions. In the first lifts use the span of within-label differences $(2X,0,Z)$ in binary coordinates $(X,Z)$, of codimension $l_i$. The change has parity $G(a,X)+K(Z,Z)$. The same mixed difference argument gives orthogonality under $G\oplus K$ modified by the square of this linear functional. This modified pairing has rank at least $g$, since the functional is isotropic when $f=0$ and the rank loss is at most one otherwise. Hence $l_i+l_j\ge g$ on conflicts. The cap $2^{8-t/2-k_i-l_i}/\sqrt{N_0}$ gives the claim.

* Inside, last shifts by $(2X,0,0)$ pay $k_i$ bits. If $H$ is odd, the extra bit in the label halves the ambient mass per $x$, giving $2^{t/2-1}/\sqrt{N_0}$ before the last shifts. This is the claimed inner scale. For $t=0$ the scale is immediate. If $t=2$ and $H$ is even, the mass per label starts at $2/\sqrt{N_0}$. The spans of differences in the $H$ block at conflicting labels are orthogonal under $H\bmod2$, by taking a mixed difference of four odd squared distances all equal modulo four. Thus the codimensions sum to at least two, as needed.

## Comparison

For $N_0>1$ it suffices to check final determinants 5, 12 and 24. Indeed the three types are $D=N_0$, $4N_0$, $8N_0$ respectively, with $D\equiv0,1\bmod4$, and all the mass and price inequalities below are monotone in $N_0$. Use the [general endpoint count](count.md) with $b\ge\max(n+m+h,3n-\lfloor\nu/2\rfloor,2m+n-\lfloor\nu/2\rfloor)$, $\nu=v_2(D)$. At every inner price prefix, the common zero set is empty or the avoidance equations prescribe independent characters, by testing their linear parts on $Z$. The mass at $Z$ is at most
$$
   \max\left(2\mu' x_j,\;\mu'\sum_{i=1}^j x_i
   +\frac{256}{\sqrt D}2^{-j}\eta_3(b-j)\right),
$$
with $\mu'=\mu/2^f$, for a sorted price list. The first term allows any representative constant one. At $j=h+1$ take the final term zero. Use all these bounds, the bound at $j=0$ and the cap $A<12.8$. Charge at most $\mu'\left(\sum 1/(4x_i)+1/(4x_1)\right)$ inside. Take lists padded and capped by 32, verifying the cap is harmless for each of the three base cases. The preliminary comparison gives total below 15.9 for all three. The case $N_0=1$, $D=8$ needs more.
