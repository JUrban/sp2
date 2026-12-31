# Draft route for all prime denominators

Assume common prime odd denominator $p$ of squared distances under either sign rule and mass $P_0>T=15.999$. Need to force all integral, hence sharp. Use [the phase estimates](../rectangles.pdf). In the odd quadratic space $G=M/(M\cap\frac12 M^*)$ choose any affine maximal totally singular flat of largest mass, translate to a linear $S$ in coordinates based at an actual site. Let $s=|S|$, $h=|G|/s^2\in\{1,p,p^2\}$. Every compatible set of labels extends to such a flat by polarization and the usual hyperbolic splitting. Its full preimage $N$ has $V^2=256^2 h J/H^2=4^z n$ with $u$ the odd part of $J$, $n=hu$ or $2hu$. Put $X=P\cap N$ of mass $F$, $Y$ the exterior of mass $D$. By [the large subset theorem](../../anchor/large.pdf) and the large labels,
$$
  T-4.494/\sqrt u<F<15.9,\qquad D>T-F.
$$

## Incidence estimate

Take a maximal extension $B$ of $N$ of two-power index with integral squared lengths. It exists since $\sqrt2 B$ is even integral. Let $e=v_2(\det(\sqrt2 B))$ and $b$ the radical dimension of $2x\cdot y\bmod2$ on $B/2B$. Then $e\ge b$ and $b=0$ or 2. Indeed on the radical $|x|^2\bmod4$ is defined and has no nonzero zero, by maximality using $x/2$. Its even-valued part is codimension at most one with anisotropic quadratic form $|x|^2/2\bmod2$, dimension at most two. The radical dimension is even. Each projection on the nonsingular quotient has available mass $2^{b-e/2}/\sqrt{hu}\le A=2/\sqrt n$. For $n=1$ take $B=U/\sqrt2$ by the unimodular embedding and $A=1$.

Project all sites by $px$ in the binary quotient. Each odd label has available mass at most $A/s$ per projection, as $M\cap B=N$, $N\cap pB=pN$, the zero-label lattice $N_0$ extends to $N_0+pB$ of index $s$ in $B$. Each exterior label $y$ sees integer squared distances on an empty set or a hyperplane $H_y$ of $S$. For a fixed hyperplane $H$, its exterior has at most $h(1-1/p)s$ labels. In fact translate a point of $H$ to zero and reduce by its direction. In $H^\perp/H$ there is a hyperbolic plane and an anisotropic part of size $h$. The exterior is on $h$ singular lines disjoint outside zero, each contributing at most $(1-1/p)s$ labels, each line together with $H$ integral. Hence $D_H\le h(F-F_H)$.

Whenever $X_I$ on labels $I$ in $S$ is wholly incompatible with $Y'$ and their binary dimensions are $a,d$, the [planes proof](../planes/planes.pdf) gives $F_I\le (A|I|/s)(1+2^{a-d})/2$. On one binary projection of $Y'$ the mass is at most $Aw2^{-a}/s$ with $w$ an upper bound on the number of exterior odd labels available, by the reverse shift. It is also at most $A c\sqrt h 2^{-a}$ where $c=1,\sqrt p,(p+1)/(p-1)$ respectively for $h=1,p,p^2$. To see this subdivide that projection into the $2^b$ full projections of $px$ modulo $2B$. Each has available mass per odd label smaller by that factor. Apply [the ratio theorem](ratios.pdf) to the labels on each full projection, since $p|x-y|^2$ is divisible by four there. Use the split bound in type one, add a line to the quadratic space to make it split in odd dimension, use the nonsplit bound for $h=p^2$. The exterior bounds work if each odd label sees a possibly different incompatible row part of dimension at least $a$.

For a single label $i$ let $v_i=s F_i/A$. Then $(v_i-1/2)_+ D_{\not\sim i}\le A c\sqrt h/2$ by multiplying the two bounds. Summing on any $I\subseteq S$ gives
$$
  \sum_y D_y \left(F_{I\setminus H_y}-A |I\setminus H_y|/(2s)\right)
     \le C |I|/s,\qquad C=A^2 c\sqrt h/2 .
$$
Here $D_y$ means the mass of one exterior odd label. Also if $F-F_H>AR(1+2^{j-1})/2$ for $R=1-1/p$ and $j\ge1$ then $D_H\le A R h 2^{-j}$. Always $D_H\le A R h$ by using the earlier $h(F-F_H)$ in the remaining range.

## Off the two grids

For $n>1$ use the odd-saturated determinant estimate from [planes](../planes/planes.pdf), without clipping at 10. Write $B(n)$ for that upper bound, using $a\ge32$ tail $51/4$ before division by $\sqrt n$. Then $F\le B(n)$, $F_H\le B(np^2)$ and $F_{H\cap H'}\le B(np^4)$ for distinct hyperplanes. At $h=n=9$ the effective exponent zero in $B(n)$ is impossible. The even lattice in the accepted comparison would have determinant 9, and be a sublattice of $N$ of two-power index. Its discriminant would be anisotropic of order 9 by mapping $S^\perp/S$ into the discriminant by multiplication by a sufficiently large power of two, since $2y\in N^*$ for such a lift. Impossible by the even lattice Gauss sum in rank sixteen, which is positive while an anisotropic binary form over $\mathbb F_3$ gives negative three.

Use incidence on $S$ and also the old Parseval bound to force some nonempty $H$ of
$$
 F_H\ge F-A/2-\min(C,6/(u\sqrt h))/(T-F).
$$
For an interval $[a,b]$ of $F$, use $a$ before the subtraction and $b$ for $T-F$. If that lower bound is $L$, incidence on $H$ gives
$$
 D-D_H\le (C/p)/(L-B(np^4)-A/(2p))
$$
when the denominator is positive. Add the above binary bound on $D_H$ using $F-F_H\ge a-B(np^2)$. The floating test in the working directory passed all cases. For $p\ge563$ one has $h=1$, $n\le562$, and the saturated layer bounds are tiny by $260.75/(p\sqrt n)$.

## On the two grids

Here $n=h=u=A=1$, $C=1/2$. Every exterior label sees one hyperplane, so
$$
 F_H\ge F-R/2-1/(2(T-F))
$$
for a heaviest such hyperplane. Each row flat of codimension $j$ has odd index $p^j$ in $B$. In the grid argument the rejected mass on it is at most $19/(4p^j)$ using the global binary order. The accepted label lattice $L$ is even unimodular. The normals on $L/pL$ are mutually orthogonal and singular, represented by $2py$ from the exterior points since $2B\subseteq L\subset B$ and $p|y|^2,2py\cdot y'$ are integral. Restriction retains the full rank by the power-of-two indices.

* Use the grid layer bound from planes for a hyperplane. For $p\ge7$, $F_H\le10.1$, already impossible by concavity at $F=11.5,15.9$.
* For five take $F_H<11.2$, $F_{H\cap H'}\le260.75/25=10.43$. For three use $F_H\le12.25$, from the isotropic ternary root cap $32/3$ plus $19/12$. The proof in [thirds](../../three/thirds.pdf) gives detected counts $\le324$ with the $32/3$ cap when 324, and ordinary root count suffices below. In codimensions two and three the accepted lattice layer has at least $480-4\cdot324/3=48$ and $480-13\cdot324/9=12$ roots respectively by summing over projective directions. This gives layer bounds $(256/3+19/4)/9<10.011$ and $(128+19/4)/27<4.917$, since the first forces an $A_2$.
* If $F\le13$, then $F_H>10.9$. Incidence on it bounds $D-D_H$ by $1/(2p(F_H-B_2-1/(2p)))$ where $B_2$ is the relevant second cap. Add $D_H\le R$ to contradict $D>2.999$. For $13\le F\le15.8$ the hyperplane cap directly suffices by concavity. Thus $F>15.8$.
* At five, $F_H>10.34$. The second cap improves to $(192+19/4)/25=7.87$ because some odd pair occurs on $X$ by the [anchor theorem](../../anchor/anchor.pdf). Thus some binary label is outside the accepted eight-space. It sees half of its labels, each of occupied fraction at most one half even on the odd layer. Incidence on $H$ and $D_H\le R/16$ give $D<.099$.
* At three, $F_H>10.51$. Each $D_H\le1/24$ since $F-F_H>3$. Thus incidence on $H$ gives another hyperplane with intersection $T_0$ of mass above $10.51-1/6-1/(6(.099-1/24))>7.43$. Incidence on $T_0$ bounds the mass of the exterior outside the four hyperplane groups through $T_0$ by $1/(18(F_{T_0}-4.917-1/18))$.
* The four row parts $H_i\setminus T_0$ off that intersection each have size $2s/9$ and partition the remaining row. Each is incompatible with the other three exterior groups. If one has mass above $17/9$ its three opposite groups have total mass at most $1/32$, so all four at most $1/32+1/24$, enough. Otherwise $F_{T_0}>15.8-4\cdot17/9>8.24$ and at least three parts have mass above one since $10.011+2+2\cdot17/9<15.8$. Use the three-flat argument from planes with dimension difference four and constants 1 total, $2/3$ per group. With three tied row dimensions $a$ the bound is $1/16$ if the exterior span has dimension at most $a-4$, and otherwise $3(2/3)/32+1/64=5/64$ by independence on disjoint supports. A unique smallest dimension gives $1/32+(2/3)/16$. With two tied at the minimum and one larger, the two flats omitting the first two have dimension at most $a-4$. Either one contains all or they intersect in dimension at most $a-5$, giving $2(2/3)/32+1/32$ by using the larger rank against each of the first two groups. Thus always at most $5/64$. Adding the bound for exterior apart from the four gives $D<.099$.
