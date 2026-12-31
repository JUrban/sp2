# Quadratic phase on an opposite pair

Let $P$ satisfy one of the band rules and translate as needed. Fix an even unimodular lattice $L$. Let $A$ be the mass on $L$, and for each root $r$ in $L$ let $P_r$ be the mass of $x\in P\cap L$ with $x+2r\in P$. All are taken along one sequence of expanding balls.

For $y$ with $4y\cdot r$ odd, the two phase entries
$$\exp(\pi i|x-y|^2/2),\quad\exp(\pi i|x+2r-y|^2/2)$$
have ratio $\pm i$ depending on $y$ only. Their imaginary parts have the same weak sign, so the sum of those parts has magnitude at least one. On half-integral squared distances it is one for integral distances, $\sqrt2$ otherwise. By the [phase operator bound](../../phase/phase.pdf), if $D_r$ is the mass of such $y$, then
$$
                     P_r D_r\le2.
$$
In detail one uses the first matrix with column multiplier $1+\exp(-2\pi i r\cdot y)$, of magnitude $\sqrt2$. For arbitrary real sites one obtains
$$
 P_r\int_{y\in P,\ r\cdot y\notin \frac12+\mathbb Z}\sin^2(\pi r\cdot y)\,dm(y)\le1
$$
with $dm$ denoting mass averages. In the summand, for phases differing by $\theta= -2\pi r\cdot y$ the sum of absolute imaginary parts is at least $|\sin\theta|$, and division by $|1+e^{i\theta}|$ gives $|\sin(\theta/2)|$. Choose the column weights accordingly, so the multipliers on the original phase matrix have absolute values at most one.

If $D_r$ contains even one witness (possibly of zero mass), a run of successive occupied sites in steps $2r$ has length at most three. Thus the loss of opposite pairs on that direction is at least
$$
               A-P_r\ge\max(A/3,A-2/D_r).
$$
A single character on root directions can charge half this loss at vacancies, and all directions can charge one third. This may couple the density of exterior sites directly to the degree of disruption on the interior. On the half-integral grids, after two selections all $4y$ lie in $L$ and the binary reductions split the exterior into characters. Need to combine the costs with the two price estimates.
