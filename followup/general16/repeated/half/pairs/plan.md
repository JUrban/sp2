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
## A cut across an integer subset

Write $X\subset B=U/\sqrt2$ with integral squared distances, $P=X\cup Y\cup Z$, where $2Y\subset B$ has a common reduction $c\bmod 2B$ with $c\ne0$. All $Y$ have the same neighbors in $X$ for fractional squared distance, of total mass at most $q$. Write $d$ for the mass of $Y$, $e$ for the mass of $Z$. Consider the range
$$
   d+e\ge0.1,\quad d\le0.5,\quad dq\le0.25,\quad e\le0.02,
   \qquad 256\rho(P)\ge16 .
$$
This is the key configuration in split rank two for the outer alternating form. Select an even part $A$ of $X$ as in the integer-grid argument, with lattice $L$ containing $2B$. The remainder $R$ has mass at most two. To see it, label by $B/2B$, and if a label has no odd neighbor, give it only $3/4$ capacity, since $c\ne0$ gives all four residues at equal frequency there for the squared distance to a fixed $y$. Without such a label, every zero word has capacity $1/2$. Apply the integer selection estimates to the sorted prices of rejections. On avoiding $s$ representatives, with $t$ the rank of the linear parts of all adjacency functions, upper-bound the accepted mass by
$$
         2^{8-t}((3/2)^{t-s}-\alpha)
$$
using $\alpha=1/4$ with a universal label and $1/2$ otherwise. Here in the second case the zero coordinate word in the affine chart after avoiding representatives still costs at most $1/2$. Enumerating prices gives $R\le 2$ for $X$ of mass at least $15.48$.

Suppose $2y\notin L$ for $y\in Y$. The character $4y$ has common restriction on $L$, with root count $512p$ and a side of mass $u\le q$ on $A$ where the distances are fractional. Each of the $512p$ directions has no run longer than three, or two on the fractional side. A half-weight on the corresponding unpaired root steps at all vacancies gives
$$
 \frac p2\max(A/3,A-2/d)\le d+e+3R/8,
$$
since the integer rejections still pay $5/8$ by random extension of the functional. Summing only on the integer side of the vacancies gives
$$
         (1-p)(A-u)+(5/4)p u\le8.
$$
Now $A\ge14-d-e$. The second inequality rules out $p\le3/8$, and the first rules out $p\ge7/16$ by a narrow margin. Thus we can force $2Y\subseteq L$ and integer squared distances to the entire accepted part. In this case $2y$ gives a new order-two character of $L$, with odd product against the characters of the rejected part incompatible with $Y$.
