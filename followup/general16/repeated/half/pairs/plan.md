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
## The remaining order-two characters

Updated at 17:17 UTC. The following now appears to close the split rank-two case. Name the masses of the four classes $a,b,d,e$, where the incompatible pairs are $a,e$ and $b,d$, and $X$ contains the first two classes. Here $a$ is largest, $b\ge d$, $ae,bd\le1/4$ and $d+e>0.1$ forces $e\le0.02$. We have put $A\subseteq L$ and $2Y\subseteq L$, so $A$ lies entirely on the side $a$. All of $b$ belongs to the rejected mass $R$. All $Y$ have integral squared distances to $A$.

Use vacancies in $L$ with every rejection paying $2/3$, every point of $Y$ at least $1/2$. This gives the budget $R+1.5d+3e$ for the mass-weighted root fractions $p_i^*$ at the accepted sites, using only forced odd adjacencies to the rejections. An odd neighbor character detecting $p=1/4$ of the roots (divisor 512) lives on a single $E_8$. Counting in the detected factor and on the whole lattice gives $A\le40/3$, impossible. A $3/8$ character would require $R>31/16$ by its slice inequality and the budget. The price test requires a universal label and four half-price representatives spanning the functions, so the adjacent mass is then at most two, much too small. The exceptional $p=0$ case of the checkerboard model is excluded by the parity count in the integer grid paper.

The remaining prices force a universal origin and a large mass $w$ in $K$, the kernel on $L$ of the characters $H$ supplied by the rejections. Put $h=\dim H$. For $h\ge5$ even the $3/4$ occupancy cap contradicts this mass. For $h=1,2,3,4$ the thresholds $128/9,64/6,8,8$ suffice for the ideal lists of roots $D_8^2,D_4^4,A_1^{16},\varnothing$. Improve the two middle thresholds by block decomposition in the checkerboard model and by counting roots in each factor separately in the product. For example, at $h=2$ more than 48 roots in a factor means at least 56. This forces a component giving occupancy at most $1/6$, since with $A_1$ through $A_4$ and $D_4,D_5$ one can have at most 52.

At ideality each $x\in X$ outside $K$ has at least $N=512/2^h$ steps of squared norm two to vacancies in $K$, by the root count for $K+\mathbb Z x$. All these steps are unpaired. At $w$ the diagonal plus roots costs $N$ too. Hence the mass $O$ outside $K$ is at most $3(d+e)$, giving $w\ge13.92$ and excluding $h=4$. Fix $y\in Y$ and put $v=2y\in L$. Then $v$ pairs oddly with some member of $H$, so the root character on $K$ detects a fraction $p$ (divisor $N$) with $p\le15/32$ and $p\ge3/16$ for $h\le2$. At $h=3$ we allow smaller positive $p$ and use a detected $A_1$ component. If $w_o$ is the part of $w$ seeing $y$ at odd squared distance, then
$$
 O+p w_o\le3(d+e),\qquad (1-p)(w-w_o)+(4p/3)(w_o+O)\le8.
$$
For the second inequality, all sites outside $K$ have at least $pN$ steps to the even half. This is automatic on $b$ by pairing opposites of the step vectors, since $2x\cdot v$ is odd. On the other sites bound the absolute signed sum over $x+K$ by the signed sum on $K$ including the diagonal, using the positive transform of the weighted roots on a common even unimodular extension containing $K,x,v$. The two inequalities contradict each other. Use $O\ge b\ge d$ to obtain $pw_o\le1.06$. At $h=3$ a detected $A_1$ direction gives $w_o\le16-w$ by counting adjacent vacancies along the lines.

Check dependencies carefully, particularly the normalization in the two half-lattice counts and the claim that $v$ pairs oddly with $H$ even after changing the origin to a universal label.
