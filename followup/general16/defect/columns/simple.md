# Two estimates on their own

Keep the notation of [the label test](labels.md). All products are half integers. A contact has length two. Distinct products at least $-1$ lie in $\{-1,0,1,2\}$. In the two proofs $Z_j$ denotes the normalized zonal in dimension sixteen. [Rational arithmetic](simple.py) checks all the constants and expansions.

## A rank bound for integral lines

For any set of $p$ contact lines with integral products of absolute value at most two between distinct lines, let $s$ be the rank of the Gram matrix modulo two. Then
$$
p\le 240+\frac{5760}{31}\big(2^{s/2}-1\big).
$$
Choose one representative on each line and use its binary label from the rank-$s$ alternating quotient of this matrix. On all labels the Walsh matrix $W$ has entries $(-1)^{[a,b]}$ and square $2^s I$. Put $R=2^{s/2}$. On the representatives let $E$ record equality of labels and $F$ have entries $(-1)^{v\cdot w}$. Both $RE+F$ and $RE-F$ are positive semidefinite by pullback. With $Z_j$ evaluated on $(v\cdot w)/4$ use the sum
$$
\frac{2584}{341}Z_6+
(RE+F)\circ\left(\frac{38760}{341}Z_6+\frac{45}{22}Z_2\right)+
(RE-F)\circ\left(\frac{2925}{682}Z_2+\frac{2040}{31}Z_4\right).
$$
This is positive semidefinite by the Schur product theorem. Each off-diagonal entry is $-1$ and the diagonal is the proposed bound minus one. Sum all entries. In particular for the paired lines the size of the **paired set** $P$ satisfies
$$
 |P|\le 480+\frac{11520}{31}\big(2^{(16-r)/2}-1\big)
$$
by $s\le16-r$ in [the notes](labels.md). Thus $|P|\ge3082$ gives $r\le8$, and $|P|\ge1595$ gives $r\le10$.

## Sums of length one

Let $M$ be the lattice spanned by the contacts. If there are two contacts at product $-7/2$, their sum is a unit vector in $M$. Suppose there is any unit vector $h$ in $M$. Its products are integral with the paired set and half-integral with the other $U$ vectors. With $n$ total contacts and $R_e(t)=3t^2(t^2-1)(t^2-4)/4$, put
$$
 D_e=\sum_{x,y} R_e(x\cdot y)-n^2.
$$
Then
$$
 D_e\ge\frac{125}{128}\left(\frac n4-\frac{135U}{256}\right)_+^2 .
$$
Indeed $R_e(h\cdot x)\le0$ except at the two heights $\pm1/2$, with value $135/256$. Expand $R_e(4t)$ and $R_e(2t)$ in degrees $0,2,4,6$ with respective coefficients
$$
 b=(1,765/11,680,15504/11),\qquad
 c=(1/4,-45/44,-85/4,969/44).
$$
By the addition formula and Cauchy–Schwarz
$$
 \frac{135U}{256}\ge\sum_x R_e(h\cdot x)
 \ge\frac n4-\sqrt{D_e\sum_{j=2,4,6} c_j^2/b_j}.
$$
The sum on the right is at most $128/125$.

I first considered bounding the number of contacts at **positive** height $1/2$ by counting representations of the sum $h$. This would require the other summand to be present, a closure condition we do not have. The even-moment argument works with every vector of length one and does not need such a bound.
