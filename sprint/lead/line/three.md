# Rotations in three coordinates of a checkerboard layer

In a three-dimensional subspace represent the two frames by $I,Q$ with $Q$ orthogonal. Frames are unordered sets of three axes. Their **cost** is
$$
 4\sup_{x\in\mathbb R^3}\inf_{z,z'\in\mathbb Z^3}|x-z-Qz'|^2.
$$
This charge pays for the three coordinates together, before correcting parity on a shared axis in [the planar argument](README.md).

**Lemma.** Suppose the two frames have no common axis. The cost is at most $5/6$, except when up to signed permutations on both sides
$$
 Q=Q_* = I-\tfrac23{\bf 1}{\bf 1}^\top,\qquad {\bf 1}=(1,1,1)^\top.
$$
In this case the cost is exactly $11/9$. Equivalently the exceptional matrices have least common denominator three.

## Reducing to a short list

Let $H$ be the closure of $\mathbb Z^3+Q\mathbb Z^3$. Its dual is
$$
 M=\{v:\langle v,H\rangle\subseteq\mathbb Z\}=\mathbb Z^3\cap Q\mathbb Z^3.
$$
Take a largest subspace $V$ contained in $H$. Then $H=V+(H\cap V^\perp)$. The second summand is discrete since nonzero members tending to zero would have a subsequence of unit directions converging, and integer multiples would converge to any desired multiple of the limiting direction. It spans $V^\perp$ since $H$ contains the coordinate vectors. Thus on $V^\perp$ it is a full lattice with dual $M$.

In $M$ choose a shortest nonzero vector, then in the projection orthogonal to that vector choose a shortest nonzero vector, and continue. These projections are lattices since shortest vectors are primitive and can be extended to integral bases. Let $a,b,c$ be the successive squared lengths, stopping at the rank. Each is at least $3/4$ of the preceding one, by lifting and reducing the component in the preceding direction to at most half its length. The cost is bounded above by
$$
 1/a+1/b+1/c
$$
with missing terms omitted. Move the target point along the first chosen vector until its pairing with that vector is an integer, at squared cost at most $1/(4a)$. Next move in the second, projected direction to get integral pairing with its lift while preserving the first pairing, and so on. The lifts give a basis of $M$ and the moves are orthogonal.

Rank zero gives zero cost. We have $a\ge2$ by the condition on axes, and rank one thus gives cost at most $1/2$. Already two independent members $u,v$ force $Q$ rational. In fact $Q^\top$ sends $u,v,u\times v$ to integral vectors by orthogonality. Consequently its least denominator $k$ divides $|u\times v|^2$, by inverting the matrix of those three columns. The rank is then three. Also $k$ is odd since a sum of three integer squares divisible by four has all entries even. The determinant $\sqrt{abc}$ of $M$ is an integer multiple of $k$ since multiplication by $[\mathbb Z^3:M]$ carries every coordinate vector into $M$.

The cases $k=1$ and $a=4$ are excluded, since integer vectors of norm one or two lie on axes. The case $k=3$ is treated below. Assume $k\ge5$. If $a\ge5$, the cost is at most $(1+4/3+16/9)/5=37/45<5/6$. Otherwise $a=2,3$. For the chosen first vector $u$ let $v$ be a lift of the second, reduced to have $d=\langle u,v\rangle$ in $[0,a/2]$ by a possible sign change. Then
$$
 b=|v|^2-d^2/a,\qquad k\mid ab,\qquad
 1/a+1/b+1/c\le 1/a+1/b+ab/k^2 .
$$
We may restrict to $1/a+7/(3b)>5/6$ by the lower bound on $c$.

* For $a=3$, take $u=(1,1,1)$, so $b<14/3$. For $d=0$ the squared length of $v$ is even, at least three, and less than $14/3$. The only candidate four cannot have coordinate sum zero. For $d=1$ it is odd and less than five, so it equals three. But then $ab=8$.
* For $a=2$, take $u=(1,1,0)$ and $v=(r,d-r,t)$ with integral $r,t$. Here $3/2\le b<7$. For $d=0$ the possibilities $2r^2+t^2$ are $2,3,4,6$, none admitting an odd divisor of $ab$ at least five. For $d=1$, the possibilities $2(r-1/2)^2+t^2$ are $3/2,9/2,11/2$. Only the last two remain, with $k=9,11$ respectively. The cost is at most $1/2+3/k\le 5/6$.

## The exceptional change of frame

If $k=3$ and there is no shared axis, every column of $3Q$ has absolute entries $1,2,2$ in some order. The rows have that same property, so put the ones on the diagonal and choose column signs to make them positive. Each pair of columns has dot product zero by cancellation of two terms of magnitude two with one of magnitude four. This forces the two symmetric off-diagonal entries in that pair to agree, and the product of the three off-diagonal signs above the diagonal to be negative. Simultaneous sign changes of matching rows and columns therefore give $3Q_*$.

Here $H=\mathbb Z^3+\mathbb Z{\bf 1}/3$. In doubled coordinates, average over the three possible translations of period two by $0,2/3,4/3$ simultaneously on all axes. In each coordinate the average squared circle distance is at most $(1+2/9)/3=11/27$, by convexity between antipodes. This proves the claimed upper bound. The doubled target $(1,1/3,-1/3)$ gives equality. $\square$

## Two frames

As an immediate consequence, in [the 14D problem](README.md) with ten aligned axes and at most two frames on the remaining three, the only case requiring more work is the exceptional $3+2$ split. Four equal frames already suffice by [the aligned theorem](../../a17/line14.md), and a common axis reduces to the planar theorem. Otherwise stretch the heights slightly without changing their span condition. On the ten common axes and the height column charge $w_{5/6}$ to each pair as in the planar proof. Within each group use this same weight on the three other axes and across groups charge at most $5/6$ for them as a block. This gives
$$
 11\cdot 6+3(2+1)+6\cdot 5/6 = 80.
$$
If any heights differ the stretching makes the required total strictly larger than 80, while if they all coincide the height column has zero cost. Both alternatives give a contradiction.
