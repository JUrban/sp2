# One gap suffices for lattice packings in dimension 16

**Theorem.** Suppose a full-rank lattice $L\subset\mathbb R^{16}$ has all its nonzero squared lengths in
\[
 \{4\}\cup[6,\infty).
\]
Its covolume is at least 16. Thus the density of unit balls is at most $\pi^8/(8!\,16)$, with equality only for the Barnes–Wall lattice up to isometry.

This is a research proof for independent review. It replaces the short-length assumptions in the [earlier theorem](seven.md) by just one gap. The arithmetic in the new part is rational. The analytic input in the density application is the [contact bound](lattice-gaps.md) obtained by Poisson summation. The proof uses lattice subtraction repeatedly.

We prove the following stronger structural statement.

**Proposition.** If the squared lengths satisfy the hypothesis and there are at least 4288 vectors of squared length four, then these vectors generate $L$ and all their inner products are integers. In particular $L$ is even.

## 1. Lines and residue classes

Let $S=\{x\in L:|x|^2=4\}$ and $X=S/\{\pm1\}$. Call these antipodal pairs lines, represented by either choice of sign. Write $l=|X|\ge n=2144$. The absolute inner products for distinct lines are in $[0,1]\cup\{2\}$ because the shorter sum or difference has squared length $8-2|x\cdot y|$. We use two graphs on $X$.

* In $G$ lines are adjacent if their absolute inner product is 2. Write $d_x$ for the degree.
* In $F$ lines are adjacent if their absolute inner product is strictly between 0 and 1. Call these pairs fractional.

The numbers of **ordered** pairs of distinct lines of types $0,1,2$ and fractional are $e_0,e_1,e_2,f$, respectively.

Every line gives a distinct nonzero class in $L/2L$. Indeed nonzero vectors in $2L$ have squared length at least 16. Two lattice vectors in the same class that are distinct up to sign have squared lengths summing to at least 16, by the parallelogram identity. If the sum equals 16 the two vectors are orthogonal.

Let $B$ be the set of classes represented by zero, one line, or the sum of two lines. All have representatives of squared length at most eight in the integer span of $S$. We claim
\[
 65536\ge |B|\ge 1+l+\frac f2+\frac{e_1}{72}+\frac{e_0}{240}. \tag{1}
\]
For a pair of lines put $t=|x\cdot y|$ and orient them so $a=x-y$ has squared length $8-2t$. If $t=2$, this is a line of $X$. For $t<2$ the class is separate from zero and all single lines, by the parallelogram observation. When $t>0$ the vector $a$ is unique up to sign among representatives of squared length at most eight. In particular the different types do not mix.

For a fixed class with $0<t\le1$, orient each unordered representation so $x_i-y_i=a$. Distinct representations have no common line, since line classes are distinct. For each $i\ne j$,
\[
 x_i\cdot x_j-x_i\cdot y_j=x_i\cdot a=4-t .
\]
If $0<t<1$, this would force $x_i\cdot x_j=2$ and $x_i\cdot y_j=t-2\in(-2,-1)$, impossible. Each unordered fractional pair thus uses its own class.

If $t=1$, then $x_i\cdot x_j=1$ or 2. The vectors $x_i-a/2$ have squared length $5/2$ in $a^\perp$ with mutual inner products $\pm1/2$. For $k$ such vectors the normalized Gram matrix has rank at most 15, trace $k$ and squared Frobenius norm $k+k(k-1)/25$. Cauchy–Schwarz gives $k\le36$.

For $t=0$ the class has at most 16 lines of squared length eight, as they must be orthogonal. Each pair $x,y$ gives two such lines $x-y,x+y$, which as an unordered pair determine the original lines by taking half-sums and half-differences. Hence there are at most $\binom{16}{2}=120$ unordered representations. These facts prove (1).

## 2. Harmonic estimates and the budget for fractional pairs

Put $s=x\cdot y/4$. We use normalized Gegenbauer polynomials $P_j=P_j^{(16)}$ so that $P_j(1)=1$ and the matrices on unit vectors are positive semidefinite. Only even degrees are used on lines. From the harmonic expansions in the [two-gap proof](lattice-gaps.md),
\[
\begin{split}
 D(s)&=s^2(s^2-1/16)(s^2-1/4)=1/3072+\sum_{j=2,4,6}a_jP_j(s),\\
 (a_2,a_4,a_6)&=(255/11264,85/384,323/704),\\
 Q(s)&=s^2(s^2-1/16)=c+b_2P_2(s)+b_4P_4(s),\\
 (c,b_2,b_4)&=(5/768,57/256,17/24).
\end{split}
\]
Here $D(1)=2160/3072$ and $Q(1)=p=15/16$, $Q(1/2)=q=3/64$. Write
\[
 R=\max_{j=2,4} b_j/a_j,\qquad
 Z(f)=n(2160-n)/3072+f/4096 .
\]
On fractional pairs $0<D\le 1/4096$ and $-1/1024\le Q<0$. These follow from $0<s^2<1/16$. On all other off-diagonal pairs $D=0$. Choosing unit harmonic vectors $Y_j(x)$ with inner products $P_j(s)$ and writing $H_j=\sum_{x\in X}Y_j(x)$ gives
\[
 \sum_j a_j\|H_j\|^2
 \le l(2160-l)/3072+f/4096\le Z(f).
\]
Summing $Q$ and $s^2=(1+15P_2(s))/16$ gives, respectively,
\[
 e_2\le U:=\frac{c l^2-pl+R Z(f)+f/1024}{q},\qquad
 e_1\ge T:=l^2-16l-4U-f.
\]
Use $e_0=l(l-1)-e_1-e_2-f$ in (1). Its right side is at least
\[
  1+l+\frac f2+\frac{T}{72}
     +\frac{l(l-1)-T-U-f}{240}
  =\frac{50876653}{1275}+\frac{46157}{1296}(l-n)+
     \frac{41}{5184}(l-n)^2+\frac{78827}{163200}f . \tag{2}
\]
In particular $|B|>39903>2^{15}$. At $f=53100$ the constant and $f$ terms already exceed 65536. Hence
\[
 f<53100,\qquad Z(f)<Z:=74129/3072 .
\]

## 3. Generation

Put $L_0=\mathbb Z S$. Each class modulo $2L$ is a sum of two members of $B$, since $B$ and any translate have nonempty intersection. Taking the shorter sum or difference of their representatives gives a vector in $L_0$ of squared length at most 16 in that class.

If $L_0\ne L$, choose a shortest $v$ outside $L_0$, with $r=|v|^2\ge6$. Take $u\in L_0$ representing the same class with $|u|^2\le16$. Both $(v+u)/2$ and $(v-u)/2$ belong to $L\setminus L_0$. Their squared lengths add to at most $(r+16)/2<2r$, impossible. Thus $L=L_0$.

## 4. Contacts in a subset

We need control of the number of edges in $G$ internal to any subset. Fix a representative $x$. Each neighbor has a unique sign $y$ with $y\cdot x=2$. Replacing $y$ by $x-y$ gives a fixed-point-free involution on these neighbors. For two neighbors $y,w$ the values $y\cdot w$ and $y\cdot w-2=(y-x)\cdot w$ are both inner products on $S$, so $y\cdot w$ is one of $-2,0,1,2,4$. In particular two lines with a common $G$-neighbor cannot be adjacent in $F$.

The unit vectors $(y-x/2)/\sqrt3$ lie in $x^\perp$. For distinct neighbors the possible inner products are $-1,-1/3,0,1/3$, with adjacency in $G$ precisely at $-1,1/3$. Put
\[
 \alpha=243/1190,\quad\beta=1188/35,\qquad
 J(s)=\alpha-\frac{189}{10}P_3^{(15)}(s)-\frac{1296}{85}P_4^{(15)}(s).
\]
At those four values and at 1 the polynomial takes the values $27/7,0,0,1,-\beta$. Hence any $k$ neighbors span at most $\alpha k^2+\beta k$ ordered edges by positivity.

For $A\subseteq X$ of size $m\ge1$, let $k_x$ count neighbors of $x$ inside $A$ for $x\in A$. Write $\bar k$ for the average over $A$. The number of ordered triples in $A$ forming a triangle in $G$ is at most $\alpha\sum k_x^2+\beta\sum k_x$. It is at least $2\sum k_x^2-m\sum k_x$, since endpoints $x,y$ of an edge have at least $k_x+k_y-m$ common neighbors in $A$. By Cauchy–Schwarz,
\[
 \bar k\le K(m):=\min\{m-1,(m+\beta)/(2-\alpha)\}. \tag{3}
\]

Let $\bar d$ denote the mean over $A$ of the **full** degrees $d_x$ in $G$. Set $h_j=m^{-1}\sum_{x\in A} Y_j(x)$. By (3) and summing $Q$ over $A\times A$,
\[
 \sum_{j=2,4} b_j\|h_j\|^2
 \le (p+qK(m))/m-c.
\]
Also $\|h_j\|\le1$. By averaging over $x\in A$ and summing over $y\in X$,
\[
\begin{split}
 p+q\bar d&\ge lc+\sum_{j=2,4} b_j\langle h_j,H_j\rangle
 \ge nc-\sqrt{Z V(m)},\\
 V(m)&=\min\left\{\sum_{j=2,4} b_j^2/a_j,\ R((p+qK(m))/m-c)\right\}.
\end{split} \tag{4}
\]
The bound is nondecreasing in $m$ because both candidate quotients in $(p+qK(m))/m$ are decreasing. The following comparisons follow by squaring positive rationals in (4).

| Size at least | 1 | 5 | 9 | 17 | 120 | 160 | 164 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full degree mean strictly above | 56 | 124 | 155 | 177 | 216 | $439/2$ | 220 |

## 5. Excluding fractional pairs

For a line $z$ let $A_z$ be its neighbors in $F$. For every $x\in A_z$, at least half the neighbors of $x$ in $G$ are in $A_z$. Indeed in each involution pair $y,x-y$ the inner products against $z$ sum to a noninteger. Thus for $A=A_z$ nonempty, (3) gives
\[
 m\ge (2-\alpha)\bar d/2-\beta.
\]
Starting at $m\ge1$, the table and integrality of $m$ successively give $m\ge17,120,160,164$. In particular $\bar d>220$.

If $F$ has an edge, take $z$ of smallest positive degree $m$ in $F$. Choose $x\in A_z$ with $d_x>220$. Write $P$ for the set of lines of positive degree in $F$. We have
\[
 m |P|\le f<53100,\qquad |P|\ge m+d_x/2.
\]
Indeed $A_x$ and the $G$-neighbors of $x$ in $A_z$ are disjoint subsets of $P$. It follows that $164\le m\le181$.

Now $I=A_z\cap A_x$ has size at least $2m-|P|$. If $m=164$, then $|P|\le323$, so $|I|\ge5$. If $m\ge165$, then $|P|\le321$, so $|I|\ge9$. The table supplies $w\in I$ with $d_w>124$ in the first case or $d_w>155$ in the second.

But $x,w$ are adjacent in $F$. Their sets of neighbors in $G$ are disjoint, and each set has at least half its members in $A_z$. Therefore $2m\ge d_x+d_w$. In the first case $328>220+124$ would be necessary and in the second $362>220+155$ would be necessary. Both are false.

This proves integrality. Together with generation, the even diagonal of the Gram matrix gives the proposition.

## 6. Density and verification

For a lattice of covolume at most 16, Section 1 of the [two-gap proof](lattice-gaps.md) gives at least 4288 shortest vectors under just the present hypothesis. The proposition makes the lattice even. The even-lattice lower bound on covolume and the equality analysis in Sections 3 and 4 of that note apply unchanged. They prove the theorem.

The new finite arithmetic can be reproduced with [parity_check.py](parity_check.py) and compared with the [output](parity.log). These commands also check the contact certificate, harmonic identities and earlier even-lattice certificate. They use standard Python 3.

~~~sh
python -B certificate16.py
python -B contact_check.py
python -B parity_check.py
~~~

By the compactness argument of Section 5 in the two-gap proof, there exists $\epsilon>0$ such that unique lattice optimality still holds for nonzero squared lengths in $[4,4+\epsilon]\cup[6-\epsilon,\infty)$. This is an existence result. The argument does not bound $\epsilon$ numerically or prove unrestricted lattice optimality.
