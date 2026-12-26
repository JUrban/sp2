# An explicit shortening of the forbidden interval for lattices

**Theorem.** A full-rank lattice $L\subset\mathbb R^{16}$ whose nonzero squared lengths belong to $\{4\}\cup[5.99975,\infty)$ has covolume at least 16, with equality only for the Barnes–Wall lattice up to isometry.

This is a research proof extending [the one-gap theorem](onegap.pdf). The change in the endpoint is small. The main additional point is a method for recovering exact integrality from information on a large subset of shortest lines. We use the notation and established estimates of that paper. The primary numerical comparisons are collected in [shortgap_check.py](shortgap_check.py) with [output](shortgap.log). Run it with Python 3 and the standard library from this directory. The [second check](shortgap_cross.py) uses SymPy for independent verification of the two polynomial signs by Sturm counts, the subspace estimates and the growth argument. See the [second output](shortgap-cross.log). The numbers written in decimal below are exact.

Assume $\operatorname{covol}(L)\le16$ and write $S=\{x\in L:|x|^2=4\}$, $X=S/\{\pm1\}$, $\ell=|X|$. Let $\delta=1/8000$ so the upper endpoint of the gap is $6-2\delta$. We show that the length hypothesis in fact implies $L$ is even under the covolume condition.

## 1. Starting the argument

In Lemma 4 of the paper use the new [coefficient list](shortgap.json) at scale four and degree 45 for the first function. It has nonnegative Fourier transform, $f(0),f(2)>0$, and $f(r)\le0$ for $r^2\ge5.999$. Also
\[
 \widehat f(0)>16(f(0)+4286 f(2)).
\]
The checks use the same integer procedure on $H(u)$ and $-P(23.996+u)$ for $u\ge0$. There are 97 and 79 intervals in the two positivity checks. Poisson summation gives $|S|>4286$ and so $\ell\ge n=2144$.

For distinct lines put $t=|x\cdot y|$. We have $t\in[0,1+\delta]\cup\{2\}$. As before $G$ is the graph with adjacency at 2. Partition the remaining ordered pairs by $t=0$, $0<t<1-\delta$, and $1-\delta\le t\le1+\delta$, with counts $e_0,f,e_1$, respectively. Here $f$ for the count replaces the name of the Fourier function.

The parity count (1) of the paper continues to hold,
\[
 |B|\ge1+\ell+ f/2+e_1/72+e_0/240,\qquad |B|\le65536 .
\]
Indeed $t=0,2$ give the same cases. For $0<t<1-\delta$, distinct representations would force $x_i\cdot x_j=2$ and $x_i\cdot y_j=t-2\in(-2,-1-\delta)$, impossible. For $t$ in the interval about one, the normalized vectors in the hyperplane perpendicular to $a$ have pairings of absolute value at most
\[
 h=(1+\delta)/(5+\delta).
\]
To see this, the squared lengths of $x_i-a/2$ are $2+t/2$ and their pairwise products are $x_i\cdot x_j-(2-t/2)$. The bounds $x_i\cdot x_j\le2$ and $x_i\cdot y_j\ge-2$ yield absolute values at most $t/2$ before normalization. The rank estimate gives at most $(1-h^2)/(1/15-h^2)<37$ representations.

## 2. Global estimates

Recall $s=x\cdot y/4$ and the polynomials
\[
 D=s^2(s^2-1/16)(s^2-1/4),\qquad Q=s^2(s^2-1/16).
\]
Their normalized harmonic coefficients are as in Section 3 of the paper. We retain the notation $a_j,b_j,c,p,q,R,H_j$ there. For $1-\delta\le t\le1+\delta$,
\[
 |D|\le a=3/16000000,\qquad |Q|\le b=1/10^6 .
\]
These follow by substitution using $|t^2-1|\le(2+\delta)\delta$. On the pairs counted by $f$ we still have $D\le1/4096$ and $-1/1024\le Q<0$. Hence
\[
 0\le \sum_{j=2,4,6}a_j\|H_j\|^2\le
 \ell(2160-\ell)/3072+f/4096+a\ell^2 .
\]
Using $f\le2\cdot65536$ first shows that $\ell<2220$. Thus the initial Fourier inequality also gives $\operatorname{covol}(L)>15$, since $16\cdot4286>15\cdot4440$.

Set
\[
 Z(f)=n(2160-n)/3072+f/4096+a(2220)^2 .
\]
The bounds for $e_2,e_1$ from the sums of $Q,s^2$ become
\[
 e_2\le U=\frac{c\ell^2-p\ell+R Z(f)+f/1024+b(2220)^2}{q},
 \qquad e_1\ge T=\frac{\ell^2-16\ell-4U-f}{(1+\delta)^2}.
\]
Thus $1+\ell+f/2+T/72+(\ell(\ell-1)-U-T-f)/240$ is a lower bound for $|B|$. It is a constant greater than 39000 plus positive multiples of $\ell-n,(\ell-n)^2,f$. At $\ell=n$ and $f=53400$ it exceeds 65536. We have proved
\[
 |B|>2^{15},\qquad f<53400,\qquad Z(f)<Z=126/5 .
\]
Section 4 of the paper now gives $L=\mathbb Z S$, since the shortest vector outside the span would have squared length greater than $16/3$. Every class modulo $2L$ has a representative in the sum of at most four members of $S$ of squared length at most 16.

## 3. Finding lines with small rounding error

Use the graph $G$, its full degrees $d_x$, and the constants $\alpha=243/1190$, $\beta=1188/35$ and polynomial $J$ from Section 5 of the paper. On a neighborhood the projected inner products of distinct neighbors are now $-1,\pm1/3$ or in $[-\delta/3,\delta/3]$, by applying the allowed inner product condition to $y\cdot w$ and $y\cdot w-2$. Adjacency still occurs exactly at $-1,1/3$. At the central interval $J\ge-\eta$, where $\eta=1/1000$, by the explicit degree-three and degree-four formulas. Thus $J+\eta$ majorizes adjacency off the diagonal. The same triangle count as before bounds the mean internal degree on a set of $m$ lines by
\[
 K(m)=\min\{m-1,(m+\beta)/(2-\alpha-\eta)\}.
\]
The full degree mean $\bar d$ on the same set satisfies
\[
 p+q\bar d+2220 b\ \ge\ nc-\sqrt{Z V(m)},\qquad
 V(m)=\min\left\{\sum_{j=2,4} b_j^2/a_j,\ R((p+qK(m))/m+b-c)\right\}.
\]
Indeed one must allow $Q\le b$ away from the diagonal and $G$ in each of the two averages that prove (4) of the paper. The lower bound for $\bar d$ is nondecreasing. At sizes $1,27,95$ the mean degrees exceed $51,186,211$, respectively.

For a fixed $z\in S$, let $U_i$ be the lines $x$ for which the distance of $x\cdot z$ to $\mathbb Z$ exceeds $2^i\delta$. For $x\in U_{i+1}$, at least half the neighbors of $x$ belong to $U_i$, since each pair $y,x-y$ gives two inner products summing to $x\cdot z$. If $U_3$ is nonempty then $|U_2|\ge27$ by the degree bound and inclusion of the starting line. Choosing a line in $U_2$ with full degree greater than 186 gives $|U_1|\ge95$. Select 95 lines from $U_1$. Their mean full degree exceeds 211 and their mean internal degree is at most $K(95)$. They send on average more than $211/2-K(95)$ edges into the rest of $U_0$. Thus
\[
 |U_0|>95+211/2-K(95)>128 .
\]
But $\sum_{z\in X}|U_0(z)|\le f<53400$. Consequently at least 1730 lines satisfy
\[
 \operatorname{dist}(x\cdot z,\mathbb Z)\le\epsilon=1/1000
 \qquad\text{for every }x\in S .
\]
Choose exactly $g=1730$ such lines and one sign per line. Call this set $A$.

## 4. Lifting the rounded inner products

For each $z\in A$ there is an honest linear functional $u_z$ on $\mathbb R^{16}$ with $u_z(L)\subset\mathbb Z$ and
\[
 u_z(x)=\operatorname{round}(z\cdot x)\qquad(x\in S).
\]

First any $v\in L$ of squared length $r\le16$ is a sum of at most 36 members of $S$. To prove it, take the parity representative $w$ from Section 2, of squared length at most 16 and using at most four terms. Choose its sign so $v'= (v-w)/2$ has squared length at most $(r+16)/4$. After three steps the bound 16 has decreased successively to $8,6,5.5$, so the final vector is zero or in $S$. Substitution gives at most $4+2\cdot4+4\cdot4+8=36$ terms. Hence $\operatorname{dist}(z\cdot v,\mathbb Z)\le36\epsilon$ for all such $v$.

If the closed Voronoi cells of two lattice points meet, their difference $v$ has minimum squared length in its class modulo $2L$. Indeed a point $w$ equidistant from 0 and $v$, and no closer to any other site, satisfies
\[
 |w+a|^2+|w-v-a|^2\ge |w|^2+|w-v|^2\qquad(a\in L).
\]
Expanding yields $|v+2a|^2\ge|v|^2$. Thus $|v|^2\le16$ by the parity representatives. Around every triangle of sites with mutually meeting cells the sum of the oriented rounded differences is zero, since it is integral and has magnitude at most $108\epsilon<1$.

It follows that the rounded differences sum to zero around a closed path of contact steps. For detail, fill the polygon by a piecewise linear disk and triangulate the parameter disk sufficiently finely, respecting the original boundary vertices. Label each vertex by a nearest lattice site to its image. Only finitely many closed Voronoi cells meet the compact image, and disjoint such cells have positive distance there after restriction to the image. Thus endpoints of each fine edge have labels whose cells meet. The triangle sums cancel internally. Along a straight contact edge only its endpoints can be nearest sites, by the separation, so the boundary sum is exactly the original sum. This proves path independence. Addition of contact paths and translation invariance give a homomorphism on $L$, since $S$ generates. Extend it linearly from a lattice basis to obtain $u_z$.

## 5. Index and diagonal rounding

Write $M=\mathbb Z A$. We need bounds on its rank and index. Set $T=\sum_{z\in A}(z/2)(z/2)^\top$. Within $A$ all off-diagonal $D$ are at most $3/2000000$, since their absolute unnormalized products are at most $\epsilon$, within $\epsilon$ of 1, or exactly 2. The degree-two part of the harmonic estimate gives
\[
 \|T-(g/16)I\|_{\rm F}^2\le
 \frac{15}{16a_2}\left(g(2160-g)/3072+3g^2/2000000\right)
 <(g/16-7)^2 .
\]
Here $\|\cdot\|_{\rm F}$ is the Frobenius norm. In particular $T\succeq 7I$ and $M$ has full rank.

To bound the index let $k_j$ bound the number of members of $A$ in a $j$-dimensional subspace. The following bounds work for $j=0,\ldots,15$,
\[
 (0,1,3,8,16,29,49,78,120,179,262,378,540,766,1082,1529).
\]
For $2\le j\le15$ use the same $D$ in dimension $j$. Its constant coefficient is
\[
 d_0=15/(j(j+2)(j+4))-15/(16j(j+2))+1/(64j).
\]
Its other coefficients, in the monic harmonic basis of degrees 2, 4 and 6, are
\[
 45/((j+4)(j+6))-30/(16(j+4))+1/64,\qquad 15/(j+8)-5/16,\qquad 1.
\]
These follow from the Gegenbauer recurrence and are nonnegative. Hence the number in such a subspace is at most $D(1)/(d_0-3/2000000)$.

There are at least $\prod_{j=0}^{15}(g-k_j)/16!$ independent unordered sets of 16 members of $A$, by successive selection. The squared determinant of each set is at least $\operatorname{covol}(M)^2$. By Cauchy–Binet the sum of these squared determinants is $\det(4T)\le(g/4)^{16}$ by the trace. Substitution and $\operatorname{covol}(L)>15$ give
\[
 k=[L:M]<52.
\]

For $z,w\in A$, $u_z(w)=u_w(z)$. Therefore there is a symmetric bilinear form $B_0$ with $B_0(z,\cdot)=u_z$ on $A$. Indeed define it using a basis from $A$, use symmetry there, and check the remaining rows against that basis. We have $B_0(M,L)\subseteq\mathbb Z$, hence $k B_0(L,L)\subseteq\mathbb Z$. Write $E=B_0-I$, where $I$ denotes the Euclidean form, and identify forms with symmetric matrices. For $x\in S$,
\[
 28|Ex|^2\le 4(Ex)^\top T(Ex)
   =\sum_{z\in A} E(x,z)^2\le g\epsilon^2,\qquad
 |E(x,x)|\le\epsilon\sqrt{g/7}<16\epsilon<1/k .
\]
Thus $E(x,x)=0$ for all $x\in S$.

## 6. Perfection and the conclusion

The shortest lines determine a quadratic form in this situation. We include the details because mere spanning would not suffice.

Let $C$ be symmetric traceless with Frobenius norm one. Set $p_C(u)=u^\top C u$ on the unit sphere. Write $\sum_u$ for the sum over one unit representative per line of $X$. By the degree-two estimate,
\[
 \left(\sum_u p_C(u)\right)^2\le\frac{15Z}{16a_2}.
\]
Also
\[
 \sum_u p_C(u)^2\ge\frac{\ell}{144}
   -\sqrt{Z\left(\frac{15}{16\cdot25a_2}+\frac{17}{24a_4}\right)} .
\]
Indeed the harmonic expansion of $p_C^2$ on the unit sphere is its constant $1/144$, the term $(1/5)u^\top(C^2-I/16)u$, and the harmonic projection of degree four. This follows by applying the Laplacian to $(x^\top C x)^2$ and subtracting the degree-two harmonic times $|x|^2$ and the constant times $|x|^4$. For degree $j=2,4$, the orthogonal projection of $u^{\otimes j}$ to traceless symmetric tensors has squared norm $15/16,17/24$, respectively. Indeed its kernel on pairs of unit vectors is the monic zonal harmonic, since trace corrections lower the degree in the inner product. The constants are its values at one by the expansions in Section 3 of the paper. Thus the feature coefficient norms are bounded using $\|C^2-I/16\|_{\rm F}\le1$ and $\|C\otimes C\|_{\rm F}=1$. Apply Cauchy–Schwarz with the same harmonic energy bound $Z$.

The lower bound for the sum of squares is strictly greater than $15Z/(16a_2\ell)$, already at $\ell=2144$. Thus $p_C$ cannot be constant on the shortest lines. The traceless part of $E$ must vanish, and $E(x,x)=0$ then gives $E=0$.

Now $k L\cdot L\subseteq\mathbb Z$ and $k\delta<1$. In particular no pair of shortest lines has absolute inner product in $(1,1+\delta]$. The lines satisfy exactly the original inner product condition $t\in[0,1]\cup\{2\}$. Sections 2, 3, 5 and 6 of the [one-gap paper](onegap.pdf) now force all pairings on $S$ to be integral. Those sections use only that condition, lattice subtraction, $\ell\ge2144$ and the minimum squared length four. Generation was proved above. Thus $L$ is even and the density and uniqueness proof in Sections 7 and 8 of the paper applies.
