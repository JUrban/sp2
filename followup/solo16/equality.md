# Equality references in dimension 16

We work with radius-one balls, number density $1/16$, and even squared distances. The references found here are generally not lattices.

**Proposition.** Every periodic packing attaining the [even-distance theorem](even.md) is, after an isometry, an independent set in one of two root graphs.
* In $D_{16}^+$ it consists of two binary extended perfect codes lifted modulo $2\mathbb Z^{16}$, one in the integer coset and one in the all-half coset. The codes can be chosen independently.
* In $E_8\oplus E_8$ the set is periodic modulo $2(E_8\oplus E_8)$. The condition on each row and column is stated below.

In particular there are finitely many references up to isometry. In either ambient lattice every vacant site has exactly 32 occupied neighbors of squared distance two. They are the vertices of a 16-dimensional regular cross polytope centered at the vacancy. Every reference admits inversion around each occupied site.

The same list includes every globally perfect pattern as defined below. This last assertion will be useful when studying limits of large patches.

## 1. From equality to a unimodular ambient lattice

For a full even lattice $L$ write $d=\operatorname{covol}(L)$ and $R$ for the number of roots (vectors of squared length two). Let $c=32$ if the roots include an orthogonal frame of size 16, and $c=31$ otherwise. We proved
\[
 d(1+R/c)\ge16.
\]
At each lattice site $z$ an independent set $X\subset L$ avoiding root differences satisfies
\[
 c\,1_X(z)+\sum_{\alpha\text{ root}}1_X(z+\alpha)\le c.             \tag{1}
\]
Call a pattern perfect if both inequalities are equalities, the second one at all sites. A periodic independent set of number density $1/16$ is perfect since one can average over a period, and all its periods belong to $L$. This applies to every full even ambient lattice containing a translate of the packing.

With no roots, perfection means $X=L$ and $d=16$. With roots, equality requires a full frame by the strict inequality in the no-frame case of the global proof. At a vacancy the 32 occupied neighbors in (1) must form 16 antipodal pairs about the vacancy, by the equality case of the Gram matrix estimate in [the global proof](even.md). For every $p\in X$ and every root $\alpha$, the vacancy $p+\alpha$ therefore forces $p+2\alpha\in X$. Thus even a perfect pattern given without periods is periodic under the doubled root lattice. It has density $1/16$ by averaging (1).

In the rootless case we first pass to an even overlattice of index two. The discriminant group $L^*/L$ has order 256. If it has an element $z+L$ of order $2^a\ge8$, the order-two class represented by $2^{a-1}z$ has even squared norm because $2^a|z|^2$ is integral. Otherwise the exponent is at most four, so its order-two torsion space has dimension at least four over $\mathbb F_2$. On this space the squared norm modulo one is additive with values in $\{0,1/2\}$ because twice each pairing is integral. On its kernel, of dimension at least three, squared norm modulo two is a quadratic form. It has a nonzero zero. Indeed if it took value one on every nonzero vector, the polar form would pair a fixed nonzero vector to one with each of two further basis vectors and also with their sum, contradicting bilinearity. Adjoin a representative of the resulting class to $L$. This gives the desired even overlattice. Its covolume is 8, so it has roots, and since $X$ is still optimal it has a full frame as well.

Use this frame as $\sqrt2 e_1,\ldots,\sqrt2 e_{16}$. Integrality and evenness put the ambient lattice in the form
\[
 \frac1{\sqrt2}\left(C+2\mathbb Z^{16}\right)
\]
for a doubly even binary linear code $C$. Here doubly even means each weight is divisible by four. Such a code is self-orthogonal, by the formula for the weight of a sum. It extends to one of dimension eight. To see this, fix a doubly even self-dual code $H$ of dimension eight, for example the direct sum of two codes of affine functions on $\mathbb F_2^3$. For $\dim C<8$ we have
\[
 \dim(H\cap C^\perp)=8-\dim C+\dim(C\cap H)>\dim(C\cap H).
\]
Adjoining a vector of $H\cap C^\perp$ outside $C$ preserves double evenness. Iterate. The resulting ambient lattice $M$ is even unimodular, and $X$ is perfect in it.

The usual [ADE classification of simply laced root systems](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec_full.pdf) now suffices. For convenience the counts of roots per rank are $j+1$ for $A_j$, $2(j-1)$ for $D_j$ and $12,18,30$ for $E_6,E_7,E_8$. In rank at most 16 they are at most 30, with equality only at $D_{16}$ and $E_8$. Perfection forces $R=480$, so the root system is $D_{16}$ or two copies of $E_8$. The second already gives a unimodular lattice. In the first case $M$ is an even index-two extension of $D_{16}$. The nontrivial cosets of $D_{16}$ in its dual are the odd-sum integers and the two all-half cosets. Only the all-half choices are even, and a coordinate reflection swaps them. This gives
\[
 M=D_{16}^+=D_{16}\cup(h+D_{16}),\qquad h=(1/2,\ldots,1/2).
\]

## 2. Two extended perfect codes

Roots in $D_{16}^+$ lie in the integer coset. Each of the two cosets has occupied fraction $1/16$ by averaging (1) separately, with periods $2D_{16}$. In either coset subtract its origin ($0$ or $h$) and reduce modulo two. Each even binary word lifts to two classes modulo $2D_{16}$, distinguished by the sum of the integral lift correction modulo two after division by two.

If two words differ in exactly two positions, every pair of lift classes admits representatives differing by a root. Indeed choose signs on those two coordinates to obtain the desired parities. Therefore the occupied words have minimum Hamming distance four. The 16 odd binary neighbors of each such word are disjoint from those belonging to the other occupied words. There are $2^{15}$ odd words, so at most 2048 occupied words. Since there are $2^{16}$ classes modulo $2D_{16}$ per coset, achieving occupied fraction $1/16$ requires 2048 words and both lifts of each. Thus the set in this coset consists of **all** lifts modulo $2\mathbb Z^{16}$ of an even code $C_i$ of size 2048 and minimum distance four. These are precisely the even extended perfect codes here, each odd word having a unique neighbor in the code.

Conversely arbitrary choices of two such codes give density $1/16$ and no forbidden differences. Between the two cosets every squared distance is at least $16/4=4$. All squared distances are even by integrality of $M$ and evenness of its norms.

For each code the adjacency operator of the binary cube sends $1_{C_i}$ to the indicator of the odd words. The Walsh characters $(-1)^{\sum_{j\in S}x_j}$ have eigenvalue $16-2|S|$, so the Fourier support of $1_{C_i}$ has weights only $0,8,16$. All are even, hence the code is closed under complementation. This makes the all-ones vector a period of $X$. Since $2\mathbb Z^{16}$ is also a period lattice, every vector of $2M$ is a period. As $-M=M$, inversion about 0 and then about any $p\in X$ preserves the packing. The same Fourier calculation shows that within either code the sign vectors have zero mean and identity second moment.

As an example of nonuniqueness, use for $C_0$ the binary code of words indexed by $a\in\mathbb F_2^4$ satisfying
\[
  \sum x_a=0,\qquad \sum x_a a=0
\]
over $\mathbb F_2$. It has dimension 11 and avoids weight two. For $C_1$ transpose just two coordinates of $C_0$. This gives a distinct code since a word supported on an affine plane through just one of these coordinates leaves $C_0$ under the transposition. The resulting packing contains 0 and $h$, yet translation by $h$ does not preserve it. Hence it is not a lattice.

## 3. Two E₈ factors

Here $M=E_8\oplus E_8$ is generated by roots. The doubled root periods give $2M$, hence inversion around every site of $M$. A reference can be specified by a binary array on $(E_8/2E_8)^2$, a $256$ by $256$ array. Require that every occupied entry have no occupied root neighbor and that every vacant entry have 16 occupied root neighbors in its row and 16 in its column, counting all 240 signed root steps in each factor separately, with multiplicity.

Indeed all roots are supported on one factor. In an orthogonal frame exactly eight axes must come from each factor. This proves necessity. Conversely the stated row and column conditions give (1) with equality, and hence the claimed density. Since $M$ is even there are no other short differences to check. Every row and column has an occupied entry, a fact used in the [rigidity proof](perfect-rigidity.md).
