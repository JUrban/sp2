# A 17-dimensional layer theorem allowing incomplete bundles

Use separation $\sqrt2$ and let $D_{16}^+=D_{16}\cup((1/2,\ldots,1/2)+D_{16})$. Consider layers above a line, each a translate of $D_{16}^+$ by a half-integer vector in common coordinates, after one overall isometry. The heights are arbitrary, with arbitrary multiplicities. The sharp upper number density is **$16\sqrt2$**, hence the sharp center density is **$1/16$**. In particular there is no requirement of [a full bundle](layers.md) at a height. The shift set is allowed to use both parities.

The ingredient is the following elementary binary code bound.

**Lemma.** A binary code of length 16 with minimum distance at least 7 and closed under complement has at most 32 words.

Indeed each word and its complement determine a line represented by a sign word $x\in\{\pm1\}^{16}$. Any two distinct such lines have $|x\cdot y|\le2$. If there are 17 lines, choose that many representatives. Hamming weight parity is unchanged by complementation. Two representatives of the same parity are orthogonal, and opposite parities have inner product $\pm2$. Their Gram matrix is
$$
 G=\begin{pmatrix}16I_p&2B\\ 2B^T&16I_q\end{pmatrix},\qquad
 p+q=17,\quad p\le q,\quad B\in\{\pm1\}^{p\times q}.
$$
By singularity $BB^T$ has eigenvalue 64. Its trace is $pq$, leaving $R=pq-64$ for the remaining eigenvalues. Thus the only possible $p$ are $6,7,8$, with $R=2,6,8$ respectively.

For rows $i,j$ of $B$ let $d_{ij}$ be their Hamming distance minimized over sign reversal, and set $S=\sum_{i<j} d_{ij}(q-d_{ij})$. The sum of principal minors of order two of $BB^T$ is $4S$. In terms of the eigenvalues,
$$
 64R\le4S\le64R+R^2/2.
$$
Partition the rows into classes up to sign. Each pair in different classes contributes at least $q-1$ to $S$. The upper limits on $S$ are $32,100,136$ after rounding down, allowing at most $3,11,17$ pairs from different classes respectively. One class alone is impossible by $S>0$.

* For $p=6$ there are at least five such pairs, impossible.
* With two classes of sizes $a,b$, the rank of $B$ is two, giving $ab\,d(q-d)=16R$ for their distance $d$. For $p=7$ only $6+1$ with $d=2$ works. For $p=8$ only $4+4$ with $d=1$ works.
* With at least three classes, the pair limits leave only $5+1+1$ at $p=7$ or $5+2+1,6+1+1$ at $p=8$, by counting $\sum_{a<b} n_a n_b$ for the class sizes $n_a$. Among three distinct classes some distance is at least two, since distance one changes weight parity when $q$ is even, and in either dimension two distinct one-bit changes from a row have distance two up to sign. This increases the minimum contribution by at least $q-3$ for each affected pair. Thus $5+1+1$ gives $S\ge11\cdot9+7>100$ and $5+2+1$ gives $S\ge17\cdot8+6>136$. For $6+1+1$, a distance of at least two from the large class gives $S\ge13\cdot8+6\cdot6>136$. Otherwise both small classes are at distance one from it and distance two from each other, giving $S=12\cdot8+14<16R$.

There are two cases left, each fixed by its sizes and distance up to row and column signs and permutations. They fail because $G$ must be the Gram matrix of an integer sign matrix with 16 columns.

For $p=8$ use $B$ with all entries $+1$ except four $-1$ entries in the first column. Deleting the first row and column of $G$ gives determinant $7\cdot2^{58}$, impossible for an integer square.

For $p=7$ use $B$ with all entries $+1$ except two $-1$ entries at the beginning of its last row. Call the representatives $A_1,\ldots,A_7,B_1,\ldots,B_{10}$ in order. A null vector of $G$ gives
$$
 6\sum_{i=1}^6 A_i+4A_7=4(B_1+B_2)+5\sum_{i=3}^{10}B_i .
$$
Negate coordinates if needed to make $A_7$ all positive. In a single column let $u,b,c$ be the sums of the six $A$ entries, the first two $B$ entries and the last eight $B$ entries. They are even integers satisfying $6u+4=4b+5c$. Delete the first row and column from $G$ to get $G'$, of determinant $9\cdot 2^{58}$. The 16-entry column $v$ after that deletion must satisfy $v^T(G')^{-1}v=1$, since the remaining square matrix $M$ satisfies $G'=MM^T$. For $u\ge0$ the displayed linear relation leaves only $(u,b,c)=(4,2,4)$ or $(6,0,8)$. The quadratic expressions are $7/8$ and $5/8$, respectively, regardless of which first-row entry was deleted. The [exact check](check.py) includes these small rational calculations. Thus $u<0$ in every column, contradicting orthogonality of $A_7$ to the first six $A_i$. This proves the lemma.

## Applying the lemma

In any height interval shorter than $1/\sqrt2$, two constituent $D_{16}$ cosets must have squared internal separation greater than $3/2$. Doubling their offsets and reducing modulo two gives distinct phase words at Hamming distance at least seven. Indeed a differing bit costs $1/4$ in squared distance and lets us correct parity for free. When all bits agree the internal squared distance is at most one. These words come in complementary pairs by hypothesis. Thus the interval contains at most sixteen $D_{16}^+$ layers, each of number density one in its span. Uniform cube counts give the asserted bound.

For attainment let $C$ consist of all binary affine functions on $\mathbb F_2^4$ evaluated at the 16 points, and $b$ the word of $x_1x_2+x_3x_4$. Put the $D_{16}$ cosets with phase words $C$ at even multiples of $1/\sqrt2$ and $b+C$ at odd multiples. Choose the integer parts so each pair of complementary words represents one $D_{16}^+$ layer. In fact the literal half-words work since all words have even weight. At each height the Hamming distances are 8 or 16. Between adjacent heights they are 6 or 10 by the sign-sum factorization at the end of the [covering proof](covering.md). At greater height differences the line alone suffices.
