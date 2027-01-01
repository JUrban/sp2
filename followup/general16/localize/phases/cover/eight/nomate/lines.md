# The even case of the contact count without complementary supports

Use the signed half-word coordinates of [the contact paper](../finish/unitwindow.pdf). V is binary four-space. For a signed half-word $y$ on an affine hyperplane $H$, let $f$ be its normal and $b$ the sum of the positions carrying a negative sign. We require an odd number of these, so $H=\{i:f(i)=f(b)\}$. Write $q(f,b)=f(b)$.

**Lemma.** Let $Y$ be a collection of these words with pairwise nonpositive products. Suppose the supports intersect pairwise. If all squared distances within $Y$ are even, then $|Y|\le16$. In particular at most eight mutually orthogonal lines can occur, even without the parity hypothesis on $Y$.

**Proof.** The labels lie in a translate of a totally singular space $W$, by polarizing the vanishing of $q$ on all differences. Write $A$ for the image of $W$ under the first projection and $N=A^\circ$ in $V$. We can put the labels in
$$
                   (f_0+A)\times N.
$$
Indeed $W$ lies in the sum of the graph of an alternating map $T:V^*\to V$ over $A$ and $0\times N$. Use the alternating pairing given by evaluating first components on second components of lifts in $W$, and extend its alternating matrix from a basis of $A$ to all four dimensions. The shear adding $Tf$ to $b$ is realized by flipping signs on binary planes. Their intersections with an affine hyperplane have even size, and a plane of directions $u,v$ adds $f(u)v+f(v)u$ to the sum of the negative indices. Such shears generate all alternating maps. Finally index translation can remove any common second component since each negative subset has odd size. These operations preserve all the hypotheses.

The absence of complementary supports allows just one hyperplane per normal in use. If all supports have a common coordinate, each of the two signs at that coordinate occurs at most eight times. Indeed the squared norm of the sum of $n$ such words is at least $n^2/4$ and at most $2n$. In particular if $f_0\in A$ the origin is a common coordinate. Assume now $f_0\notin A$, so $r=\dim A\le3$. If $r\le1$ there are at most two supports and they meet.

If $r=3$ then $|N|=2$ and every hyperplane in use meets every fiber of $V\to V/N$ in one coordinate. Project the eight signs in a word to these eight fibers. The negative subset in the quotient has odd size and sum zero, with just $16$ possibilities (four independent binary conditions). Two words with identical projected patterns have positive product on their nonempty intersection. This gives the bound.

Suppose $r=2$. Choose coordinates $(z,s,t)$ with $z\in V/N$ and $s,t$ binary, so that $s=f_0(i)$, and the supports have the form
$$
                s=a(z)+\delta_a,\qquad a\in (V/N)^*.
$$
If the constants on the occurring normals fit an affine function of $a$, there is a common coordinate. Otherwise all four occur and the constants sum to one. At each $z$ the four selected $s$ bits split three to one. Each support takes the minority bit at exactly one $z$. In fact any two rows agree twice. A row is in agreement with the other three a total of six times, twice at each majority position and zero at a minority position.

At each $(z,s)$ apply the two-coordinate normalized Walsh transform in $t$. A word now has one entry of magnitude $1/\sqrt2$ per $z$. The choice of Walsh output is determined by the parity of the number of minus signs on the pair. Those four parities have odd sum and the selected indices $z$ add to zero since $b$ projects to zero. The only possible patterns are the singleton at zero and its complement.

Fix either pattern. At each $z$ call the axis of the majority $s$ common, and the other private. Every word now uses the common axes at three positions and a private axis at the fourth. It prescribes three signs in the binary cube of four common signs. These edges of the cube are disjoint. If two prescriptions agree on their shared positions then different supports give a positive product from two common axes. Equal supports would give at least three agreeing contributions with at most one disagreement, again positive. There are at most eight edges in each pattern, proving the bound.

For the consequence on lines, take both signs on the orthogonal lines. Opposite words keep the same negative-index sum, since the sum of all indices of a hyperplane is zero. All squared distances are even. This proves the consequence. $\square$

## Implication for counterexamples

Choose a maximum collection maximizing also the number of opposite pairs. A line with no nonorthogonal neighbor occurs with both signs. The graph on remaining words with edges for strictly negative products satisfies $|N(S)|>|S|$ for each nonempty independent set $S$. Otherwise remove its neighbors and add the negatives of all its members, improving one of the two objectives. In particular no remaining component is bipartite, and minimum degree is at least two. If the whole collection has more than sixteen, some remaining component contains an odd squared distance. Whether the bound survives without the even hypothesis remains open here.
In fact every remaining component has an odd squared distance. Edges between unpaired words have product $-1$ or $-1/2$. If an odd cycle used only products $-1$, the squared length of its vector sum would be at most zero. This is impossible since twice a word has coordinate sum two modulo four. Thus the product-$-1$ edges form a bipartite graph. This also proves that an extremal counterexample contains a subcollection of nine with all pair products in $\{0,-1/2\}$, by coloring the product-$-1$ graph and putting the two members of every opposite pair in separate colors.
