# No uniform gap when the subspace argument fails

[Six-page proof, Section 4](../sandwich/sandwich.pdf) · [Integer matrix](matrix.txt) · [Standard Python check](check.py) · [Log](check.log) · [Complementary result at equality](../sandwich/README.md)

**Proposition.** There is a fixed binary pattern of eight translates in dimension sixteen, of binary rank six and with no extra periods, having the following properties. It admits metrics giving separation exactly two and volume per site arbitrarily close to sixteen from above. In all these metrics the largest subspace avoiding the labels of vectors shorter than two has size four. At the limiting metric there is such a subspace of size eight. The labels of short vectors span dimension six throughout.

This addresses a possible inference from [the reader's subspace question](../plan.md). The failure of the shortcut does not by itself give a positive uniform margin in the density estimate, even with both the code and the set of short labels fixed. A strict pointwise inequality is still possible. The example uses no unproved sphere packing bound.

## Sites and labels

Use two blocks of eight coordinates indexed by $\mathbb F_2^3$ in increasing binary order, $0$ through $7$. Put
$$
 M=(D_8\oplus D_8)\cup(h+D_8\oplus D_8),\qquad h=(1/2,\ldots,1/2)
$$
where $D_8$ consists of integer vectors of even coordinate sum. This is an even lattice of covolume two. Indeed $2h$ has even sum in each block. Also $h^2=4$ and $2h\cdot x$ is even on the integer part. On each block of the integer part label $x$ by $\sum_i x_i i$ in binary arithmetic. Give $h$ label zero, a consistent choice since the sum of all eight indices is zero. This defines a homomorphism onto $V=\mathbb F_2^3\oplus\mathbb F_2^3$. Let $\Lambda$ be its kernel.

Use as code $C$ the graph of the permutation with values
$$
         (0,7,6,3,2,4,1,5).
$$
It contains zero, spans $V$ and sums to zero, as one can check immediately. Its unique nontrivial affine dependence consists of all eight points, since the rank of the augmented columns is seven. Thus the 28 unordered pair sums are distinct and the code has trivial translation stabilizer. The preimage of $C$ has integer span $M$, full period group $\Lambda$ and volume per site $64\cdot 2/8=16$. Its difference labels are exactly $A=C+C$, of size 29. The labels of vectors of square two are precisely the 14 nonzero elements of the two axes of $V$ since all such vectors are integral and have two unit entries in one block. Denote this set by $R$. It avoids both $A$ and the diagonal three-space. At this metric the packing and that packing sublattice both have volume sixteen per site.

A subspace contained in $A$ has size at most four. Identify nonzero elements of $A$ with edges on the eight points. Two disjoint edges sum to a four-set, which cannot represent an edge or zero by the affine dependence. Two intersecting edges in the subspace force the third edge of their triangle. No further edge meets all three. Conversely every triangle gives a subspace of size four.

## Changing the metric

Use the symmetric integer matrix $Z$ from the file in these coordinates. For $0<t\le1/4096$ use squared lengths
$$
 Q_t(x)=|x|^2+t x^\top (Z-I/4)x.
$$
This is equivalent to applying a single invertible linear map to all the sites. The operator norm of $B=Z-I/4$ is at most 165 by the absolute row sums. Thus $Q_t$ is positive definite, every vector of original square two still has square below four, and all vectors of square at least six have square above four.

For the shell $|x|^2=4$, the integer check gives
$$
 \min_{\pi(x)\in A}(2x)^\top Z(2x)=4,
 \quad
 \max_{d\notin A\cup R}\ \min_{\pi(x)=d}(2x)^\top Z(2x)=-4.
$$
Here $\pi$ is the labeling map, and both minima are taken on this shell. The signed vectors checked are the coordinate axes of length two, all four-element supports with even intersection with each block and arbitrary signs, and half-sign vectors with an even number of minus signs in each block. These exhaust the shell by the coordinate and parity constraints. In particular every nonzero vector of allowed label has $Q_t\ge4$, with equality somewhere. Every other label occurs below four. Thus for every indicated $t$ the forbidden labels are exactly $V\setminus A$ and no three-dimensional subspace avoids them.

Finally $\operatorname{tr} B=280$. Applying $\log(1+y)\ge y-y^2$ for $|y|\le1/2$ to each eigenvalue gives
$$
 \log\det(I+tB)\ge t(280-16\cdot165^2 t)>0.
$$
Hence the volume per site $16\sqrt{\det(I+tB)}$ is greater than sixteen and converges to sixteen. This proves the proposition.

Run the following command in this directory.

~~~sh
python -ISB check.py
~~~

## Origin

A search for the stronger property of having a subspace inside the actual sumset led to record 5274 in [Pottonen's 15-bit file](https://pottonen.kapsi.fi/codes/). After parity extension and reduction by the translation kernel it gives the eight-point pattern here, up to labeling. The proof above uses only the displayed permutation. I chose one vector of square four for each of the 21 additional labels and used linear programming to lengthen all packing contacts while shortening these chosen vectors. The rounded witness was checked on all 31,200 shell vectors, so none of the search data are needed.
