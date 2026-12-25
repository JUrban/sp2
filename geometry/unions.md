# How many independently rotated checkerboard lattices fit together?

Use minimum separation $\sqrt2$. Take disjoint isometric copies of the full-dimensional lattice $D_j$ with arbitrary translations and rotations. The following table gives **the maximum number** of such copies whose union is a packing, including attainability.

| Dimension $j$ | Maximum number $k$ | Sharp number density of the union |
|---|---:|---:|
| 5–7 | 1 | $1/2$ |
| 8–11 | 2 | $1$ |
| 12–13 | 4 | $2$ |
| 14 | 8 | $4$ |
| 15 | 16 | $8$ |

At dimensions 8, 12, 14 and 15, every maximizing union lies in a single translated and rotated half-integer grid. In fact one may use the axes and offset of **any** constituent lattice to specify that grid. We also obtain a sharp extension in one higher dimension for unions with common half-integer shifts.

## Counting axes in an arbitrary collection

Consider $k$ copies. In the notation of the [three-frame proof](rotated-layers.md), let $m$ range over the multiplicities of all distinct unoriented coordinate axes. Their sum is $jk$. For each pair, the squared internal distance is at least two. Apply the rounding and averaging argument there to its two frames. Each unshared coordinate costs at most $1/8$, and a shared coordinate costs at most half the distance of the offsets on the circle. An axis of multiplicity $m$ thus contributes at most $\lfloor m^2/4\rfloor/4$ across the sharing pairs, by the random half-circle cut in [the five-frame proof](line13/README.md). Hence
$$
 k(k-1)\le\frac j8 {k\choose2}
   +\frac18\sum_{\rm axes}\lfloor m/2\rfloor
 \le\frac{jk^2}{16}.
$$
Thus $k\le16/(16-j)$. This gives the table except at $j=11,13$. Three copies at $j=11$ contradict the [three-frame lemma](rotated-layers.md), since the projected gaps can be taken to be zero. Five copies at $j=13$ violate the [trace bound for five frames](line13/README.md), which gives $\sum\lfloor m/2\rfloor\le2j$ in any internal dimension. Indeed $20>13(10+2)/8$.

At $j=8,12,14,15$ equality holds throughout the counting argument at the indicated maximum. In particular every shared coordinate of every pair must be tight in $w(a)\le a/2$, forcing residual zero or $1/2$. For any unshared coordinate the mean of $w$ must be exactly $1/8$. The function here is $5a^2/(1+8a)$ as in the three-frame proof. Its mean is strictly smaller for odd orders greater than one. For even orders and the full circle equality in the mean requires $a$ always zero or $1/2$ by strict pointwise inequality elsewhere. Thus each coordinate of every site of every copy is a half integer in the chosen frame relative to the chosen origin. The argument can start with any constituent copy. Also all axis multiplicities are even and each shared axis has equally many offsets of each of the two allowed types, by equality in the counting bound.

## Attainment

It suffices to realize the first dimension of each row by a common set of axes. Extra coordinates can be appended by using zeros in every offset and taking the higher-dimensional $D_j$. For $k=2^m$ with $1\le m\le4$, take $2^{4-m}$ copies of every nonzero vector in $\mathbb F_2^m$ as a list of coordinate labels. Its length is $16-2^{4-m}$. Each of the $2^m$ binary linear functions gives one word by evaluation on this list. Distinct words differ in exactly eight positions. For each word take the translate of $D_j$ by half that word. Every difference between two copies has at least eight half-integer coordinates, hence squared length at least two. This proves sharpness.

## Layer extension with a common grid in dimensions 14–16

Let $j=13,14,15$. Use a line of heights and fibers that are translates of $D_j$ by half-integer vectors in common coordinates, allowing a fixed overall translation. There is no restriction on the heights or the number of shifts used at each height. The sharp upper **number densities** in dimension $j+1$ are respectively $4,8,16$.

Indeed squared internal distances are multiples of $1/4$. For heights differing by less than $1/2$, squared internal separation must exceed $7/4$ and is therefore at least two. Consequently in any interval shorter than $1/2$ the shifts can be superimposed at one height and the table bounds their count by $k$. Counting and multiplying by the fiber number density $1/2$ gives $k$ as the full density bound.

Here are matching configurations. Use the words from the preceding construction with $m=2,3,4$ respectively, appending one zero coordinate when $j=13$. Call the set of half-words $A$. At height $i/2$ place all shifts in $iv+A$ with $v$ half of the following binary word.

* For $j=13$, take two ones on each block of four repeated labels, and one in the appended coordinate.
* For $j=14$, take one on each block of two repeated labels.
* For $j=15$, take all ones.

Across adjacent levels the differences have at least seven half-integer coordinates, because adding any linear word preserves those block counts in the first two cases and leaves either seven or fifteen ones in the last case. Across two levels $2v$ has odd integral sum, and adding a difference of two distinct half-words leaves eight half-integer coordinates. This ensures squared internal distance at least one, as needed. Three or more steps give enough separation from the line alone.
