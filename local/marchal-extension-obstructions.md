# Constraints on a direct extension of the four-dimensional local method

With unit balls, normalize the center separation to two. Jaswal's four-dimensional argument couples an inequality for Voronoi cells truncated at radius $\sqrt2$ to a local bound $\sum_{y\ne x}K(|y-x|)\le24$, for a nonnegative radial weight with $K(2)=1$. The weight is positive for $2\le s<2.572729\ldots$. The packing $\sqrt2D_4$ attains both bounds. [Jaswal, §§1.2, 1.5 and Lemma 2.2](../papers/jaswal-sphere-packing-dimension-4.pdf).

## A forced cutoff for any local bound with the root-system budget

Let $R$ be a set of $N$ vectors of length $\sqrt2$ with pairwise distances at least $\sqrt2$. Start with the center at the origin and the contacting centers $\sqrt2 R$. If $u$ is a unit vector and $M=\max_{v\in R}\langle u,v\rangle$, every additional center $su$ with $s\ge\max\{2,2\sqrt2 M\}$ is compatible with this configuration. Indeed,

$$|su-\sqrt2v|^2=s^2+4-2\sqrt2s\langle u,v\rangle\ge4.$$

A universal local inequality $\sum_{y\ne x}K(|y-x|)\le N$ with $K\ge0$ and $K(2)=1$ therefore requires

$$K(s)=0\qquad\text{for all }s\ge\max\{2,2\sqrt2 M\}.$$

The following choices give explicit cutoff constraints.

| Contact configuration | Budget $N$ | Direction $u$ | $M$ | Forced zero from |
| --- | ---: | --- | ---: | ---: |
| $D_5$ | 40 | $(1,1,1,1,1)/\sqrt5$ | $2/\sqrt5$ | $4\sqrt{2/5}$ |
| $E_6$ | 72 | $(e_6+e_7+e_8)/\sqrt3$ | $\sqrt3/2$ | $\sqrt6$ |
| $E_7$ | 126 | $(e_1+\cdots+e_6)/\sqrt6$ | $2/\sqrt6$ | $4/\sqrt3$ |

For $D_5$, the roots are $\pm e_i\pm e_j$, $i\ne j$. For the other rows, realize the roots in the eight-dimensional set consisting of all $\pm e_i\pm e_j$ together with all vectors $(\pm1/2,\ldots,\pm1/2)$ with an even number of minus signs. Its vectors have length $\sqrt2$ and distinct vectors have dot product at most one. For the half-integer vectors this follows from even Hamming distance, and for pairs including an integer vector it follows by inspecting its two nonzero coordinates.

- Intersect with $x_6=x_7=x_8$ for the $E_6$ row. There are 40 integer roots supported on the first five coordinates and 32 half-integer roots, 16 for each common sign in the last three coordinates. The maximum in the indicated direction is attained by taking three positive signs there.
- Intersect with $x_7+x_8=0$ for the $E_7$ row. There are 60 integer roots supported on the first six coordinates, two integer roots supported on the last pair, and 64 half-integer roots. Each half-integer root has an odd number of minus signs in the first six coordinates, whose sum is thus at most two. The integer roots supported on the first six coordinates attain the same maximum two for that sum.

All three thresholds are below $2.572729$. For example, the largest threshold $4\sqrt{2/5}$ is smaller than $2.53$, as its square is $32/5<2.53^2$. Thus the original weight violates each proposed local bound, regardless of the volume inequality. Any replacement with those budgets must also prove the corresponding kissing-number upper bound, since $N+1$ touching centers would each count one.

## The four-dimensional truncation argument already changes in dimension five

The packing $\sqrt2D_5$ has an empty hole centered at $q=(1,1,1,1,1)/\sqrt2$ of radius $\sqrt{5/2}$. Every center is of the form $\sqrt2z$ for an integer vector $z$ with even sum, and each coordinate contributes at least $1/2$ to the squared distance from $q$. Equality occurs at each of the 16 allowed vertices of the unit coordinate cube. As $\sqrt{5/2}>\sqrt2$, truncating Voronoi cells at $\sqrt2$ discards a neighborhood of this hole even in the candidate extremizer.

Increasing the cutoff to cover this hole loses the affine-independence lemma used for the four-dimensional flags. The center $\sqrt2 e_1$ has ten nearest packing centers $\sqrt2(e_1\pm e_i)$, $1\le i\le5$, all on a sphere of radius $\sqrt2$. They are mutually separated by at least two and affinely dependent, so any cutoff large enough for $q$ includes them strictly in the range of radii where the four-dimensional lemma requires affine independence. A direct extension must account for such nonsimplicial cells or recover the volume outside a smaller truncation radius.
