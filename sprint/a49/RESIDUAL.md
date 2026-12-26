# Parity distance 24 in dimension 28

Use the hypotheses and notation of [a16's partial result](../a16/TWENTY_FOUR.md).
I obtain a uniform upper bound **36560/32768** on center density in its
remaining cases, improving 38228/32768. Whether one can exceed one
in those cases remains open. New ingredients are a refinement of the
13-dimensional slice estimate and a Golay extension lemma for slices of
affine dimension at most 14.

For verification run these scripts from the root with assertions enabled.

    venv/bin/python -B sprint/a49/mixed.py
    venv/bin/python -B sprint/a49/supports.py
    venv/bin/python -B sprint/a49/transversal.py

The first two independently check a16's mixed-stock and support data.
[The third](transversal.py) checks the finite inequalities below.

## Setup

It suffices to bound the number of translates at separation squared
32. By a16 we may assume that all active labels are even. In fact in
the remaining cases the presence of an odd exclusive label costs at
most 35630 translates in total. The eight even labels form a complete
graph minus a perfect matching under adjacency at distance two. Each
label has two slices, each a 24-bit code of minimum distance eight.
After even replacement their first-block word parities agree, and
adjacent slices in the same stock have mutual distance at least six.
At a common label the two original direction spaces are orthogonal.

Use a16's classification by slice sizes $a\ge b$. A light label has
$a+b\le4096$. The others have type A when $b>1024$, B otherwise.
In particular a type B label has $a>3072$. Recall that a type A label
cannot be adjacent to a type B, because its larger slice lies in two
Golay cosets after even replacement and the smaller in one. Each
adjacent slice in the same stock has size at most 4096 minus the size
of the part in any one Golay coset.

## Two large slices in the same stock

Suppose two adjacent type A labels have larger slices in the same
stock. Their combined **larger-side** size is at most 5044.

Let $X$ be the larger of those two slices, after even replacement,
translated to contain zero. It has affine dimension at most 13, since
its opposite slice has size above 1024. The Golay and weight-two
cases of a16 give the stronger 4096 bound. Thus take
$X\subset C=G\cup(\delta+G)$, where $G$ is Golay and the minimum
weight in the second coset is four. Let $T_1,\ldots,T_6$ be its six
tetrads partitioning the coordinates, take $\delta=T_1$, and put
$D=C^\perp=G\cap\delta^\perp$. The space $D$ has size $N=2048$.
The tetrads are all in $\delta+D$, since their pairwise sums lie in
$G$ and are orthogonal to $\delta$. Let $W$ be the 64 weight-six
members of $\delta+G$. They select one element of each tetrad with
uniform independent choices on any three tetrads by a16's odd covering
argument. Write $w$ for one such member. Because $w\cdot\delta=1$,
$W\subset w+D$. Use the four counts

| counts in $X$ | first row | second row |
|---|---|---|
| in $G$ | $x$ in $D$ | $y$ in $w+\delta+D$ |
| in $\delta+G$ | $u$ in $\delta+D$ | $v$ in $w+D$ |

Here “row” groups the two classes interchanged by adding a tetrad.
We may exchange the rows and the two Golay cosets by translating in
$C$, and arrange $t=x+u\ge y+v$ and $x\ge u$. The counts $x,v$ are
opposite under addition of a transversal in $W$, as are $u,y$.

### Transversal estimate

For the uniform averaging operator between two $D$-cosets differing
by $w$, using steps in $W$, the nonconstant character multipliers
have absolute value at most $1/4$, except for the restrictions of
coordinate characters, where it is $1/2$. Indeed each character can
be represented by a word of weight at most four, after adding some
member of $G\subset D^\perp$ by Golay covering. Full tetrads are
trivial and triples in one tetrad reduce to singletons. For at most
three tetrads hit use the product $\prod_j(1-s_j/2)$ from a16, where
$s_j$ is the support size in tetrad $j$. For four singleton hits the
bound $1/4$ follows from the same triple independence. Changing the
origin in either coset changes only the signs of multipliers.

Write $p=x/N$, $q=v/N$. Let $f,g$ be the corresponding indicator
functions. Let $L$ be the span of the sums of pairs of tetrads, a
subspace of $D$ of size 32. For the 64 cosets of $L$ in the first
class let $\alpha$ be their occupancies as fractions of 32. Any two
different transversals differ on just two positions in each tetrad
where they differ, so are distinct modulo $L$. Consequently averaging
over $W$ gives each $L$-coset in the opposite class equal weight and
the operator kills centered functions constant on these cosets.

Use uniform probability measures in both classes. The squared norm
of the projection of $g$ on the coordinate characters is at most
$q/2$. They are odd under translation by the all-ones vector of $D$,
and the squared norm of the entire odd part is
$\mathbb E[(g(z)-g(z+\mathbf1))^2]/4\le q/2$.
The step average $Rg$ is zero on $f=1$, since weight six is forbidden.
Applying Cauchy–Schwarz to the centered average, subtracting from $f$
its conditional mean on each $L$-coset, gives
$$
 (pq)^2 \le (p-\mathbb E\alpha^2)
      \big((q-q^2)/16+3q/32\big).
$$
Two useful consequences are
$$
 v\le F(x):=\left\lfloor\min\left(
 \frac{N(5N-2x)}{5N+30x},\frac{5N(N-x)}{2N+30x}\right)\right\rfloor,
 \qquad
 \mathbb E\alpha^2\le p-\frac{32}5p^2 q .
$$
For the first use $\mathbb E\alpha^2\ge p^2$ in both orientations.
Both inequalities include zero counts. Likewise use $u,y$ and
occupancies $\beta$ for the second class of the first row.

### The six-cubes

The tetrad steps partition the first row into 64 copies of the
six-cube with parity classes corresponding to matched $L$-cosets.
On each such cube the selected vertices are independent. If the two
counts are $a=32\alpha,b=32\beta$, then
$$
 a^2+b^2\ge46(a+b)-720,\qquad
 5(a^2+b^2)\ge366(a+b)-6592.
$$
To check this, project both parity classes to the first five cube bits.
The $b$ points must avoid the closed radius-one neighborhood of the
$a$ points. Downward coordinate compression of the latter never
increases its neighborhood. Indeed replace sections $A,B$ by
$A\cup B,A\cap B$. The first new neighborhood section is the union
of the old ones, and the second is contained in their intersection.
Each nontrivial compression decreases the sum of weights, so it suffices
to check downsets. The script constructs all 7581 downsets by appending
every pair of nested lower-dimensional downsets.

Thus $t\le N$ by the matching along any cube axis. Put
$$
 L_*=\frac{\max(0,5(46t-64\cdot720),366t-64\cdot6592)}{64\cdot5120}.
$$
Summing the two upper moment bounds and using the lower bounds gives
$$
 L_*+\frac{32(vx^2+yu^2)}{5N^3}\le t/N. \tag{1}
$$

Suppose the two larger slices have combined size at least $H=5045$.
Then $|X|\ge\lceil H/2\rceil$. Applying the Golay bound to the other
slice and each part of $X$ gives $\min(x+y,u+v)\ge H-4096$.
For each $\lceil H/4\rceil\le t\le N$ and $\lceil t/2\rceil\le x\le t$,
the script checks
$$
 0\le y\le F(u),\qquad 0\le v\le F(x),\qquad
 y+v\ge\lceil H/2\rceil-t,
 \qquad x+y,u+v\ge H-4096.
$$
Whenever these are feasible, the minimum of $vx^2+yu^2$ is achieved
by taking the smallest feasible $v$ and then the smallest $y$, since
$x\ge u$. This contradicts (1).

### Consequence when type A occurs

Every adjacent pair involving an A has total at most 9140. For two
larger slices in the same stock this is $5044+4096$ if both smaller
slices are at most 2048. A label with both slices larger than 2048
has a combined bound with a neighbor of 8192, by a16. So do two
type A labels with their larger slices in opposite stocks, using the
Golay bound for each smaller slice. For A with light, take
$a+2048+4096$ if $a<2985$. Otherwise $a+4096+L(a)\le9140$ by a16's
spectral bound and the opposite slice's Golay bound.

Pair all labels by flipping two fixed bits. Without type B the total
is at most $4\cdot9140=36560$. If B occurs it must be antipodal to
each A, so there is just one of each. Their respective pairs with light
labels cost at most 9140 and $5120+4096$. The two remaining light
pairs cost at most 8192 each.

## Golay extension for the case without type A

**Lemma.** At a common label with $a\ge3277$ and $b>512$, the smaller
slice is contained in a Golay translate after even replacement.

The original affine direction $C_0$ of the larger slice has dimension
at most 14 by orthogonality. Dimension at most 13 is covered by a16.
If $C_0$ contains a coordinate unit vector, replacing that coordinate
to make the slice even gives an image of dimension 13 contained in
$C_0$, hence a Golay subspace there by a16. The opposite direction
lies in the same self-dual subspace. Assume henceforth that every such
image has dimension 14.

For any replaced direction $C$, each odd coset contains at most four
vectors of weight one or three. Otherwise their translates by the
larger slice are disjoint and lie in a single affine coset of size
$2^{14}<5\cdot3277$. The 512 odd cosets therefore have exactly four
each, since $24+\binom{24}3=2048$. The character argument of a16 gives
dual weights in $\{0,8,12,16,24\}$. This also holds for $D_0=C_0^\perp$,
since every vector other than all ones has some zero coordinate and
lies in the corresponding replaced dual.

We must extend $D_0$ to a Golay code. Put $D=D_0+\langle\mathbf1\rangle$,
still with the same weights, hence self-orthogonal, of dimension 10
or 11. Write $C=D^\perp$. For dimension 10, $C=C_0$ is already even.
The number $r_j$ of weight-$j$ members of $C$ satisfies
$$
 6r_2+r_4=\begin{cases}18&\dim D=10,\\6&\dim D=11.\end{cases}
$$
This follows by averaging $6K_2+K_4$ over $D$, which gives $-6$ on
weights 8, 12 and 16 and the same value at the two endpoints.

On $C/D$ the quadratic form $\operatorname{wt}(x)/2\bmod 2$ is
nondegenerate since its polar form is the dot product modulo its
radical $D$. Its sign sum is positive, by the character calculation
with $i^{\operatorname{wt}(x)}$ in a16. It is a sum of hyperbolic
planes. Indeed there exists a nonzero singular vector, and one may
choose a partner with dot product one, adding the first vector if
needed to make the partner singular. The plane has sign sum two,
so its orthogonal complement still has positive sign sum. Each maximal
totally singular subspace lifts to a doubly even self-dual 12-space.
If the lift lacks tetrads it is Golay.

Every such lift containing tetrads has at least six of them, with equal
incidence at all coordinates. For a lift $U$ and any positions $i,j$
let $n_s=\sum_{x\in U,\operatorname{wt}(x)=s}(x_i-x_j)$.
Complementation gives $n_{24-s}=-n_s$. Expanding the indicator of
$U=U^\perp$ into characters and extracting weight four gives
$$
 n_4=-\frac2{4096}\sum_{s=4,8,12,16,20} n_s K(22,3,s-1).
$$
Indeed in the generating function for this difference the two
distinguished bits give $-2(z_i-z_j)t$ for frequency $z$ with
different bits there. The other bits give
$(1-t)^{s-1}(1+t)^{23-s}$. The five polynomial values are
$512,0,0,0,-512$, so $n_4=-n_4/2$.

In quotient dimension two there are two nonzero singular points,
whose two lifts cannot both contain tetrads since $r_4\le6$ and
$D$ contains none. In dimension four identify the form $ab+cd$
with the determinant of a binary two-by-two matrix. Nonzero singular
points are products of a nonzero column and a nonzero row, making
a three-by-three array. Each row or column lifts to a doubly even
self-dual extension, adjoining the zero class. Points in different
rows and columns have polar product one.

Suppose all six extensions contain tetrads. Then $r_4=18,r_2=0$,
and on every row or column the six tetrads partition the 24 positions
by equal incidence. In fact every array entry contains exactly two
tetrads. Given a tetrad in one entry, consider any other row. Each
tetrad there outside its column must intersect it oddly. At most four
can do so, hence at least two lie in that same column. Applying the
argument from those entries back to the first row proves the assertion
since each column has six in total.

This situation is incompatible with the size of the slice in $C=C_0$.
Translate that slice to lie in $C$. Let $A$ be the matrix on $C$ whose
entry for $x,y$ is the number of odd words at distance one or three
from both. Its diagonal is 2048, its row sum 8192 by fourfold covering.
Its eigenvalues after dividing by 8192 are
$$
 2^{-23}\sum_{u\in z+D} H(\operatorname{wt}u)^2,\qquad
 H=K_1+K_3,
$$
one per character $z$ modulo $D$. Indeed the full-cube convolution
with the odd shell twice has multipliers $H^2$. Restricting its matrix
to $C$ averages these over the coset of $D$.

All nonconstant eigenvalues are at least $1/16$.

* On a nonzero singular class of $C/D$ two tetrads and their
  complements each give $H^2=512^2$.
* Any class of weight two modulo four has $H^2\ge32^2$ throughout.
  On an even coset outside $C$ half the vectors have that residue,
  since the representing character is nonconstant on $D$.
* For odd weights $j$, $H(j)^2\ge352+12(24-2j)^2$. The average
  of $(24-2j)^2$ is 24 on every coset of $D$, since $r_2=0$ makes
  each distinct-coordinate sign product have zero mean.

For a slice indicator of mean $p$, its quadratic form under this
normalized matrix and uniform measure on $C$ is $p/4$, since distinct
slice words have no common odd shell word. Thus
$p/4\ge p^2+(p-p^2)/16$, forcing $p\le1/5$ and size at most 3276.
This contradiction gives the desired Golay extension. Even replacement
preserves the opposite direction in that extension since it is even,
proving the lemma.

## Final count without type A

Group type B labels by the stock containing their larger slice,
with group sizes $i,j$. From [the support data](../a16/supports.json)
the maximum larger-side totals on $k$ even labels for $k=0,\ldots,8$
are bounded by
$$
 B_k=(0,4096,8192,11066,14511,17671,20831,24302,27774).
$$
For seven and eight use the six-label bound averaged over all
six-subsets. In the first group let $\ell$ count sizes $b\le512$
and $a'$ count labels with $a\ge3277,b>512$. Use $r,b'$ respectively
in the second group. If $a'b'>0$, then $a'=b'=1$. Indeed any two
such labels from opposite groups cannot be adjacent. Their smaller
slices satisfy the lemma, so adjacency would force total at most 8192,
contradicting both being heavy. Hence they must be antipodal.

The first group costs at most
$\min(B_i,3276i+820(a'+\ell))+1024i-512\ell$ and likewise for the
second. Adding $4096(8-i-j)$ for the remaining labels and checking all
integer counts gives at most 36348. This finishes the uniform bound.
