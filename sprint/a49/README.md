# Independent audit of the 28D two-stock and 4D global arguments

I found **no gap** in the stated restricted results of
[a16](../a16/README.md) through commit `87a9081` or the
[4D global inequality](../a08/GLOBAL.md) through `d6cf081`.
The [replay](replay.log) contains the authors' checks followed by the
independent ones. Only the isometric uniqueness statement in 28D and
the application of the 4D inequality to an absolute occupied density
require external classification or count inputs. I have not independently
verified those inputs or any priority claims.

## Strengthenings

* For the full all-even/all-odd family in 28D the stability threshold
  can be lowered from $32238/32768$ to **$32199/32768$**. Every packing
  strictly above this latter threshold is contained, at the level of
  centers, in a density-one maximizer. The new three-point certificate
  below also gives $A(28,8)\le32158$.
* For [parity distance 24](RESIDUAL.md), the only distance between
  two coordinate-parity patterns where a16's density-one upper bound
  is incomplete, the residual upper bound improves from $38228/32768$
  to **$36560/32768$**. The question of exceeding one there stays open.
* [The 4D note](FOUR.md) verifies twenty times the stated flag margin,
  derives the coefficient **$5430/29999$** in the cubic-count inequality
  and obtains linear stability towards the regular root star, with a
  non-effective constant. Equality in the strengthened inequality
  characterizes the reference packing among nonempty periodic packings.

These results leave the unrestricted 28D density open. The 28D
hypothesis is periodicity by $4D_{28}$ and integer centers in at most
two prescribed coordinate-parity patterns. The stability threshold
uses *complementary* patterns. The 4D inequalities themselves are for
arbitrary finite sets at separation at least two.

## Audit details

**Two stocks.** In a changed same-stock coordinate either sign of
the displacement two can be chosen to realize the prescribed high-bit
parity. In the opposite stock, a displacement of magnitude one costs a
high-bit change precisely for $(u_i,v_i)=(1,0)$. Thus the four-corner
orthogonality is necessary. It is also sufficient by separation of the
bilinear term on orthogonal affine spans. The covolume and radius
scalings give $M/32768$ at separation squared 32. I recomputed the
seven low-radius cases and the matching circulant code and dual, using
both signs of the cyclic shifts of the seed independently.

The even replacement is linear, injective on the code and preserves
the minimum-distance lower bound. The folded-cube inertia argument uses
a minimal odd dependency, so every smaller dependency would contradict
minimality either directly or after taking its complement. The Fourier
majorant has the correct endpoint mass and the even annihilator shift
is valid on the specified hyperplane. The clique vectors in a16 need
only have pair distances at most six, which holds for all the listed
types. In the rank-22 exceptional case, the extra-bit pair contributes
either $x-1$ tetrads and one pair or $y$ tetrads, so the claimed
$\min(x,y)$ lower bound is valid. The alternate coset proof below
also certifies the exceptional case. The threshold is strict. The
half-span argument and the parity extension across the two spans do
not require a classification of binary linear codes.

**Mixed supports.** The quadratic kernel at positive label distance
is available regardless of the parity choices. For zero label distance
the largest possible extra squared cost is eight when $t>0$. The
even replacement must use the first block and need preserve only the
affine *dimension sum* per common label, which it does. The larger
and smaller stock names can be interchanged after deleting to exactly
32768 words. Moving coordinates into the label in the split proof is
valid for the already relaxed positive-distance conditions. At $t=8$
the triple-of-words count is $3\cdot6>2\cdot8$ and at $t=16$ the rank
argument bounds each local size by 32. I checked the empty-interior
inequality after summing the square. The factor $U(32768-U)/(uv)$ is
at most one. For the edge version the six shortest-path middle edges
at distance three are distinct. At $t=23$ the exclusion of opposite
slots at label distance one gives 32 occupied slots at most. When the
smaller size exceeds 1024, at least one rank-11 slice has no bad
distances and the other costs at most the decreasing expression at the
smaller size. The two variance coefficients in the kernel agree with
the ordered-pair conventions. At $t=25$ the five-coordinate unchanged
sets have intersection at most one, and distance 24 excludes distance
20 from the same center.

**Parity distance 24.** The Golay arguments use only the covering
count and the vanishing character sums. At dimension 13 an odd coset
containing three short words would yield a two-dimensional space of
forbidden differences, so the uniform double covering follows. The
Gaussian sum has the correct positive sign since the length is a
multiple of eight. Each weight-six transversal is identified by its
three prescribed positions, and the four-indicator expansion has
constant through cubic terms summing to zero. Returning to the original
span is essential before using orthogonality. Every dual vector with
a zero coordinate belongs to the corresponding replacement dual,
as needed. The exclusive-label maxima, two-common-label bounds,
mixed-parity matching, and half-integral support relaxation all passed
independent enumeration. The equality of the restricted maximum to
one at distance 28 does not establish a matching lower bound at any
other prescribed distance.

## Three-point refinement at length 28

Let $S$ be a nonempty binary code of minimum distance eight after the
even replacement and translation through zero. Write $M=|S|$, and
let $m$ be the number of weight-12 vectors orthogonal to the span.
For a triple of words $x,y,z$ put
$i=d(x,y),j=d(x,z),k=d(y,z)$. Denote the number of ordered triples
with these distances, divided by $M$, by $N_{ijk}$. The three indices
can be freely permuted. We have $N_{000}=1$ and
$\sum_i N_{0ii}=M$. The indices lie in
$\{0,8,10,\ldots,28\}$, satisfy triangle inequalities and sum to at
most 56.

The following elementary three-point positivity argument is included
to specify the normalization. For $r=(i+j-k)/2$ use
$$
 P_t(i,j,k)=t!\sum_{h=0}^t(-1)^h h!(t-h)!
 \binom{i-r}h\binom{j-r}h\binom r{t-h}\binom{28-i-j+r}{t-h}.
$$
For each $x$ and ordered list of $t$ disjoint ordered pairs of
coordinates $(a,b)$ take the square of the sum over $y$ of
$$
 v_i\prod_{(a,b)}(1_{a\in A}-1_{b\in A}),
 \qquad A=\operatorname{supp}(x+y).
$$
In the cross term with $z$, a contributing pair either joins a position
changed by both words to one changed by neither, or joins the two
different singly changed types, giving a minus sign. Counting the
two orientations per pair and the possible matchings gives
$2^t P_t$. Hence $\sum_{ijk} N_{ijk} v_i v_j P_t(i,j,k)\ge0$.
This also holds for $t=0$.

Use [the integer data](triples.json) with common unit $u$. Its
nonnegative weights $w_h$ are indexed from 1 to 14. For each block
$t$ indexed from 0 to 14 the rows are vectors $v$ on the increasing
list of allowed distances with $\min(i,28-i)\ge t$, padded by zero
elsewhere. Form the sum of all the displayed nonnegative three-point
expressions plus
$$
 \sum_i N_{0ii}\left[
 u+\sum_{h=1}^{14} w_h\big(K_h(i)-4[ h=12 ]\big)\right].
$$
By the usual two-point character-square identity the resulting total
is at least $M(u+(m-4)w_{12})$, since each orthogonal frequency of
weight 12 contributes $M$. The shift by four is just a fitting choice
and the denominator is positive even at $m=0$. [The checker](two.py)
adds the coefficients for each orbit under permutations of the three
distances and finds that every orbit except $000$ has nonpositive
coefficient. Dividing the coefficient of $000$ by the lower multiplier
of $M$ and rounding down gives the bound $T(m)$, in particular
$$
 T(0)=32158,\quad T(4)=32135,\quad T(15)=32069.
$$

### Counting short vectors in the larger span

Use $C,D,E,k,o$ as in a16, so $D=C^\perp$ and $E$ is its even part.
Use a16's bound 29068 when $E$ is not doubly even. Otherwise, count
the diameter-six set in $E^\perp$, which contains the code and has
dimension $l=k+o$. This removes the odd-weight terms of the character
estimate. Write $N=2^{27-l}=|E|/2$. Exactly $m$ of the complementary
pairs in $E$ have weights 12 and 16. The values of $7K_2+K_4$ at
$0,4,8,12$ are $23121,5393,401,-47$. The averaging argument in a16
therefore gives
$$
 M\le\frac{2^l}{\max(1,\lceil1+
       (23121+401(N-1)-448m)/(7N)\rceil)}.
$$

When $l=23$ and $m<4$, a weight-four dual word suffices by keeping
its square in the old polynomial bound. In the absence of one, use the
four-row column description of a16 with $W(0)=28$ and all other
$W$-values of magnitude 4 or 12. After a basis change and addition
of all-ones rows there are five types of exceptional index sets and
eleven free signs. The checker uses direct character sums and keeps
each choice with nonnegative integral column multiplicities.
In the odd coset of $E^\perp$ having four-bit syndrome $z$, the number
of words of weight one or three is
$$
 \frac1{16}\sum_{a\in\mathbb F_2^4}(-1)^{a\cdot z}
 (K_1+K_3)((28-W(a))/2).
$$
The formula follows by summing the indicator of the prescribed four
row parities over those words. All such words have pair distances at
most six. Some syndrome gives at least 264 words in every surviving
case. Translating this set by $S$ gives disjoint sets inside a single
coset of size $2^{23}$.

For $17\le k\le22$ the checker combines these estimates with $T(m)$
and the old bound $M(1+m/3675)\le5636096/175$. The improved caps
for $k=17,\ldots,22$ are
$$
 29068,\ 30418,\ 31336,\ 31825,\ 32069,\ 32135 .
$$
Use $T(0)$ thereafter and retain a16's caps for smaller dimensions.
The largest sum for dimensions adding to at most 28, except $(14,14)$,
is 32199. Nonincreasing dimension under the even replacement is
sufficient since the table is monotone. The low-radius bounds are
strictly below $32199/32768$, completing the stability refinement.

## Replay

From the repository root, without optimization of Python assertions,
run the following.

    venv/bin/python -B sprint/a49/two.py
    venv/bin/python -B sprint/a49/mixed.py
    venv/bin/python -B sprint/a49/supports.py
    venv/bin/python -B sprint/a49/transversal.py
    venv/bin/python -B sprint/a49/star.py
    venv/bin/python -B sprint/a49/angular.py

The 28D checks and `star.py` use only the standard library. The angular
check requires NumPy and SymPy. The optional [search](find_triples.py)
uses CVXPY with Clarabel, SciPy and NumPy. Its floating-point dual
matrices are factored, rounded and stored as integer vectors. Only
the final integers enter the proof. The mixed and support checks read
the coefficient data from a16 and use a three-term recurrence for the
Krawtchouk values. They check every integer size in the split intervals
and recompute every ordered support pair kernel without orbit pruning.
