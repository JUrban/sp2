# A sharp bound for the full nonlinear two-stock family in dimension 28

Consider **any** packing whose center set is a union of translates of
`4D28`, all contained in the set of integer vectors with either all
coordinates odd or all coordinates even. Here `D28` consists of integer
vectors with even coordinate sum. Allow arbitrary choices of translates
from either class and any packing radius.

**The maximum center density is 1.** At equality the two binary word
sets defined below must be full affine 14-spaces with mutually dual
direction spaces and minimum distance at least eight. Conversely every
such pair admits parity choices attaining equality. Every packing in
this family above center density `32238/32768` extends to a maximizer.
This closes all
six outstanding dimension pairs in the
[affine-stock analysis](../../constructions/vardy27/FULL_BANKS.md).
The hypotheses on coordinates and periods matter. The unrestricted 28D
density remains open. See [Vardy's construction](https://doi.org/10.1090/S0002-9947-99-02169-8)
and [Cohn's table](https://dspace.mit.edu/handle/1721.1/153311).

## Reduction to two nonlinear codes

Write each translate as `b 1 - 2u + 4η + 4D28` with stock index
`b=0,1`, binary word `u` and integer vector `η`. Only its sum parity
`p_b(u)` matters, and both parities may initially be allowed. The
covolume is `2·4^28`, and the squared minimum period length is 32,
so the squared separation μ lies in (0,32] for nonempty packings.
Different words in the same stock have squared distance exactly four
times Hamming distance. In any changed coordinate either sign of 2 is
available to enforce the prescribed parity. The two copies of one
word have squared distance 16.

For μ ≤ 28 put `d = ceil(μ/4)`. Each stock has at most
`2^28 / V` words by disjoint Hamming balls, where
`V = Σ_{j=0}^{floor((d−1)/2)} binom(28,j)`. Each word occurs at most
`c=2` times for d ≤ 4 and once otherwise. Multiplying the number of
translates per covolume by `(√μ/2)^28` bounds the center density by
`c d^14/(2^28 V) < 1` for all seven d.

For μ > 28 let S,T be the two binary stocks. Each has minimum distance
at least eight and only one parity per word. For u in S and v in T the
coordinate differences from stock zero to stock one are
`1+2u_i−2v_i+4(η'_i−η_i)`. Achieving magnitude one in every coordinate
requires a high-digit correction of −1 exactly where `u_i=1,v_i=0`
and zero elsewhere. This is feasible if and only if the resulting parity
is the prescribed one. Excluding this pair distance is therefore equivalent
to the identity over the binary field

    p_0(u) + p_1(v) = 1 + wt(u) + u·v .

If the identity holds the cross-stock squared distance is at least 36.
Adding it on four corners shows `(u+u')·(v+v')=0`. Thus the affine
dimensions k,h of S,T satisfy k+h ≤ 28, taking dimension zero for an
empty stock. Conversely, if the direction spaces are orthogonal,
fix any u₀,v₀ in the nonempty stocks and use
`u·v = u·v₀ + u₀·v + u₀·v₀` to separate the right side into parity
functions.

## Size bounds in terms of affine dimension

The following bounds hold for any binary code S of length 28, minimum
distance at least eight and affine dimension at most k.

| k | upper bound on M |
| --- | ---: |
| 0–14 | 2^k |
| 15 | 16384 |
| 16 | 26333 |
| 17 | 29152 |
| 18 | 30654 |
| 19 | 31461 |
| 20 | 31885 |
| 21 | 32110 |
| 22 | 32171 |
| 23–28 | 32206 |

Translate S to contain zero. For the Fourier arguments make S even by
replacing the last bit with the parity of the preceding 27. This linear
map cannot increase the dimension. The distance can decrease only for
odd distances, then by one, so cardinality and minimum distance at least
eight are preserved.

We recall the general bound 32206 from the
[existing certificate](../../constructions/vardy27/verify_full_banks.py).
Write K_j(i) for the degree j binary Krawtchouk polynomial at length 28,
i.e. the coefficient of t^j in `(1−t)^i (1+t)^(28−i)`.
For any code the sum of K_j of the ordered pair distances is a sum of
squared character sums over frequencies of weight j. The certificate gives
`F=1+Σ c_j K_j` with c_j ≥ 0, F(0)=5636096/175 and F(i) ≤ 0 at all
positive even distances at least eight. Thus `M² ≤ M F(0)` for the even
code. In particular every binary linear space of dimension 15 contains
a nonzero word of weight below eight. Such a word pairs up that space
into forbidden pairs, giving the k=15 bound.

### Dimension 16 by a folded cube

Embed the translated code in a binary 16-space V. Let B be its set of
nonzero vectors of weight below eight. If there is a linear functional
on V taking value one on B, its kernel would give a 15-space avoiding B,
which was just excluded. Thus some odd number m of distinct elements of
B sum to zero. Indeed, if all dependencies have even size then the parity
of a representation as a sum of elements of B defines such a functional
on their span and extends to V.

In a shortest odd dependency every proper subset is independent, since a
proper even dependency would leave a shorter odd one. Hence 3 ≤ m ≤ 17,
and the m elements span a space U of dimension m−1 with only the single
nontrivial relation. Within each translate of U connect pairs differing
by one of these elements. This graph has as eigenvectors the characters
of U. Their eigenvalues are m−2j with multiplicity binom(m,j) for even j,
because any even number of minus signs on the generators is possible and
determines one character. There is no zero eigenvalue. An independent set
has size at most the smaller of the positive and negative eigenvalue counts.
Indeed the coordinate subspace it spans has identically zero adjacency
quadratic form and intersects each definite eigenspace sum trivially.
Multiplying by the `2^(17−m)` cosets gives the bounds

    16384, 20480, 22528, 23808, 24704, 25376, 25904, 26333

in order of increasing odd m. S is independent on each coset, as required.

### Dimensions 17–22 via Fourier mass and short vectors

Assume M > 0 and use the even code. For a binary frequency z put

    b(z) = (Σ_{x in S} (−1)^(z·x) / M)² ,
    L = Σ_z b(z) = 2^28 / M ,
    Q = Σ_{wt(z) divisible by 4} b(z) .

For each vector a, character orthogonality gives
`Σ_z b(z)(−1)^(z·a) = (2^28/M²) |{(x,y) in S² : x+y=a}|`,
which is nonnegative. In particular
`Σ_z b(z) K_j(wt(z))` is nonnegative, vanishing for j=2,4,6.

A short polynomial that bounds Q from above is

    H = (1134 + 247 K₂ + 60 K₄ + 9 K₆ − 6 K₂₄ − 49 K₂₆) / 1152 .

Its values at weights 0 to 14 are

    3969, 2604, 1408, 856, 385, 1876/9, 64, 28, 1, 0, 0, 4/9, 1, 0, 0 .

The remaining values follow by reflection. Thus H majorizes the indicator
of weights divisible by four with excess 3968 at each endpoint. The code
is even, so both endpoints have b-value one. Summing against b yields

    Q + 7936 ≤ (63/64) L .

Let E consist of the even vectors orthogonal to S. This space has
dimension at least 27−k. If E is doubly even, every element contributes
one to Q, so

    M ≤ 63·2^22 / (7936 + 2^(27−k)) .

Otherwise take e in E of weight 2 modulo 4. The b-mass of the set of
even z with z·e=0 is at least L/4. Expand its indicator as
`(1+(−1)^(z·1))(1+(−1)^(z·e))/4` and use the nonnegative sums above.
Translation by e preserves b and this set, and exchanges the two even
weight residues modulo four because the intersection of supports has
even size. Hence Q ≥ L/8, giving

    M ≤ 55·2^22 / 7936 < 29069 .

We use this last bound whenever E is not doubly even. For doubly even
E, we can improve the first bound by counting short vectors in the
span. Let C denote the span after even replacement and take k to be
its actual dimension. The resulting bounds increase with k, so a
dimension drop is harmless. Put D = C^⊥ and let o be one if D has
odd words and zero otherwise. Then D contains the all-ones vector,
E is its even part, and N=|E|/2=2^(27−k−o).

Write m for the number of weight-12 vectors in E. Keeping their
squares in the degree-12 term of the original polynomial F gives

    M (1 + m/3675) ≤ F(0),

since each character has sum M on S. Similarly if E has a weight-four
vector, M(1+2/21) ≤ F(0).

Let r₂ and r₄ be the numbers of weight-two and weight-four words in C.
Fix a coordinate. The zero vector, all the pairs, and the tetrads
containing this coordinate form a set of diameter at most six, calling
a support of size two a pair and of size four a tetrad. Translating this
set by distinct elements of S gives disjoint sets inside C. Averaging
over the coordinate, some such set has size at least 1+r₂+r₄/7.
On the other hand character orthogonality gives

    7r₂+r₄ = (1/|D|) Σ_{z in D} (7K₂+K₄)(wt(z))
             ≥ (23121 + 401(N−1) − 448m − 67oN) / ((1+o)N).

Indeed the summand is invariant under complementation, takes values
23121, 5393, 401 and −47 at weights 0, 4, 8 and 12 respectively, and
is at least −67 on odd weights. Thus for each o and m the checker
takes the upper bounds from F and from dividing 2^k by the rounded-up
size of the diameter-six set. Maximizing their minimum proves the
table, with one refinement explained next.

### Dimension 22 with o = 1 and m below four

Here N = 16. We may assume E has no weight-four words by the degree-four
estimate above. Choose four rows spanning a complement in E of the
all-ones vector. Let h(a) count occurrences of the four-bit column a
in those rows. For each four-bit vector u the Walsh coefficient

    W(u) = Σ_a h(a)(−1)^(a·u)

is 28 minus twice the weight of the row combination defined by u.
Thus W(0) = 28, exactly m nonzero indices give absolute value four
and all other nonzero indices give absolute value twelve. By changing
the row basis, up to three special indices can be made the first m
unit vectors, except that a dependent triple can be made 1,2,3 in
bitmask notation. Adding all-ones to selected rows lets us make W
positive on the four unit vectors. For each of these five patterns
the checker enumerates the remaining eleven signs. The Walsh transform
of W/4 equals 4h. Retaining only nonnegative integer h gives either a
column with 13 occurrences or one with 12 and at least four other
columns occurring at least twice each.

In that large column class, split the positions into two groups of
sizes x,y according to the bit of a fixed odd vector in D. These
additional bits together with the four rows and all-ones test membership
in C by orthogonality. Take as our distinguished coordinate any one in
the first group, x > 0. We have at least

    1 + binom(x,2) + binom(y,2) + binom(x−1,3) + (x−1)binom(y,2)

members of the diameter-six set just from this column class. When
x+y = 12, use also a fixed pair of positions from each of four other
repeated columns. For each pair, form a tetrad with the distinguished
position and a second position in the large class. The number of
choices is x−1 or y, according to the extra bits on the pair. Counting
also the pair itself when these bits agree gives at least min(x,y)
more members per pair. Taking the better group for the distinguished
coordinate, the checker finds at least 132 members for every split.
Thus M ≤ floor(2^22/132), sufficient for the table.

## Conclusion and replay

For k+h ≤ 28 the table gives `|S|+|T| ≤ 32768`. Equality forces k=h=14
and both stocks to fill their affine spans. The maximum center density
is therefore at most `32768·8^14/(2·4^28)=1`, with equality only at μ=32.
Mutually dual 14-spaces of minimum distance eight give equality by the
parity choices above. An explicit example is the graph of the circulant
binary matrix with columns the cyclic shifts of the 14-bit integer 471,
paired with the transposed graph in reverse coordinate order as in the
[stock generator](../../constructions/vardy27/verify.py).

Run `venv/bin/python sprint/a16/check.py` from the repository root.
It checks both polynomial certificates, all inertia counts, the dimension
pairs, the low-radius inequalities and the matching codes using integer
or rational arithmetic.

## Stability within the family and uniqueness up to isometry

In fact every packing in this family of center density above
`32238/32768` is a subset of a maximizing center set. The low-radius
bounds are all strictly below this threshold. For μ > 28, excluding the
pair (14,14) from the table gives at most 32238 translates. In the
remaining pair both stocks then occupy more than half of their affine
spans. Every nonzero direction in such a span occurs as a difference,
since two subsets each larger than half the span must intersect after
any translation within it. Hence both complete affine spaces have
minimum distance eight. The existing parity functions extend to them
using one fixed base word from each stock in the cross-stock identity.

One can additionally use the published uniqueness of the binary linear
[28,14,8] code up to coordinate permutation
([Jaffe, *Optimal binary linear codes of length ≤30*](https://www.sciencedirect.com/science/article/pii/S0012365X99001351))
to conclude that the maximizer is unique up to isometry. The minimum
distance of each direction space must be exactly eight, since minimum
distance at least nine would imply disjoint Hamming balls of radius four,
whose total size would exceed the ambient space. Translate by a vector
of even coordinates to put the first stock through zero, and reflect
individual coordinates to put the second stock through zero. Reflections
preserve the first stock's binary words modulo four and toggle the second
stock's corresponding bits. A common permutation now puts the first
stock in the displayed form and thereby fixes its dual. The parity identity
then fixes both parity functions up to a common bit, which can be switched
by translating by four along one axis. Only this isometric uniqueness
conclusion uses Jaffe's classification as an external input.

The [mixed parity result](MIXED.md) also bounds two arbitrary coordinate
parity patterns when their Hamming distance differs from 24.
At distance 24 the [partial results](TWENTY_FOUR.md) give the bound
one under additional hypotheses and `38228/32768` in the remaining
cases.

To replay the finite checks for all three notes from the repository root,
run these commands with assertions enabled.

    venv/bin/python -B sprint/a16/check.py
    venv/bin/python -B sprint/a16/split_check.py
    venv/bin/python -B sprint/a16/low_check.py
    venv/bin/python -B sprint/a16/supports_check.py
