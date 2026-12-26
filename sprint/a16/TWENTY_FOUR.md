# Partial results for 24 changed parities in the 28D two-stock theorem

Continue with the [mixed parity setup](MIXED.md), now with t=24.
A **label** is the last four bits of a word. A **slice** consists of the
first 24 bits of all words at one label in one stock. A label used in
both stocks is common. A label used in just one is exclusive. Fix the
parity normalization of the two integer residue patterns as in the
mixed parity setup. The statements below are invariant under label
translations and permutations.

**Center density is at most one if any of the following holds.**

1. There are at most two common labels.
2. The common labels include both even and odd weights.
3. Every slice of size above 2048 has affine dimension at most 12.
   Here it suffices to have that dimension bound after the even-code
   replacement in the first block.

Thus only three or more common labels all of one weight parity, together
with a large higher-dimensional slice, remain possible for an improvement.
In those remaining cases we prove a uniform center density bound
of **38228/32768**, with no example asserting one can exceed one.

The previous low-radius bounds cover μ ≤ 30. Above this all squared
distances between translates are divisible by four, so μ=32. We seek
a total of at most 32768 words. Each slice has minimum distance eight.
Across stocks adjacent labels are forbidden, and the original affine
dimensions at a common label sum to at most 24. Within either stock,
two slices at label distance two have mutual distance at least six.
The even-code replacement in [MIXED.md](MIXED.md) preserves these size
and distance properties. After this replacement all words of any two
slices at label distance two in the same stock have the same weight parity
in the first block.

## Length-24 lemmas

Call a binary linear code of length 24, dimension 12 and minimum
distance eight a Golay code here. We give the facts needed about it.

Every code of length 24 and minimum distance eight has size at most
4096. After making it even, sum the Krawtchouk polynomial with
coefficients `[112,112,35,28,8,4,1]` in degrees zero through six over
all ordered pairs. The diagonal is 112·4096, and the remaining allowed
values are nonpositive. As usual the sum is at least 112 times the
square of the size.

For an even Golay code G, each odd word has exactly one codeword within
distance three. The classes are disjoint by distance and exhaust all odd
words by `4096·(24+binom(24,3)) = 2^23`. In particular every even
word has distance at most four to G. At distance four there are exactly
six nearest words. Indeed the four-coordinate differences to them are
disjoint and cover all coordinates by applying odd covering to each
one-bit change. A word at distance zero or two has a unique codeword
within distance four.

The same counting proves a useful structural fact. If an even binary
subspace H covers every odd word equally often at distances one and
three combined, every element of its orthogonal complement except
zero and the all-ones vector has weight 8, 12 or 16. To see this,
sum a character of frequency z in that complement over the odd words
counted with these multiplicities. It vanishes unless z is zero or
all-ones, while direct expansion gives
`|H| (K₁(wt z) + K₃(wt z))`. The three stated weights are the
only roots at length 24. Thus the complement is doubly even and
self-orthogonal, the latter by the weight identity for a sum. For G,
dimensions now imply self-duality. A binary linear code of length 24
and dimension 12 with minimum distance at least eight is automatically
even. Replacing any one coordinate to make the code even would give
the doubly even case just proved. An odd word has both a one and a
zero, so two such replacements would give weights differing by two,
impossible. The same argument applies after translating an affine
space to contain zero.

### Bound from a Golay slice

Suppose X lies in a translate of G and Y has minimum distance eight,
with the same weight parity as X and all mutual distances at least six.
Then `|X|+|Y| ≤ 4096`. Translate to make the coset linear. Each
element of Y assigns unit mass to its nearest words of G, divided
equally in a tie. No assigned word is in X. Each codeword receives at
most one unit, since a contribution at distance at most two excludes
others, and at most six mutually distance-eight words can differ from
it in four coordinates. This proves the bound. A slice of size above
2048 and affine dimension at most 12 lies in such a translate, because
it fills over half its span and every direction occurs as a difference.

### A large subset of a 13-space

Let X be a slice after even replacement, of affine dimension at most 13
and size a above 2048. Translate X to contain zero. If its span C has
dimension 13, let B denote the nonzero elements of C of weight below
eight. There are no distinct u,v with u,v,u+v all in B, since partitioning
C into cosets of their 2-space would give at most `8192/4` words of X.

Every odd coset of C contains at most two words of weights one or
three, since three would have all their differences in B. There are
`2^10` odd cosets and 2048 such words, giving equality. Thus C covers
the odd words twice, and the structural argument above shows that
D, its dual, is doubly even and contained in C. The function
`q(x)=wt(x)/2 mod 2` on C is constant on each of the four D-cosets.
Exactly three of these have q=0. Indeed with i the imaginary unit,

    Σ_{x in C} i^wt(x)
      = (1/|D|) Σ_{z in D} (1+i)^(24−wt(z)) (1−i)^wt(z)
      = 4096,

using the character sum for membership in C and the doubly even weights
in D. The two nonzero classes of C/D with q=0 cannot both contain
weight-four words. Such words would have odd intersection size, since
their sum lies in the class with q=1. Their sum would have weight below
eight, contradicting the property of B. Consequently D together with
one of those two cosets forms a Golay subspace G of C.

Write `C=G ∪ (δ+G)` with δ of minimal weight in its coset, either
two or four. Let Y be as in the preceding lemma, mutually at distance
at least six from X and with the same parity.

* If δ has weight two, pair each c in G with c+δ. Any pair holds at most
  one X word. A word y of Y within distance two of either endpoint of
  some pair can charge one unit to that pair, since it is within four
  of both endpoints. Otherwise its six nearest G words differ in disjoint
  tetrads. The two positions of δ belong to different tetrads, or y
  would be within two of the other endpoint of one pair. Charge half
  a unit to each of the two pairs from these tetrads, at distance four
  to both endpoints. No charged pair meets X and no pair receives more
  than one. A full charge rules out any other, and each half charge
  differs from the G endpoint in exactly one of the two positions of δ.
  These differences must be disjoint for distinct y. This proves
  `a+|Y| ≤ 4096`.
* If δ has weight four, the two parts of X have sizes b,c with
  `b+c=a` and

      120 b c ≤ 49·4096·(4096−a).

  The spectral proof follows below. In particular for a ≥ 2985 the
  smaller part has size at most the smaller root of
  `120 x(a−x)=49·4096·(4096−a)`. The checker rounds this root up
  to an integer ℓ. Apply the Golay slice bound to the larger part of X
  and all of Y. In all cases, including dimension 12, this gives

      |Y| ≤ L(a) = 4096−a+ℓ.

For the spectral proof let T₁ through T₆ be the weight-four members of
δ+G, partitioning the coordinates. Every weight-six member selects
one position per tetrad by its distances to the Tj. These selections
are uniform and independent on any three specified tetrads. Indeed a
word on a chosen triple of positions in distinct tetrads lies within
three of exactly one member of δ+G, by odd covering. It cannot be
within three of a tetrad, so this gives precisely one weight-six member
containing the triple.

From a word of G move to δ+G by adding a uniform tetrad with probability
3/13 or a uniform weight-six member with probability 10/13. No such
step goes between the two parts of X. On the nonconstant characters
the absolute eigenvalues, after identifying δ+G with G by translation,
are at most 7/13. For details, each character is represented by a word
of weight at most four by covering and self-duality. If its support
meets at most three tetrads, with intersection sizes s_j, the two sign
averages are

    Σ_j (−1)^s_j / 6,     ∏_j (1−s_j/2).

The finite profile check gives the stated bound. With four tetrads hit
once each the first average is −1/3 and the second is between 0 and
1/4. Expanding the second as the expectation of the product of four
terms `1−2 I_j`, for the four hit indicators, the terms of degrees
zero through three sum to zero. The remaining term is at most
`16/4^3` by triple independence. In taking absolute eigenvalues the
sign from the identification translation does not matter.
Writing p=b/4096, q=c/4096, subtract the means of the two indicators
and apply Cauchy–Schwarz to this transition operator to obtain
`pq ≤ (7/13) sqrt(pq(1−p)(1−q))`. This yields the displayed inequality.

### Returning to the original affine space

If the original slice has size above 2048 and affine dimension at
most 13, its direction C contains a Golay subspace, even before even
replacement. At dimension 12 this follows from the half-span argument.
Suppose dim C = 13. For each coordinate j consider the map replacing it
with the parity of the other 23 bits. If its kernel generator e_j lies
in C, its image on C is the even part of C and is a Golay space by
the dimension-12 argument.

Otherwise all 24 images have dimension 13. From the double covering
argument each image has dual weights among 0, 8, 12, 16, 24. Any vector
of D = C^⊥ having a zero in position j lies in the dual of the jth
image. Thus D itself has only those five weights, so it is doubly even
and self-orthogonal. If D contains the all-ones vector then C is even
and we already proved the result. Otherwise adjoining the all-ones
vector to D gives a 12-space in C with the same weight restriction,
as desired.

At a common label the other stock's original direction is therefore
contained in that same self-dual Golay space. Its slice remains in a
Golay translate after even replacement, because that replacement is
the identity on the even direction vectors of this space.

## Exclusive labels and their finite certificates

Each exclusive label is at distance at least two from every common
label. Exclusive label sets of the two stocks must be disjoint and
mutually separated by at least two. The [checker](supports_check.py)
enumerates maximal pairs of such sets in the available part of the
four-cube, closing each set under compatibility with the other. Any
allowed pair extends to a maximal one by adding labels. We bound the
number of words supported on a label set S in a single stock by
`min(4096|S|,32206)` or by a stronger certificate as follows.

Encode S as the mask `Σ_{i in S} 2^i` and take its smallest image
under translations and coordinate permutations. For each such mask in
[supports.json](supports.json), rows have the form `[p,w,v]`. With
the labels in ascending order, add over the automorphisms g of S the
kernel

    w v[g(x)] v[g(y)] K(24,p,d),

where x,y index the two labels and d is the distance between the first
24 bits. Its pair sum is nonnegative by the weighted character-square
identity since w ≥ 0. For the sum over all rows the checker takes the
largest diagonal value A and largest allowed off-diagonal value B < 0.
The allowed cases use even total distance at least eight. Thus at most
`floor(1 + A/(−B))` words are possible. The optional generator uses
floating point optimization to choose the rows, while the proof uses
only the integer rows.

## Counting common labels

A label total is at most 8192. At a common label of total s, if both
slices exceed 2048 they both have dimension 12 by the dimension sum
bound. Hence the combined total at any other label at distance two
is at most 8192−s, by the Golay slice bound on each side.

**No common labels.** The checker obtains a combined exclusive count
at most 32768.

**One common label.** The exclusive bound is 26417. To exceed 32768
the common label needs s > 6320, forcing both slices above 2048.
Each of the six labels at distance two then contributes at most 8192−s.
The five remaining positions form a star, the antipode and
its four neighbors. If the antipode occurs, the active part of the star
is contained in one stock by connectivity, and contributes at most 15150
words by the star certificate (mask 279 up to isometry). The same
bound holds with at most three active leaves and no antipode by counting,
and also when the four leaves occur without the antipode but all six
distance-two positions occur. In that case any two leaves have a common
active neighbor, so all four must use the same stock.
Now `s+6(8192−s)+15150 ≤ 32768`. The outstanding case has at most five
active distance-two positions, four active leaves, and no antipode.
Here `s+5(8192−s)+4·4096 ≤ 32768`.

**Two common labels.** Their possible distances are two, three and
four. At distance three the exclusive count is at most 16035, enough.
At distances two and four the checker considers every maximal split
of the exclusive support, with both assignments to the stocks. Call
the exclusive caps u,v. If the total were above 32768, the larger
common total s must be at least
`s₀=ceil((32769−u−v)/2) ≥ 5033`. If both its slices exceed 2048,
at distance two the common totals sum to at most 8192, enough since
the exclusive bound is 22247. At distance four there are just six
possible exclusive labels, all at distance two from both common ones,
so the total is at most `s+8192+6(8192−s) ≤ 32768`.

Otherwise let a be the larger slice at this common label and b the
smaller. We have `a ≥ s₀−2048 ≥ 2985`. The smaller slice is at least
`s₀−4096`. When b > 1024, the original affine dimension of the larger
is at most 13, so its same-stock neighbors at distance two have cap
L(a). If b ≤ 1024 the dimension conclusion need not follow. This
case is handled separately below.

If b ≤ 1024 then s ≤ 5120, which occurs only at label distance
four in this count. Also a ≥ 3900. At label distance two from this
slice within the same stock, no slice can have size ≥3500. To check
this, take subsets of sizes 3900 and 3500. Sum the rows
`[j,x,y,z]` in [adjacent.json](adjacent.json) with within-slice
kernels x K_j and y K_j and cross kernel 2z K_j at length 24.
The sum of the three expectations is nonnegative by the
[positive semidefinite argument](MIXED.md), since xy ≥ z² and x,y ≥ 0.
The checker finds a negative upper bound by maximizing over even
distances at least eight within the slices off diagonal, and even
distances at least six across. Thus, writing X for the exclusive label
set on the side of a, the total is at most
`2·5120 + min(u,3500|X|) + v`. The checker verifies this suffices.

Suppose b > 1024. Let n of the exclusive labels in X be at distance
two from the large common label being considered. In all cases we
can reduce the cap u to `min(u, n L(a)+4096(|X|−n))`.
At common-label distance two, the other common label contributes
at most `4096+L(a)`. At distance four it contributes at most
6144 since s ≤ a+2048 ≤ 6144 was chosen as the larger common total.
For this latter distance when X is empty even after maximal extension,
the checker verifies `a>3172`, and the opposite slice belongs to a
Golay translate by the original-space observation. All opposite
exclusive labels have distance two from it. Hence their total is
at most `min(v, |Y|(4096−b₀))`, where Y comprises these labels and
`b₀=s₀−a`. Adding the appropriate bounds to a+2048 and enumerating
the integer a from s₀−2048 to 4096 proves the desired result for
all maximal splits.

**At least three common labels of mixed weight parity.** Two common
labels at distance two contribute a combined total at most 11000.
If this failed, the larger common total would be at least 5501. If
both slices there exceed 2048 their combined bound with the neighboring
label is 8192. Otherwise the larger slice a is at least 3453, the
smaller is above 1024 and at most 2048. Then
`a+2048+L(a)+4096 ≤ 11000` by the checked inequality.
The checker enumerates independent common-label sets in the four-cube
meeting both parities, pairing some of their labels at distance two
at cost 11000 per pair and allowing 8192 per unpaired label.
Allowing 4096 per remaining possible exclusive label suffices.

## Additional case by dense slices

Suppose every slice above 2048 has affine dimension at most 12 after
the even replacement. Normalize each size by 4096. Within either
stock every pair at label distance two then sums to at most one by
the Golay slice bound. Normalize allowed values to the interval [0,1].
For any fixed support, these edge inequalities have a maximizing
solution with all entries in {0,1/2,1}. To see this take a vertex
maximizer and consider the entries strictly between zero and one and
unequal to one half. In each connected component of their tight
edges, the entries alternate between some x and 1−x. They can be
perturbed by opposite small increments on the two sides, in either
direction, contradicting extremality. No tight edge joins such an
entry to 0, 1/2 or 1.

The checker enumerates maximal pairs of supports subject only to
the exclusion of adjacent labels across stocks. For each side let H
be its labels at value one. Then H contains no pair at distance two.
Given H, the remaining allowed entries outside its distance-two
neighborhood can all be set to one half. The largest combined sum in
units of one half is at most 16. This proves case 3.

## A bound for the remaining cases

Assume at least three common labels, all even after translation.
Call labels with total at most 4096 light. Classify the others by
their two slice sizes a ≥ b. They must be common.

* Type A has b > 1024.
* Type B has b ≤ 1024, hence a > 3072 and total at most 5120.

For this paragraph say two labels are neighbors at distance two.
At a type A label, a > 2048 and the original affine dimension on
this larger side is at most 13, as the opposite side has dimension
at least 11. The b slice is in a Golay translate by the preceding
argument. The a slice after even replacement lies in at most two
cosets of a Golay space. Thus at any neighbor the corresponding
two sizes are bounded by 4096−a/2 and 4096−b, respectively. Both
are below 3072. **Type A cannot neighbor type B.**

Every neighboring pair except two type B labels has combined total
at most 9557. This holds immediately for two light labels, or one
light and one type B. If either label has both sizes above 2048
we already have the stronger 8192 bound, so below we take b ≤ 2048
at every type A label under consideration.

* For A and light, a < 3000 gives a total below 3000+2048+4096.
  For a ≥ 3000 the bound is a+L(a)+4096 ≤ 8192+855 using the
  checked spectral inequality and the b slice's Golay bound.
* For two type A labels with larger slices on opposite sides, each
  side has a slice in a Golay translate, giving at most 8192.
  When the larger slices are on the same side, their sizes a and a′
  satisfy a+a′/2 ≤ 4096 and a′+a/2 ≤ 4096. Thus their sum is
  at most 5461. Adding at most 4096 from the smaller slices suffices.

First suppose all active labels are even. Their eight possible
positions form a complete graph minus four antipodal pairs under
the distance-two relation. If a type A occurs there can be at most
one type B, at its antipode. Partition the eight positions into four
neighboring pairs by flipping two fixed bits. This gives the bound
4·9557 = 38228. If no type A occurs, split the type B labels by the
stock containing their larger slices. For a group of n positions use
the maximum single-stock support bound over even n-subsets for the
larger slices, plus 1024n for the smaller. For n ≥ 5 we may also
use the bound for four positions, multiplied by n/4 by averaging over
all four-subsets. The checker adds these bounds for two groups of
total size at most eight, allowing 4096 for each remaining label.
The maximum obtained is 37682.

Finally suppose an odd label occurs. It is exclusive and all common
labels must be at distance three from it. Two different odd labels
have at most two such positions in common, so just one odd label
occurs. Its four neighbors are exclusive if active, and must use its
stock. Hence this five-position star costs at most 15150. Among the
four other even positions there are c = 3 or 4 common labels, mutually
at distance two. Each pair has total at most 10240, even for two
type B labels. Averaging over pairs and adding the possible remaining
exclusive positions gives at most 15150+5120c+4096(4−c) ≤ 35630.

## Verification

Run `venv/bin/python -B sprint/a16/supports_check.py` from the repository
root, along with the checks in [the mixed parity note](MIXED.md).
The verifier uses the standard library only. Its integer arithmetic
checks the saved coefficients independently of the optional generators.
