# Two arbitrary coordinate parity patterns in dimension 28, except for distance 24

Take any integer packing with periods `4D28`, using at most two parity
patterns modulo two. Let t be the Hamming distance between these patterns,
or zero if there is only one. **For t other than 24, the center density
is at most one**, allowing all packing radii. The [full stock theorem](README.md)
handles t=28 and gives an attaining example. This note treats the other
included values of t. These results concern a restricted family.

## Distance conditions and cases

Translate the packing and permute the coordinates to put one stock
through parity zero, and let the other have odd coordinates in the first
t positions only. As in the [full stock theorem](README.md), words index
`−2u` modulo four after subtracting the given parity pattern. Each word
admits two high-digit parities. The squared separation μ lies in (0,32]
for nonempty packings. The same within-stock argument bounds the density
strictly below one for μ ≤ 28. For μ > 28, each stock is a binary code
of minimum distance eight, using one high-digit parity per word. Write
M for the total number of words. The density is
`(M/32768)(μ/32)^14`, and the length-28 code bound gives M ≤ 64412.
Thus μ ≤ 30 is also harmless. As μ is integral, it remains to show

* M ≤ 32768 if μ = 32,
* M ≤ 51107 if μ = 31.

If either stock is empty, the bound 32206 suffices. This covers t=0.

For words in opposite stocks write j for the Hamming distance between
their **labels**, the last k = 28−t bits of their words. The squared
distance between the corresponding cosets is

* `t+4j` if j > 0, since the sign of a displacement by two can
  enforce any parity,
* either t or t+8 if j = 0 and t > 0, by the high-digit parity rule
  on the first t coordinates.

Since t < μ, when a label occurs in both stocks the direction spaces
of their sets of first t bits are orthogonal. Indeed the parity identity
of the full stock theorem holds on those bits for that label. In
particular their affine dimensions add to at most t.

We can make both stocks even codes by replacing one of the first t
coordinates with the parity of the other 27. This preserves all label
distances and the size and minimum distance condition of each code. It
can only decrease the affine dimension in each label, so the dimension
sum bound above survives. We use that bound without requiring the new
direction spaces to be orthogonal.

## Squared separation 32 and t below 24

Here equal labels across stocks are impossible. The required cross-label
distance is `r = ceil((32−t)/4)`. For t ≤ 7 this is at least seven, so
the union of the two even binary codes is a code of minimum distance at
least eight. This gives M ≤ 32206.

We certify the other cases by a two-block linear program. For fixed r
it suffices to check the least t of the range claimed. Moving more
coordinates into the label can only increase cross-label distances,
and within-stock binary distances are unchanged. The table gives the
values actually certified.

| t checked | r | values covered |
| ---: | ---: | --- |
| 8 | 6 | 8–11 |
| 12 | 5 | 12–15 |
| 16 | 4 | 16–19 |
| 20 | 3 | 20–23 |

If M ≥ 32768, delete words down to equality, and name the larger and
smaller sizes u,v respectively. Then `16384 ≤ u ≤ 32206` and
`v=32768−u`. We use independent uniform words from the two stocks when
taking cross expectations. For within-stock expectations we sample twice
independently from that stock, allowing identical words.

Write `K(n,p,i)` for the coefficient of z^p in
`(1−z)^i(1+z)^(n−i)` and `L(i,j)=K(t,p,i) K(k,q,j)`, with i the
distance in the first block. The ordinary character-square argument
gives nonnegative within-stock expectation of L, including for any
nonnegative combination across the two stocks. For p=0 we may also add
a cross term. In detail the triple of kernels

    x L(i,j),   y L(i,j),   2z K(k,q,j)

has nonnegative sum of expectations if x,y ≥ 0, xy ≥ z² and z=0 when
p>0. For p=0, apply the positive semidefinite matrix with diagonal x,y
and off-diagonal z to the pair of means of each weight-q character of
the labels, then sum.

### Empty interior bound at t=8 and 16

Here r=2h is even. For each binary label center w consider the shell
of labels at Hamming distance h. Let A,B count words on it from the
two stocks, and let N_{s,a}(w) count stock s at distance a<h.
If A and B are both positive, all N vanish. Indeed any interior
word would be too close in its label to an opposite-stock shell word.
Moreover the sets of coordinates changed from w on the two sides
are disjoint, since two h-subsets are at distance at least 2h only
if disjoint.

Suppose one side uses n of the coordinates. At t=8 we have h=3.
All words on this side whose three changed coordinates include a
given pair have mutual distance at least six in their first eight bits.
There are at most two of them, because a triple of eight-bit words
has total pair distance at most 16. Counting the three pairs per word
bounds this side by `f(n)=floor(2 binom(n,2)/3)`.
At t=16 we have h=2. Each label has at most 32 words in a stock, so
`f(n)=32 binom(n,2)` suffices. For the 32 bound, convert the 16-bit
words to unit sign vectors. Their Gram matrix G has off-diagonal entries
in [−1,0], so for m words
`tr(G²) ≤ 2m − Σ G_ij ≤ 2m` where the sum runs over all entries.
Cauchy–Schwarz gives `m² ≤ rank(G) tr(G²) ≤ 32m`.
Consequently `2AB ≤ C = max_n 2 f(n) f(k−n)`, with C equal to 1800
and 460800 respectively.

For an interval ending at U in the size of the larger stock,
`uv ≥ U(32768−U)`. Hence for any weights d_{s,a}, and n₀=u,n₁=v,

    (1 − Σ_{s,a} d_{s,a} N_{s,a}(w)/n_s)²
        − 2 U(32768−U) A B / (C u v) ≥ 0 .

The second term vanishes unless both stocks hit the shell, in which
case the square is one. Sum over all binary centers w. Writing
I(j,a,b) for the number of w at distances a,b from fixed labels at
distance j, the three resulting expectation kernels are

    within s   2^(k−1) − 2 Σ_a d_{s,a} binom(k,a)
               + Σ_{a,b} d_{s,a} d_{s,b} I(j,a,b)
    across     − 2 U(32768−U) I(j,h,h) / C .

There are no interior cross-products since labels from opposite
stocks have distance at least 2h. The intersection count is
`binom(j,(a−b+j)/2) binom(k−j,(a+b−j)/2)`, zero if either lower
index is invalid. The optional extra field in [split.json](split.json)
is a nonnegative multiplier and two lists of the d weights scaled by 1000.

### Empty edge bound at t=20

Now r=3, and we take an edge of the eight-cube as center. The interior
consists of its endpoints, and the shell consists of the labels at
distance one from the edge. For each stock s let N_s be its total
occupancy at the endpoints. Write A,B for the two shell occupancies.
If both are positive, both N_s vanish by the cross distance. The shell
labels of one stock must all be adjacent to one endpoint and those of
the other stock adjacent to the other endpoint. Also, the bits in which
they differ from their respective endpoints must form disjoint subsets
of the seven bits perpendicular to the edge.

Each label contains at most 290 words in a stock. Indeed, apply the
length-20 Krawtchouk polynomial with coefficients
`[185,147,64,21,3]` in degrees zero through four to that label's first
20 bits. The distances are even. The value at zero is below 291·185,
and the values at permitted positive distances are nonpositive.
Consequently `2AB ≤ C = max_i 2(290i)(290(7−i))`.

Use the same square inequality with one interior coefficient d_s per
stock. Summing over the 1024 edges gives the within-stock kernels

    512 − 16 d_s + d_s² (8[j=0] + [j=1]),

since every vertex meets eight edges. The cross kernel is
`−2 U(32768−U)·6[j=3]/C`. Indeed, at allowed cross distances,
two labels are on a common shell precisely when j=3, in which case
the six orders of changing their differing bits give six possible
middle edges.

### Combining and verifying the kernels

Each entry in [split.json](split.json) lists an upper endpoint for u
and rows `[p,q,x,y,z]`. Sum these kernels, and denote the largest
allowed off-diagonal value of each within-stock kernel by a,b and of
the cross kernel by c. Let A,B be the respective within-stock values
on the diagonal. The nonnegative sum of expectations is at most

    a+b+c + (A−a)/u + (B−b)/(32768−u).

The [checker](split_check.py) verifies the gaps A−a and B−b are
nonnegative and the expression is strictly negative at both ends of
each listed interval. Convexity covers the intervening u, giving the
contradiction. The intervals cover every integer in the stated range.

## Squared separation 31 and t below 24

When t is not 3 modulo four these cross distances are the same allowed
ones as for 32, so the preceding arguments suffice in the claimed cases.
At t=3 the cross-label distance is at least seven, enough for the union
argument. For t in {7,11,15,19,23} use the following unnormalized
version of the kernels. The rows `[p,q,s,w]` of [low.json](low.json)
add w times the kernel with value L(i,j) on same-stock pairs and
`s K(k,q,j)` on opposite-stock pairs. We allow s=±1 when p=0 and
require s=0 otherwise. Its total over ordered pairs is nonnegative by
the same character-square proof. For t=23 one extra row type is
explained below. The checker verifies a strictly negative maximum C
off diagonal and diagonal value D with D+51107 C < 0. If M ≥ 51108
the total would be at most `M(D+(M−1)C)<0`.

### A local inequality for t=23

Suppose M ≥ 51108. Put `r₀=51108/32=12777/8`. A slot is one stock
at one of the 32 labels. At most 32 slots are occupied, since any
fixed label bit gives a matching of the 64 slots by switching that
bit and the stock. Both endpoints cannot occur because j=1 across
stocks would give squared distance 27.

For a fixed label, the first 23 bits in one stock form a code of size
m with even pair distances at least eight between distinct words.
Call distances in `{10,14,18,20,22}` bad. The polynomial

    P = 40 + 40 K₁ + 19 K₂ + 9 K₃ + 3 K₄ + K₅

at length 23 takes value 81920 at zero, is at most −64 at bad distances
and nonpositive at other allowed positive distances. Its ordered-pair
sum is at least 40m², so m ≤ 2048 and there are at most
`(5/8)m(2048−m)` ordered bad pairs. Write a ≤ b for the two slot sizes.
If a > 1024, one of the stocks at that label has affine dimension at
most 11, by the sum bound of 23. It occupies more than half of its
affine span, so that entire 2048-word span has minimum distance eight
and even pair distances. The polynomial bound on the full span forces
zero bad pairs there. As `m(2048−m)` decreases above 1024, a uniform
upper bound on the combined bad count is

    (5/8)(a(2048−a) + [a ≤ 1024] b(2048−b)).

For all integers 0 ≤ a ≤ b ≤ 2048 with b>0, the checker verifies this
is at most

    160(a+b) + 1.01 Σ(m−r₀)² + 0.1(a−b)² − 610 Σ(m−r₀),

where the two sums use only occupied slots at this label. Summed over
all labels, the final term is nonpositive by the slot bound and
`Σ(m−r₀)² ≤ Σ m² − r₀ M`. Consequently the following kernel has a
nonnegative sum, and is used with p=−1 in the certificate.

    (160−1.01 r₀) [identical words in same stock]
    + 1.11 [same stock and same label]
    − 0.10 [opposite stocks and same label]
    − [same stock and same label and bad distance]

Indeed the sum of (a−b)² counts same-stock pairs sharing a label minus
opposite-stock pairs sharing a label, in both cases ordered. The decimal
coefficients are exact, and the checker clears a common factor of 800.

## The final three mixed distances

For t=25,26,27 the following short code estimates suffice for either
squared separation. The checker gives rational certificates for the
first numerical column. For the second, maximize the sum of the two
code bounds under the affine dimension sum restriction. In a space
of size exceeding the corresponding code bound a forbidden difference
pairs off the words, so at most half can be used.

| t | one stock at a label | sum at a common label |
| ---: | ---: | ---: |
| 25 | 5874 | 8192 |
| 26 | 10435 | 16384 |
| 27 | 18189 | 24576 |

The certificates use the same Krawtchouk argument on one label,
with constant term one and nonnegative character coefficients. At
length 25 we add two corrections having nonnegative pair sum.
From any fixed word, at most one other word is at distance 22 or 24
by the triangle inequality about its complement. At most 30 are
at distance 20 since their five-element sets of unchanged coordinates
have pairwise intersections of size at most one, giving
`binom(25,2)/binom(5,2)=30`. A distance-24 word excludes all such
distance-20 words.

For t=25,26 labels in opposite stocks cannot be adjacent in the label
cube. The checker enumerates every nonempty support in the first stock
and allows every compatible label in the second. It adds the table
bounds using the second column of numbers at common labels, giving at
most 32768 words. This enlargement is valid since the common-label cap
is larger than the one-stock cap. Empty stocks were already handled.
For t=27 there are just two labels. At separation squared 31 both
together give at most 49152 words. At 32, with both stocks nonempty,
they must use one common label, giving at most 24576 words.

## Replay

From the repository root run

    venv/bin/python -B sprint/a16/check.py
    venv/bin/python -B sprint/a16/split_check.py
    venv/bin/python -B sprint/a16/low_check.py

Only the optional generator scripts require SciPy. Their numerical
solutions do not enter the proof except through the saved integer
coefficients, checked without optimization software.

See the [separate analysis for t=24](TWENTY_FOUR.md), which handles
sparse overlap, mixed weight parity among the common labels and an
affine-dimension condition on the larger slices.
