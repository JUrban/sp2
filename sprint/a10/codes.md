# Local optimality in binary and hexacode models

The following applications use the same local condition (2) as
[Theorem 2](local.md), with arbitrary vacancies and independently
chosen frames. In each row the sharp upper center density under that
condition is the one shown. The models listed as strict also satisfy
[Theorem 1](README.md) with a single tolerance for all supercells.
For a union, [Theorem 3](unions.md) gives the density conclusion.
Two parts without mutual contacts have a continuous relative translation
freedom, so strictness up to one common isometry would be false.

| Dimension | Example | Center density | Argument |
|---|---|---|---|
| 9 | Two translates of $D_9$ | $2^{-9/2}$ | union |
| 10 | Best | $5/128$ | strict |
| 11 | 72-word extension of Best | $9/256$ | strict |
| 12 | Coxeter–Todd | $1/27$ | strict |
| 13 | Julin two-layer model | $9/256$ | strict |
| 14 | Triangular Hamming–Witt | $25/(384\sqrt3)$ | strict |
| 15 | Hadamard | $1/(16\sqrt2)$ | strict |
| 16 | Barnes–Wall | $1/16$ | strict |
| 17 | Two layers of Barnes–Wall | $1/16$ | strict |
| 18 | Bierbrauer–Edel | $(3/4)^9$ | two strict parts |
| 25 | Alternating Leech layers | $1/\sqrt2$ | union |
| 26–28 | Vardy stocks shortened by 2, 1 or 0 bits | $1/2,1/\sqrt2,1$ | two strict parts |
| 29 | Alternating Vardy layers | $1$ | two strict parts |
| 30 | Vardy double stock | $1$ | two strict parts |
| 31 | Order-four shear | $\sqrt2$ | two strict parts |

The 11D result is for the specified 72-word code. The denser 577-site
alternating Witt construction is outside this calculation. In 26D the
[separate Kummer result](README.md) is stronger in density.
These are local results, with no claim about unrestricted optima.

Run `python sprint/a10/codes.py` using only the standard library.
See the [replay](codes.log). The arguments use physical coordinates.
Write $A$ for a symmetric infinitesimal deformation and $v_a$ for the
motif shifts. Skew parts of $A$ do not enter the length derivatives.

## 1. Binary distance four

For a binary code $C$ of minimum distance four take $C+2\mathbb Z^n$,
of minimum distance two. Assume that for each coordinate $i$ the
graph on the code joining pairs at Hamming distance four differing
in $i$ is connected. These assumptions imply both
[reference properties](README.md#two-properties-of-the-reference-framework)
for $|C|>1$.

The self contacts $2e_i$ supply strictly positive trace stress on
diagonal entries. For each adjacent word pair take all 16 signs of the
unit entries on the four differing coordinates. Giving these contacts
equal small positive weights on each pair leaves only a diagonal
contribution and can be offset on the self contacts. For rank, self
contacts first force the diagonal of $A$ to vanish. Taking quadratic
and linear coefficients in the independent signs forces $A_{ij}=0$
on each supported distinct pair and makes the $i$th component of the two
motif shifts agree on every edge through $i$. Connectivity gives the
claim. Every pair of axes occurs on some support, since each coordinate
varies and along the coordinate-$i$ graph any other bit must change.

For a nonidentity character on $2\mathbb Z^n$, call $j$ active if
$\chi(2e_j)\ne1$. The self contacts kill its velocity component
everywhere. On a four-support containing an active $j$, flip just sign
$j$. The phase changes but both scalar projections are independent
of that sign. Thus both projections vanish for all remaining signs and
the endpoint velocities vanish on the entire support. On any four-support
without active axes the phase is one, forcing agreement of the two
velocities on that support. Each coordinate graph propagates zero
from some support containing an active axis.

The [Best and extended code data](../../external/alexlegeartis_SpherePackings/research/best10_rotated_layers_20261126/verify.py)
are reproduced in the verifier. Their 40 and 72 words give the stated
densities on division by $2^n$.

## 2. Hexacode in six triangular planes

Let $E=\mathbb Z[\omega]$, with $\omega^2+\omega+1=0$. Reduce
$E$ modulo 2 to $\mathbb F_4$. Take all six-tuples of Eisenstein integers
whose residues are
$$
 (a,b,c,a+b+c,a+\omega b+\omega^2 c,a+\omega^2 b+\omega c).
$$
The 64 words have minimum weight four. Each nonzero symbol lifts to a
pair of opposite units, and the zero symbol to $2E$. Hence the minimum
is two and the covolume is $(2\sqrt3)^6/64=27$.

Use periods $(2E)^6$. The self contacts on each plane span its symmetric
forms and have positive isotropic stress by the three unit directions.
For a difference of weight four, signs in the four planes vary
independently. Equal small positive cross weights contribute only to
diagonal plane blocks, absorbable by self stresses. Quadratic sign
coefficients force the mixed blocks of $A$ to vanish because all ordered
nonzero symbol pairs occur on any two axes among these differences.
Linear coefficients give equality of projections in a plane on the
unit direction of the corresponding symbol. Decompose the shifts as
functions on the 64-element additive code by its sign characters.
For every nontrivial character and every plane the checker finds at
least two different nonzero symbols in that plane on weight-four
differences with character value $-1$. Thus each nonconstant coefficient
vanishes on two independent directions there.

Finally if a period character is nontrivial on a plane, the self contacts
kill the velocity on that plane, since any two nonparallel triangular
unit directions form a lattice basis and at least two of the three
period phases differ from one. Flip a sign with changed phase on that
plane in a weight-four contact. The same subtraction as in §1 kills
the other projections. Coverage of all symbol pairs at every source
(by linearity) finishes the proof.

## 3. Julin and triangular layers

We use the explicit [13D Julin](../../external/alexlegeartis_SpherePackings/research/julin13_rigidity_20261126/README.md)
and [14D Hamming–Witt](../../external/alexlegeartis_SpherePackings/constructions/dim14/README.md)
models in the supplied snapshot. Their earlier fixed-supercell
arguments have the following extension to all complex characters.

Use $2\mathbb Z^{12}$ horizontal periods. The Julin code $J$ is the
144-word code of hexads and six disjoint pairs and their complements
generated in the checker. The other code $B$ has syndrome zero for
columns $16+i,\ 0\le i<12$, with binary sums denoted by $\oplus$.
Both have minimum distance four, connected coordinate graphs and
balanced bits. $B$ has 128 words with all two-bit projections uniform.
The weight-four differences of $J$ realize every four-subset.

* In 13D put $J$ at even integer heights and $J+\tfrac12{\bf1}$ at
  odd heights, of period two.
* In 14D use a unit triangular grid with coordinates $(a,b)$ in a
  basis of angle $60^\circ$, of period six along each axis. Put
  $c=a-b\bmod3$. For $c=0$ use the half-shifted Julin code, first
  toggling by the mask $0,1,2$ according to $b\bmod3$. For $c=1,2$
  take the syndrome class of $B$ labeled by the binary sum of
  $29\oplus30$ if $a$ odd, $28\oplus30$ if $b$ odd, and
  $28\oplus29\oplus30$ if $c=2$.

In 14D the nearest grid edges between binary sheets have syndrome
difference 28, 29 or 30, of minimum weight three. At grid square
distance three, sheets of the same kind use disjoint binary labels
(the Julin toggles differ on at most two bits). These facts are
checked on the torus. Between integer and half-integer layers every
word pair has nearest horizontal square distance three. Thus the
minimum is two in both models. Cell counts are $288$ per $2^{13}$
and $4800$ per $2^{12}36\sqrt3/2$.

For the stress calculation, sum the half-length derivatives
$s^T A s+s\cdot(v_j-v_i)$, first on the horizontal self contacts.
They give the horizontal diagonal. In 13D the vertical self contact
also gives the vertical diagonal. In 14D average the nearest mixed
edges, meaning nearest grid steps between a Julin and a binary sheet,
uniformly over word pairs and steps. Horizontal signs are products of
the bits' signs on the two sheets. Horizontal motif contributions
vanish by balance and horizontal off-diagonal terms by the uniform
two-bit projections of $B$. Each sheet's incident mixed steps sum to
zero. Their global second moment is $I_2/2$. Consequently this average
is $\operatorname{tr}A_h/4+\operatorname{tr}A_v/2$ in horizontal and
vertical blocks.

If all contact derivatives are nonnegative and total trace nonpositive,
the preceding sums force horizontal diagonal zero, vertical trace zero
and every contact used there to be an equality. The within-sheet
weight-four contacts then have zero average over signs, hence are
equalities. As in §1 they give $A_h=0$ and a common horizontal shift
$a_p$ on sheet $p$. In 13D all mixed contacts are equalities as well,
by averaging over word pairs and both step signs, using balance and
$A_h=0$. In 14D the binary–binary nearest edges average to zero:
the partners of each word are given by the same weight-three differences,
horizontal signs are free, the three incident directions balance at each
binary sheet and their global second moment is isotropic. These edges
are thus also equalities.

On every mixed edge of step $\nu$ the contact equation, for integer word
$x$ and half-shifted word $y$, is
$$
 \tfrac12\sum_i (-1)^{x_i+y_i}
   (a_q-a_p+2A_{hv}\nu)_i
 +\nu\cdot(v_{q,y}^{\rm vert}-v_{p,x}^{\rm vert})
 +\nu^T A_v\nu=0.
$$
Take rectangular differences over two words on either side. Each
coordinate can be isolated by choosing two four-supports meeting
precisely there, since one side is Julin and every coordinate occurs
on the other side. Thus $a_q-a_p=-2A_{hv}\nu$. Moreover the vertical
projection on $\nu$ is constant over words on either sheet. Mixed
steps at each sheet span the vertical space, so its vertical velocity
is word independent. The mixed graph is connected, since in the plane
two-step walks between Julin sheets realize generators $(1,1),(2,-1)$
and every binary sheet is adjacent to a Julin one. Periodicity forces
$A_{hv}=0$ and all $a_p$ common. In the plane every triangle now
preserves edge lengths at first order for the field $A_v p+v_p^{\rm vert}$,
so the field is an infinitesimal isometry by propagation across shared
edges. Periodicity and symmetry force $A_v=0$ and a common translation.
The line case follows directly from nearest edges.

This cone calculation proves property 1. In general, if trace is strictly
positive on all nonzero feasible vectors after quotienting rigid motions,
the contact rows span and trace is in the interior of their positive
cone by finite-dimensional separation. Subtract a sufficiently small
positive multiple of the sum of all rows and represent the remainder
in the cone. This gives strictly positive weights, including on any
extra contacts omitted from the calculation.

For property 2 first take a character nontrivial horizontally. Section 1
kills all horizontal velocities in each layer. Within a nearest mixed
edge the remaining scalar projections must agree up to the phase
matrix of the nearest translations. The horizontal period index in
coordinate $i$ is $-(1-x_i)y_i$. A nonzero projection forces nonzero
projections for every word on both sides, hence multiplicative
rectangular identities on the phases. Single-coordinate rectangles as
above would force every horizontal phase to be one. Thus all projections
vanish and the incident steps kill each vertical velocity.

If only the vertical character is nontrivial, extend the velocity
coefficients to the infinite grid by multiplying by the character under
period shifts. The ordinary equality argument with $A=0$ through the
rectangular differences gives common horizontal velocity and
word-independent vertical velocities. The latter form an infinitesimal
isometry of the vertical grid. Such an affine field cannot transform by
a nonidentity character under translations, since all its second
differences vanish. All velocities are therefore zero.


## 4. Binary distance eight over checkerboards

Use $4D_n$ periods and representatives $-2c+4a_c$, where $c$ runs
over a binary code of minimum distance eight and $a_c$ are arbitrary
integer vectors. The squared minimum is 32. Suppose the coordinate
graphs of distance-eight differences through each coordinate are
connected. For linear codes this means that the weight-eight differences
through each coordinate span the code.

Both reference properties follow. The checkerboard roots supply stress,
symmetric rank and exclusion of every nonidentity character on each
coset separately, as in [Theorem 3](unions.md). For each weight-eight
edge we have all signs of magnitude two with one prescribed product on
its support. These signs have mean zero, pairwise zero correlations and
span the eight support coordinates. Thus small positive weights on the
sign groups can be offset by the root stresses, and the remaining shift
equations give agreement on every support. Connectivity finishes the
proof.

**15D and 16D.** Take the 16 binary rows of a normalized Hadamard matrix
of order 16 with the constant first column deleted. Every two rows
differ on eight coordinates, so the coordinate graphs are complete
bipartite. For 16D use the 32 binary affine evaluation words on the
four-dimensional binary vector space, i.e. the first-order Reed–Muller
code. The verifier checks the coordinate spans. The center densities
follow from $|C|8^{n/2}/(2\cdot4^n)$.

**17D and 29D.** In 16D or 28D use a linear code $C$ as above with
$a_c=0$ and a mask $b$ at distance six from it. Stack the model at
heights $j\sqrt8$ adding $2b$ horizontally on odd layers. The cases
used below, with the low bit denoting axis zero, are

* $n=16$, Reed–Muller, $b=30856$,
* $n=28$, either of the two Vardy codes below, $b=715+2^{14}15538$.

Use periods $4D_n$ and the vertical period $2\sqrt8$. Adjacent layers
require horizontal squared distance 24, attained on six-supports
$S=b\oplus w$ with $w\in C$, $|S|=6$. The checker verifies two facts.
These supports cover the axes with connected incidence graph. Also
the vectors $(w,1)$ for these supports span $C\times\mathbb F_2$,
so the bipartite graph between the two layers is connected.

The horizontal and vertical self contacts give positive stresses
on their respective symmetric blocks. Small positive weights on
within-layer contacts and on all adjacent-layer contacts preserve this
after adjusting the self weights, since each adjacent sign group
has both vertical signs and all horizontal signs of one parity.
For rank, only mixed entries of $A$ remain after the self contacts,
and within-layer equations give a common horizontal shift per layer.
For each adjacent six-support edge compare both vertical signs. Their
sum forces agreement of horizontal shifts on the support. Their
difference forces
$$
 2s\cdot A_{hv}+v_{\rm upper}^{\rm vert}-v_{\rm lower}^{\rm vert}=0
$$
for every horizontal sign choice $s$. Thus the vertical shifts agree
on the connected graph and all mixed entries vanish.

For a character nontrivial horizontally only vertical coefficients
remain. On each six-support edge their scalar equations use horizontal
offsets whose differences generate $4D_6$ on that support, by flipping
arbitrary sign pairs. Collectively these generate $4D_n$ by connected
incidence. Thus some edge has two phases, killing both endpoint
coefficients and then all by connectivity. For a character nontrivial
only vertically the vertical self contacts kill the last component.
Horizontal velocities are common per layer and comparing the two
vertical signs gives zero horizontal projections on each support
since the phases differ. This proves both properties for the single
stack. Its center density is the same as that of its horizontal bank
since the height step equals the sphere radius.

**Vardy codes.** For $l=14,15$ take the $l$-bit cyclic left shifts
of $471,1491$ respectively as successive columns of $M$.
Use $C=\{(x,Mx)\}$ and $C'=\{(M^Ty,y)\}$. The checker verifies
evenness, orthogonality, minimum distance eight and the through-coordinate
spans. Place one bank at representatives $-2c$ and the other at
$\mathbf1-2c'+4e_1$, using $4D_{2l}$ periods. The stocks have no cross
contacts. Indeed all coordinates across banks are odd. To obtain all
magnitudes one would require carry parity
$\operatorname{wt}(c)-c\cdot c'=0\bmod2$, whereas the offset gives
odd parity. Thus the cross squared distance is at least $2l+8$.
This also works after shortening both length-28 codes at the same
one or two positions (restrict to zero there and delete). The
checker verifies the dimensions and connectivity for all choices.
The center density for the two banks of length $n$ and dimension $k$
is $2^{k-n/2}$.

For the [29D construction](../../external/alexlegeartis_SpherePackings/research/vardy28_stack29_20261122/README.md)
use the two length-28 stacks above with the same relative offset.
Opposite banks on adjacent layers have squared separation at least
$28+8$, and other cross distances are also strictly greater than 32.

For the [31D construction](../../external/alexlegeartis_SpherePackings/research/vardy30_shear31_20261123/README.md)
use the two length-30 banks at heights $2j$ with horizontal shift
$2jb$, $b=32767$. Two steps translate by $4(b,1)$, which together
with $4D_{30}$ generates $4D_{31}$ as $b$ has odd weight.
Consequently each part is a checkerboard model as above with binary
code spanned by $(C,0)$ and $(b,1)$ or by $(C',0)$ and $(b,1)$,
up to the fixed bank offset and carry choices. The two extended codes
have dimension 16 and the required minimum and connectivity. Across
parts the same-layer squared distance is at least 38 and the
different-layer bound is $30+4$. The combined density is
$2^{16-31/2}=\sqrt2$.

## 5. Direct union applications in 9D and 25D

In 9D use $D_9$ and its all-half translate at separation $\sqrt2$.
The cross squared distance is at least $9/4$, giving two strict parts.
In 25D take the [raw Leech lattice](leech.md) and stack it at heights
$4j$ with horizontal shift $4j e_1$. Adjacent sheets have horizontal
squared separation at least 16. Indeed even horizontal differences are
multiples of four with odd divided sum or have eight or more entries
of magnitude at least two. Odd ones already cost at least 24.
Thus the minimum square is 32. The period lattice contains $4D_{25}$
by the horizontal $4D_{24}$ periods and the shift step. Theorem 3
applies, and the raw volume per point $4\cdot2^{36}$ gives the stated
density. This use of Theorem 3 does not require the absence of cross
contacts.

