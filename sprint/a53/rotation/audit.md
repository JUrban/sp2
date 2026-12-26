# Independent audit of the fixed-grid rotation arguments

I checked [rotation.md](../../lead/layers/rotation.md) at `001300a`
and [full.md](../../lead/layers/full.md) at `1113d49`. I found
no missing label or angular hypothesis. This note details the checks.
The [pairwise extension](README.md) is a separate result.

## Exact case

**Application of the binary proof.** A single labeling of all sites
does not occur in the assignment. In the proof each instance of a
triangle or neighbor comparison uses at most three classes, including
the fourth-competitor argument since two of the original vertices
have one class. An extra compact direction in a negative block
uses one more class than the three of the block. The test excluding
two exceptional directions uses the center's class and its specified
parity twice. A first-kind companion at a supported site repeats that
site's class. Two companions of the second kind share one new class.
Thus even a six-site cyclic-order check uses at most four classes.
The assignment and transfer cancellations only need consistent
distances and equalities, which are supplied globally. My
[angular verifier](verify.py) additionally tested all required
distance patterns without any parity restriction on triangle sums.

For four classes the stated intersection interval is correct.
Writing $a,b,c$ for the three sizes and $d,e,f$ for their pairwise
intersections, the eight Venn counts for triple intersection $t$ are
$$
 t,\ d-t,\ e-t,\ f-t,\ a-d-e+t,\ b-d-f+t,\ c-e-f+t,\
 7-a-b-c+d+e+f-t.
$$
The last upper bound is nonnegative by the perimeter of the three
nonzero words. For the other comparisons, e.g.
$d+e-a\le f$ is the triangle inequality at the word of weight $a$,
and $d+e-a\le7-a-b-c+d+e+f$ follows from the perimeter on $0,b,c$.
All endpoints are integers by the assumed even perimeters.
The witnesses can use any separately specified layer parities.

**Cube data.** Translating the grid to the origin puts a chosen
center and all translations of each layer on the grid. For the
row condition, a vector of the nonintegral coset of $D_7^*$
has squared norm congruent to $7/4$ modulo one. Thus twice a
unit row is integral. The column types follow from the same
entry restrictions and norm one. Signed permutations preserve
the integer lattice, its parity sublattice and the coset of the
all-half vector, so the two parities and the opposite construction
on a class are well defined. A choice of origin in the class
only permutes the names of the two parities. The common-grid
parity of a pair is independent of the witnessing grid since it
is given by $4|x-y|^2$ modulo two. For a common integer-frame
vector $w$, $2w\cdot s_U$ and $2w\cdot s_V$ both have parity
$|w|^2$. The sum of the two frame lattices is a full lattice
inside the half-grid, so double duality does give
$s_U-s_V\in U\mathbb Z^7+V\mathbb Z^7$.

**Large gaps.** All displacement coordinates in either frame are
quarter-integers. Four times the squared norm is integral, forcing
the number of odd quarters to be zero or four. With four of them,
rounding to the nearer integer costs $1/4$ on these coordinates
in total. Up to three remaining halves can be rounded with free
parity choice, and if no halves remain a parity change costs only
$1/2$. Thus internal square above one forces only halves and
integers with at least five halves in every comparison from the
chosen parity. The relative rotation then maps $D_7$ into the
half-grid and hence is half-integral by the row test. Translating
by the image of the all-ones vector switches parity while preserving
every coordinate modulo one in the first frame. This supplies all
fractional patterns of the full second cube class. Rounding the
first parity is free when there is a half. If a column toggles
four coordinates then the sum of the two weights before and after
is at most ten, so both weights must be five. Otherwise the relative
frame is a signed permutation. These arguments prove all the
claims about large distances in both directions.

**Completion.** A complementary large distance $l\ge5$ gives
exactly $7-l$ halves in the original comparison and thus fixes
the minimum for every parity when $l<7$. For $l=7$ the original
classes coincide. For remaining distinct pairs the maximum
internal square times four is at most four, or at most three for
odd parity. This justifies the required lower bounds on projected
gaps. The only possible excesses in an even triangle perimeter
have a seven, two sixes, or sides $6,5,5$. The stated common-frame
arguments exclude all of them. Complementing one vertex gives
the triangle inequalities including the degenerate cases. Thus
the four-label test is justified.

## Perturbed case

With a fixed grid, the translation-vector argument using all
multiples is valid, including for irrational residues. Along
a path add the rounded edge differences. The discrepancy on a
graph edge of a radius-$L$ neighborhood has norm at most
$(2L+1)\delta$ and belongs to the half-grid, so vanishes. The
root shift need not be near any predetermined point of the
grid. One can choose all representatives from bounded tiles.
This proves the requisite discreteness in a bounded patch.

The [local assignment audit](../binary/local.md) applies because
the relevant component around any tested triple supplies all
required classes, including comparisons made only for geometric
estimates. Even if an untested pair is used on the right of a
separation inequality, in a fixed-grid neighborhood its rounded
classes still come from a common grid. The new single-class
interior corners are evaluated in the single frame of their
common cube class, as required by the [ledger](../binary/ledger.md).
The signs and quadratic error estimates are unchanged. Uniform
bounded incidence is available by the universal planar separation
$1/2$.

**Velocity step.** In a limiting paired arrangement the actual
layer $C$ lies at internal distance squared at least $3/4$ from
both parity layers of $A$ and at least one from the particular
layer of $E=A^*$. A point with four odd quarters relative to $A$
would therefore need two or three half entries among its other
coordinates. Complementation leaves at most one half, so the
distance to the specified parity of $E$ has square at most $3/4$,
a contradiction. With zero odd quarters only patterns of weight
three or seven survive. There is a pattern of weight three since
the bound $h\le K(A,C)=3$ applies. These statements concern
actual points of the rounded parity layer, so taking their
differences gives the half-integral relative frame used in the
proof. For that pattern $J$, the lattice identity on $s_U-s_V$
gives a pattern $J^c$ in the opposite cube. Adding $V\mathbf1$
switches its parity without changing the pattern, since
$U^\top V\mathbf1$ is integral. Both base vertices of the
second triangle are thus available for rounding. The fixed
translated points for the internal estimates remain legitimate
comparisons under small layer translations.

The squared distances along the six sides have nonnegative
first-order changes by rounding. At zero area derivative all
are stationary because the area partial derivatives are strictly
positive. The lower row and complementary half-steps freeze their
horizontal velocities. The second triangle has a common vertical
translation, killed by the opposite signs on $AF,EC$. The norms
controlled by $AC$ on $J$ and by $AF$ on $J^c$ are in the same
frame. The vanishing within each row, although checked in the
frame of that row, is vanishing of the whole error vector.
This validates the joint estimate for different orientations.

**Pair forcing.** The four-class principle applies to the contact
calculation because the union of the two candidate tiles has
classes $A,C,q,W$ at most, with $A$ repeated at the base and
one repeated class in the second tile. Graph edges at the
shrinking test points are present before passage to the limit.
The square-sector exclusion using the two perpendicular unit
directions is correct. If the upward direction from $q$ to $C$
is outside their right-angle sector, the nearer boundary ray is
within the angle between $O-q$ and $C-q$. Otherwise one ray is
within $45$ degrees already. An alternative is the weighted
mean squared distance bound in [the contact proof](../binary/README.md).
The [full contact calculation](../binary/contacts.md) forces both
base slots. The six-slot matching is unique by separation for
sufficiently small tolerances. The positive matched sums control
each member's convergence because all negative parts are uniformly
$O(\delta)$. The final defect-measure contradiction only uses
boundedly many stars, and the bound on overlaps of its fixed-radius
disks follows from uniform separation. I found no further
regularity or equality hypotheses needed for that step.
