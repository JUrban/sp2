# The 19D, 20D and 21D Chen–Hu–Li–Wang–Wu antipodes

**Result.** Each of the explicit models below has a sharp local density
bound allowing independent frames, arbitrary vacancies and nonperiodic
perturbations as in [Theorem 2](local.md). The 20D and 21D models are
strict local density maxima up to isometry with the same positive
tolerance in **all** finite supercells. The 19D model splits into two
components which can translate independently a small amount. Each
component separately has strictness, and periodic equality for the
union gives precisely two components by [Theorem 3](unions.md),
each congruent to one of the model components.

These are realizations of the Gram constructions in
[Chen, Hu, Li, Wang and Wu, §3](https://arxiv.org/abs/2505.02394).
The [normal data](normals.json) are taken from the supplied
[Leech normal file](../../external/alexlegeartis_SpherePackings/research/lower_bound_followup_20261122/leech_normals.json)
with the first 23 axes reversed to match the reciprocal Golay generator.
The [earlier result in 20D and 21D](../../external/alexlegeartis_SpherePackings/research/2026-11-26-sphere85-leech-primitive-period-rigidity/README.md)
handled two fixed-cell examples. Here all geometry and ranks are checked
on the displayed data. No claim is made that different normal embeddings
of the same Gram matrix are equivalent.

Run `python sprint/a10/antipodes.py` with NumPy, SymPy and python-flint.
See the [replay](antipodes.log).

## The packings

Use the [Leech model](leech.md#1-models-periods-and-contact-sets) of
physical vectors $x/\sqrt8$. It is integral and unimodular. Indeed
its raw index is $2^{36}$ as there, and every squared raw norm is
divisible by 16. For even points this follows from divisibility of
the binary weight by four. For odd points start with unit signs of
squared norm 24 and change by multiples of four with odd total number
of steps. Each such step toggles the norm by eight modulo 16. Polarizing
gives integrality.

Let $W$ have the indicated $k=24-n$ raw normal rows, checked to lie on
the shell. Put $G=WW^T/8,\ D=\det G,\ J=\operatorname{adj}(G)$.
A profile is $q=xW^T/8$. Use the orthogonal projection to
$E=\ker W$ of the points of each of the $k+1$ profiles
$0,e_1,\ldots,e_k$. Each profile occurs by the shell check. Hence
the profile homomorphism is onto $\mathbb Z^k$ and each projected
profile gives one coset of the same horizontal period lattice $P$ of
profile zero. Its covolume is $\sqrt D$, since the orthogonal projection
of the parent into the normal plane is the full dual of the displayed
normal lattice, of covolume $1/\sqrt D$. Equivalently, lifts of a
basis of profiles complete any basis of $P$ to one of the Leech lattice.

The maximum squared normal separation $\beta$ among pairs of selected
profiles is the maximum of $qJq^T/D$ for their differences $q$. Thus
the squared horizontal minimum is at least $\mu=4-\beta$. The verifier
uses the shell contacts between profiles achieving this maximum,
establishing attainment. The center density is
$(k+1)(\mu/4)^{n/2}/\sqrt D$.

| $n$ | $D$ | $\beta$ | Center density | Active pairs | Contacts per pair |
|---|---|---|---|---|---|
| 19 | 300 | $8/15$ | $6(13/15)^{19/2}/\sqrt{300}$ | two disjoint triangles | 2011 |
| 20 | 125 | $2/5$ | $5(9/10)^{10}/\sqrt{125}$ | all ten | 4750 |
| 21 | 36 | $5/12$ | $4(43/48)^{21/2}/6$ | four-cycle | 9072 |

## Strict stress

On each edge with profile difference $q$ form the projected contact
rows $R=Dx-qJW$ where $x$ runs over the full shell of that profile.
The common scaling of physical coordinates is $D\sqrt8$.
The matrix $B=8D I-W^TJW$ is $8D$ times the orthogonal projector to
$E$. Use the $n$ pivot columns of $B$ as coordinates on $E$. Each
edge separately gives full linear-plus-quadratic rank by reduction of
a subset of rows modulo 101. The verifier obtains positive weights
on each edge with first moment zero and second moment a positive
multiple of $B$. For $n=20,21$ take unit weights. In 19D let $A$
be the matrix with rows of the $n$ linear and $n(n+1)/2$ quadratic
monomials on the chosen coordinates. Let $b$ consist of zero linear
entries and the corresponding entries of $B$. The checker computes
$$
 w=A(A^TA)^{-1}b
$$
by exact rational arithmetic and checks positivity. This gives
$A^T w=b$. The identities lift from chosen coordinates to $E$ by an
invertible linear change. All NumPy integer products use signed 64-bit
values. In particular $|R_{ij}|\le1500$, the shell size per edge is at
most 9072 and the weighted case checks the dot-product bound for $A^TA$
before multiplication.

The [same argument as for the other projections](leech.md) gives
property 1 on each connected group of profiles. In 19D these groups
are $\{0,4,5\}$ and $\{1,2,3\}$. Inactive pairs have a strict gap.

## Character exclusion

Apply the [paired-contact elimination](leech.md#3-eliminating-character-phases)
to a shell family on an active edge. Use raw shell periods $p$ of
profile zero. The test pairs $R$ with $R+Dp$ when $R\cdot p=-16D$.
The chosen coordinates are used for linear and quadratic forms on
$2R+Dp$ and $Dp$. These midpoint vectors lie in a hyperplane of $E$,
so the linear rank cannot exceed $n-1$, and the reduction requires
this rank modulo 101. In 20D and 21D the tests on edge 01 alone
exclude nonzero forms for each tested generating period with nontrivial
phase.

In 19D the additional [two-edge test](tworows.py) simultaneously uses
edges 04 and 05 in the first component and edges 12 and 13 in the
second. Suppose the three displacement covectors on a triangle are
$u,v,w$ and the two edges leave the common endpoint with covector $u$.
All covectors must be nonzero in a nonzero solution by spanning and
connectivity. On any branch of the period tests the surviving forms
$F=(x\cdot u)(x\cdot v)$ and $G=(x\cdot u)(x\cdot w)$ must satisfy
$$
 F(x)(x\cdot w)-G(x)(x\cdot v)=0 .
$$
Thus the cubic products of the two allowed quadratic spaces by the
coordinate linear forms cannot be linearly independent. At small
remaining dimensions we test exactly this independence modulo 101,
closing the branch when it holds. To justify the reduction, introduce
$n$ copies of the linear system of paired-contact rows for each edge,
one for each linear factor $x_j$. Append the linear equations equating
the coefficients of the sum of cubic products to zero. The branch
check says that this enlarged integer system modulo 101 permits only
zero quadratic coefficients in all copies. The nuisance linear variables
alone have the same rank in both fields by the $n-1$ tests. Thus the
same conclusion holds over $\mathbb C$ by rank comparison. It would
contradict the displayed identity with nonzero products.

The checker can skip candidate generators for which a chosen small
branch budget is inconclusive. The successful generators together with
$W$ must have ambient raw index $2^{36}D$, tested by Hermite normal
form. This is the index of $P$ plus the normal lattice since adding
the normal rows gives the profile lattice with Gram matrix $G$ as
generator matrix. Thus the accepted periods generate $P$. A nontrivial
character must be nontrivial on one of them, contradicting the tested
edge equations. This proves property 2 on each component.

