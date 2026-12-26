# Stability of the binary D7 bound under independent shift errors

**Theorem.** There exists $\epsilon_0>0$ with the following
property. In a packing at minimum separation $\sqrt2$ take complete
parallel $D_7$ layers over the plane in nine dimensions with a common
translation lattice. Suppose each shift lies within coordinate distance
$\epsilon_0$ of a common translate of $\tfrac12\mathbb Z^7$ in the
coordinates of that lattice. Then the upper number density is at
most one. This is sharp by [the four-class example](../../../local/d7-four-shift-fibers.md).
The errors may be chosen independently, and no numerical value
for $\epsilon_0$ is claimed. In fact the [local version](local.md)
only requires near-half-grid shift differences on the pairs occurring
in triples that fit in an open disk of radius $1/\sqrt2$.

This builds on the [binary assignment](../../a46/hybrid/binary/README.md)
and its finite strict certificates. The [angular audit](ledger.md)
checks those estimates, proves robustness of the strict tests and
handles the new corners of a single binary label. It leaves one
signed term per critical mixed triangle. Such a triangle alone can
have area below $1/2$ under arbitrarily small shift errors, as in
[the three-site obstruction](../../a01/README.md). Two ingredients
control this loss.

* The [complementary contact lemma](contacts.md) forces a second
  mixed triangle at the circumcenter of the first in a tight limit.
* The [paired triangle estimate](pair.md) proves that a nearby
  second triangle then gains many times the first triangle's loss.

The proof below localizes the pairing. It needs no classification
of global patterns and no periodicity.

## Localizing a loss

Let $F$ be any finite set of projected sites and $A_p^{\rm ret}$
the sets of the perturbed assignment in [the angular audit](ledger.md).
Put $R=1/\sqrt2$ and $U_F=\bigcup_{p\in F} B(p,R)$. On this union
let $m(z)$ be the number of retained sets covering $z$. The multiplicity
bound gives $0\le m\le2$ almost everywhere. Use $e_p^0\ge0$
and $\mathcal T$ from (3) in the audit. For each critical triangle
$U\in\mathcal T$ write $o_U$ for its circumcenter and
$d_U^\pm=\max(\pm(\operatorname{area}(U)-1/2),0)$. Define a
nonnegative measure $\nu$ by

* density $2-m$ on $U_F$ and zero outside,
* atoms $\beta e_p^0/2$ at the sites and $d_U^+$ at the circumcenters.

By (3),
$$
 2|U_F|\ge |F|+\nu(\mathbb R^2)-\sum_{U\in\mathcal T}d_U^-.
 \tag{4}
$$
In this formula $|U_F|$ is area and $|F|$ is cardinality.

**Claim.** For every $a>0$, whenever the shift tolerance $\epsilon$
is sufficiently small, every $U\in\mathcal T$ satisfies
$$
 d_U^-\le a\,\nu(B(o_U,5)).
 \tag{5}
$$
All quantifiers here are uniform over finite configurations.

Suppose this fails along a sequence $\epsilon\to0$. Take offending
triangles $U$ with positive losses. Their squared sides have lower
limits at least $1,5/4,5/4$ respectively by the rounding estimates.
The limiting critical box consists of acute triangles on which area
increases strictly in each squared side. Hence the lengths tend to
the lower limits and $d_U^-\to0$. Put the base horizontally centered
at zero with the apex above. Then $p,s,t$ and $o_U$ converge to the
positions in [the contact lemma](contacts.md), and
$\nu(B(o_U,5))\to0$.

Use a subsequence fixing all relevant local numbers of vertices,
labels and combinatorial choices, with convergent positions. This is
possible by uniform separation, since the argument uses only a bounded
neighborhood and the parameter sets are bounded. In particular every
site within distance one of $o_U$ has $e_p^0\to0$ and all its incident
critical triangles have $d_V^+\to0$. Their circumcenters lie within
distance two of $o_U$. The limiting stars of such sites satisfy the
two alternatives in [the audit](ledger.md).

Here is why a second tile is forced. The disk of radius $1/20$ about
$o_U$ lies in $U_F$ because the critical circumradius is at most
$0.633<R-1/20$. The area there of points covered fewer than twice
tends to zero. Also, for all sites whose retained sets could enter
this disk, the part of the retained set outside its full short and
critical sectors has area tending to zero. This uses the limiting-star
conclusion and the uniform bound on the number of sites within
distance one. Thus one may choose points $z\to O$ of double coverage
in those full sectors, off all ties. For example, take successively
smaller disks about $o_U$ and pass to a subsequence on which the
total exceptional area is less than the smaller disk's area.

At most one of the two sites is among $p,s,t$, since these three
are pairwise selected. Pass to a subsequence fixing the other site
$q$ and the type of its limiting sector. Its limit is distinct
from $p,s,t$, lies within $R$ of $O$, and satisfies the exact
projected label bounds. The first part of the contact lemma forces
its label to be complementary to that of $p,s$.

The limiting sector at $q$ cannot be a square half-sector. Such a
sector is contained in the right triangle on $q$ and its two
orthogonal unit neighbors, all of the same label. Every vertex
of that triangle has squared distance at least one from $t$ by
its Hamming distance four. If $O$ were in that triangle, the
circumcenter identity for a convex combination giving $O$ would
give a weighted mean squared distance to $t$ of at most
$|t-O|^2+R^2=25/64+1/2<1$. This is impossible.

Therefore $O$ is in the limiting mixed tile of a second sequence
$V\in\mathcal T$. Its three vertices are distinct from $p,s,t$
because their Hamming distances from $q$ are at most three.
The contact lemma applies to these two limiting tiles, and the
chosen $q$ is a vertex of the second, so it forces exactly the
relative positions used in [the paired comparison](pair.md).
The second circumcenter lies in $B(o_U,5)$ for all sufficiently
large indices. Consequently
$$
 d_V^+\le\nu(B(o_U,5))<d_U^-/a.
$$
This contradicts the paired comparison with $K=1/a$, proving (5).

## Summation and density

For sufficiently small errors the minimum projected distance is at
least $2/5$, by uniform convergence of the pair bounds and the exact
minimum $1/2$. Every point belongs to at most a fixed finite number
$N$ of the disks $B(o_U,5)$. Indeed all three vertices of a contributing
triangle are within distance six of that point. Disjoint open disks of
radius $1/5$ about such sites give a count at most $31^2$, hence
$N=31^6$ suffices. Apply (5) with $a=1/(2N)$ and sum to obtain
$$
 \sum_U d_U^-\le\tfrac12\nu(\mathbb R^2).
$$
Equation (4) now gives $|F|\le2|U_F|$, as claimed. Restricting to
a large square gives planar upper density at most two. The common
$D_7$ tile has covolume two and bounded diameter. The usual aligned
cube count followed by approximation of balls by those cubes
gives upper number density at most one for the full packing.

## Independent arithmetic audit

The [rational audit](audit.py) rechecks the angular charge, block and
multiplicity inequalities of the binary proof, including all 1,680
ordered negative label triples after fixing the first label at zero.
It computes the fourth-label signatures for **each** triple, and checks
that they agree when the three ordered distances agree. See the
[output](audit.log). From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 15 venv/bin/python -B sprint/a53/binary/audit.py
```

All calculations use integers and fractions. Square roots are enclosed
by flooring at scale $10^{20}$ with an integer square root and adding
one last-place unit for the upper endpoint. For $0\le x\le1/2$ use
26 alternating terms for $\arctan x$, rounding every signed scaled
term down. For the upper endpoint add 26 units of rounding error and
the first omitted term rounded up. On $[1/2,1]$ use
$\arctan x=\pi/4-\arctan((1-x)/(1+x))$, and above one use the
reciprocal identity. The bounds for $\pi$ follow from
$16\arctan(1/5)-4\arctan(1/239)$. All angular comparisons reduce
to these bounds. For example $f(x,t)=\arctan\sqrt{(4t-x)/x}$
on its positive interval. In the critical projection calculation
the cosine $z$ of the corner angle and $t=\sqrt{y}/(2D)$ satisfy
$0<z<t<1$, so $\cos(\arccos z-\arccos t)$ increases in $z$ and
decreases in $t$. This permits a separate endpoint test for that box.

Each logged integer is the floor of $10^{12}$ times a positive lower
bound on the terminal tests in that family. In the block proof the
test is either a strict angular exclusion or the remaining charge
margin with the factor $\beta$ included. The different families
use different quantities and units. These figures support the
strict inequalities, without specifying a perturbation tolerance.
