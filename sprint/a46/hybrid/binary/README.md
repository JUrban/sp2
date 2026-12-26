# Sharp density for half-grid D7 layers in dimension nine

**Theorem.** Take complete parallel $D_7$ layers over the plane with a common translation lattice, in a packing at minimum separation $\sqrt2$. If their shifts all belong to a translate of $\tfrac12\mathbb Z^7$ in that lattice's coordinates, the upper number density is at most one. The [four-class construction](../../../../local/d7-four-shift-fibers.md) attains it.

See also the [local tolerance theorem](../local.md) for a version requiring only sufficiently small half-grid errors on the differences at projected distance below $\sqrt2$.

No triple condition on the labels is needed. The proof allows binary labels with Hamming distances at least four on every pair of a local triangle. This removes the additional hypothesis of [the mixed bound](../../../a07/mixed.md) in the half-grid case. The [hybrid rank test](../README.md) suggests the assignment inside a smaller disk. The larger sectors kept below are needed for areas near unit-length edges.

## The finite planar assertion

Let the sites form any finite planar set. A label comprises seven bits and a parity bit. For distinct sites $p,q$ at Hamming distance $k$ on the first seven bits impose the following lower bounds on squared planar distance.

* For $k>0$ the lower bound is $2-k/4$.
* For $k=0$ it is one for unlike parity and two for like parity.

Each layer gives such a label by subtracting the common shift origin and writing its shift as a vector of zeroes and halves plus an integer vector. Take twice the former and the parity of the sum of the latter. Indeed a half-integer coordinate allows either parity when rounding, giving squared internal distance $k/4$ for $k>0$. At $k=0$ the internal square is zero or one.

Write $R=1/\sqrt2$, $D=3/5$, $C=4D^2=1.44$ and $T=5/4$. We prove
$$
 |F|\le 2\,\operatorname{area}\left(\bigcup_{p\in F} B(p,R)\right).
$$
Applying this in large squares gives the planar upper density two. Each layer has covolume two and a uniformly bounded fundamental tile, giving the theorem by [the cube and ball count](../../../a01/README.md).

For bookkeeping, write $H(p,q)=2-k/4$ for $k>0$ and $H(p,q)=1$ for $k=0$. We call the first seven bits alone the binary label. Select the pairs with $k\le3$. A **negative triple** is three sites with no selected pair. Its three values of $H$ are, up to permutations,
$$
 (1/2,1,1),\qquad (3/4,3/4,1),\qquad (1,1,1).
$$
Indeed each of seven bit positions contributes zero or two to the sum of the three Hamming distances. The enumeration in [common.py](common.py) also checks the possibilities by fixing the first label at zero. For an ordered triple a given signature of three $H$ values fixes the counts of each of the four possible coordinate types on the remaining two labels, hence fixes it up to coordinate permutation.

## Retained pieces

Let $V_p$ be the radius-$R$ disk centered at $p$ cut by the perpendicular bisectors of all selected pairs at $p$, retaining the half-planes of points closer to $p$. Ignore ties and boundaries in all area and multiplicity statements. Only selected neighbors at distance below $\sqrt2$ can cut the disk. Use their bearings as directions with squared lengths $X$.

| Direction | Range |
|---|---|
| Short | $1\le X<T$ |
| Ordinary compact | $T\le X\le C$ |
| Long | $C<X<2$ |

A compact direction means one of the first two rows. All compact bisectors have active sides containing their perpendicular feet in relative interior. Indeed two selected neighbors at $p$ have mutual squared distance at least $1/2$ by the Hamming triangle inequality. If $X\le C$ and the other square is $Y$, then $X-Y\le C-1<1/2$, so the foot of the first bisector is strictly on the allowed side of every other one. Compact feet are inside the disk.

Short neighbors have the same binary label as $p$ and the other parity, so two such neighbors have mutual squared distance at least two. A short bisector ending at a corner in the interior of the disk must meet a side from a different binary label. The corresponding triangle $p,s,t$ has
$$
 X=|ps|^2<T,\quad Y=|pt|^2\ge T,\quad c=|st|^2\ge T,
$$
where $s$ is short. Both $pt,st$ are selected since $p,s$ have the same binary label. All three squares are below two, so this **mixed triangle** is acute. When $Y,c<7/4$, [the mixed-corner lemma](../../../a07/mixed.md) ensures that the same corner occurs in all three regions, with no extra selected ties. Its hypotheses hold because the half-grid differences have $S=k/2$, and a selected difference of nonzero Hamming distance forces a squared planar gap at least $5/4$. The lemma about fourth competitors uses no assumption on triples elsewhere.

Call a mixed triangle **critical** if $X\le1.02$ and $Y,c\le1.28$. At each of its three vertices the two half-sides from the feet of the incident edges to the common corner are well defined. A half-side sector means the triangle with that half-side as base and the corresponding site as apex.

Within $V_p$ use the following assignment.

1. At radius at most $D$, keep the point unless there is a negative triple $p,q,r$ with both $q,r$ closer than $p$.
2. At radius greater than $D$, keep only the sectors to short sides and the two half-side sectors of every incident critical corner.

The first rule uses just the distances. The second keeps the specified pieces independently of any closer unselected sites.

The [multiplicity proof](multiplicity.md) shows that the resulting sets cover each point at most twice, apart from boundaries. The [area proof](area.md) gives total area at least $|F|$. Together they give the finite assertion above.

## Verification

Run the following at repository root with python-flint and assertions enabled.

```sh
venv/bin/python -B sprint/a46/hybrid/binary/multiplicity.py
venv/bin/python -B sprint/a46/hybrid/binary/charge.py
venv/bin/python -B sprint/a46/hybrid/binary/conflicts.py
```

See [replay.log](replay.log). These checks use rational subdivision and directed Arb balls at 100-bit precision. Unresolved cells are bisected on a longest coordinate, terminating by assertion if a check fails to close. No proof assistant is used.

For squared radii $x,y$ and squared gap $c$ the angular function in [common.py](common.py) is
$$
 G(x,y,c)=\arccos\frac{x+y-c}{2\sqrt{xy}},
$$
clipping the cosine to $[-1,1]$. This is a lower bound for the smaller angular distance when $c$ is a lower bound on squared separation. A lower bound over a rectangle of $x,y$ is obtained by taking the largest cosine at its four corners. In each radial variable the cosine is of the form $au+b/u$ for positive radius $u$ and $a>0$, so has no interior maximum. In particular increasing the radii weakly decreases the angular bound when $|x-y|\le c$ throughout the increase.

See [vanishing local slack](slack.md) for the limiting square and mixed sectors forced by tightness.

The [periodic equality and local stability result](equality.md) gives the double square grids and the family of parallel rows, including transitions between distinct complementary word pairs.

## Second numerical check with integers

Run `venv/bin/python -B sprint/a46/hybrid/binary/rational.py` for a [standard-library replay](rational.py) independent of the first implementation. It enumerates all negative triples with the first word fixed at zero and takes the union of the possible fourth-label types for each signature. It uses 96 radial steps in the overlap test. See [the output](rational.log).

The intervals have integer endpoints scaled by $10^{22}$. Products, reciprocals and square roots round outward with integer division and integer square root. For nonnegative cosines the identity used is
$$
 \arccos z=4\arctan\left(\frac{\sqrt{1-z}}{\sqrt2+\sqrt{1+z}}\right).
$$
Use reflection for negative cosines and Machin's identity for $\pi$. All arctangent arguments are checked in $[0,1/2]$. Enclose the alternating series through degree 61 with a nonpositive remainder bounded in magnitude by the degree 63 term.
