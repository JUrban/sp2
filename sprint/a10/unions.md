# Local perturbations of finite unions

**Theorem 3.** Let $X$ be periodic of separation $r$ and the disjoint
union of finitely many periodic sets $X_i$ of the same separation $r$,
each satisfying [properties 1 and 2](README.md#two-properties-of-the-reference-framework)
with its own periods. Then the [local hypothesis (2)](local.md) for $X$
implies the same counting conclusion
$$
 V\#(Y\cap B_T(y))\le |B_T|+O(T^{n-1}),
 \qquad V^{-1}=\sum_i 1/V_i ,
$$
for some finite radius and positive tolerance. Here $V_i$ is the volume
per point in $X_i$. No labeling of $Y$ by parts or compatibility
between neighboring charts is assumed. The parts of $X$ may have cross
contacts. If they have none and the $V_i$ are equal, periodic equality
implies that $Y$ consists of as many disjoint contact components as $X$,
each isometric to a model component.

For example this applies to **any** periodic packing having the roots
of a scaled $D_n$, $n\ge3$, among its contact periods. Take the parts
to be the translates of this root lattice. Its roots are perfect since
their dyads span the symmetric matrices, with a positive scalar sum by
signed permutation symmetry. For every nonzero vector the nonorthogonal
roots generate the lattice by the argument in the
[Kummer notes](../../constructions/kummer26/README.md#characters-nontrivial-on-the-horizontal-lattice).
Thus it has both required properties. There is no assumption here on
the displacements of the different cosets relative to one another.

## Proof

Use the [proof of Theorem 2](local.md) with the following changes. The
number of parts, their period lattices and their geometry are fixed
before any radius or tolerance is chosen.

**Finite ambiguity.** Each period lattice of a part has finite-index
intersection with a fixed period lattice of $X$ since its vectors are
in $X-X$, a finite union of cosets of that lattice. There is therefore
a common period lattice. Transport the entire decomposition, with all
auxiliary periodic data used below, under the symmetries of $X$.
There are only finitely many versions, using cosets of the common
period lattice in the symmetry group. Use their uniform average. In
particular no labeling of the parts needs to be intrinsic to short
neighborhoods. Use §3 of Theorem 2 for the union itself. Increase the
radius $A$ defining deficient sites to include steps of a connected
model graph, for example basis periods of the whole packing and
differences of motif representatives, in addition to the constraints
in §4. Use this graph when tracing a missing position back to a
deficient neighbor.

**Model volumes and variations.** For a point $a$ of part $X_i$ use
$\alpha_i=V/V_i$ times the raw volume computed with denominator from
$X_i$ alone, then average the resulting rules over all versions.
The integrands still sum to at most one since $\sum_i\alpha_i=1$.
Before averaging, use the constant and first-order transfers of §§4–5
computed for each part separately and multiplied by $\alpha_i$. Their
target volume per point is $V$ for every part. The constant transfers
have bounded range independent of $R$, with absolute sums decreasing
faster than any inverse power of $R$. Take $J$ to bound all their ranges
when choosing $A$.

**Volume available in the competitor.** At an integration point $y$ use
the following common rule for all points of $Y\cap B_R(y)$.

1. If there is a deficient site in this ball, use the original unsplit
   integrands of §4 with denominator from all of $Y$.
2. Otherwise, when there are sites present, take the chart of any site
   in this ball and read off the partition of the sites there for each
   version. Use the split integrands with weight $\alpha_i$ and denominator
   computed from the corresponding part, averaged over versions. This
   rule is independent of the chart chosen. Every site in the ball is
   full to $D$, so §3 applies to the whole region with a sufficiently
   large $L$. In either rule empty parts contribute zero.

In each case the integrands sum to at most one. These choices are
measurable, for instance by a fixed enumeration of the sites. At a
site $p$ compare the integral with its model split volume. Where the
split rule is used, read it in the chart of $p$. Each denominator is
bounded above by the corresponding complete model denominator plus
$O_R(\epsilon)$, as in (3). Where the unsplit rule is used, the same
estimate holds with the whole model. The two **model** integrands at
the same site differ uniformly by $O_N(R^{-N})$ for all $N$, by the
Fourier estimate of §4 applied to each periodic part. Their leading
terms coincide since $\alpha_i V_i=V$.

The unsplit rule only affects sites within $2R$ of a deficient one.
At a deficient site it is used throughout its own integration ball, so
the gain of $c R^{-n}$ in (3) is available. The constant transfers are
used when both sites are full to $D$, exactly as before. They work in
full at any nondeficient site and their possible loss at a deficient
site is smaller than $c R^{-n}/4$ for large $R$. Thus the analogue of
(6) is
$$
 W_p\ge V+\tfrac12 cR^{-n}{\bf1}_{p\ \mathrm{deficient}}
   -C_R\epsilon-\eta_R{\bf1}_{\mathrm{dist}(p,\mathrm{deficient})\le2R},
 \qquad \eta_R=O_N(R^{-N})\quad\text{for all }N.
$$
Only $O(R^n)$ sites per deficient point incur the last cost, with a
constant depending just on separation and dimension. Fix $R$ sufficiently
large to absorb it in half of the positive term upon summation. This
choice precedes that of the possibly much larger rigidity neighborhoods.

**Interior and equality.** In §5 choose $H$ to cover the necessary
supports in all versions, taking it also larger than $2R+A+4$.
Use the averaged first-order transfers when both endpoints are full
to $H$. For a patch full to $H$ record $e_p,S_p$ as the averages of
the quantities computed on the part of $p$ alone in each version.
All actual labels used for a single part are read from the same
chart. On sufficiently full patches the unsplit rule is never used at
$p$. Thus (7) holds with these averaged quantities by applying it for
each part, since the average of squared errors is bounded by the number
of versions times the square of their average. The positive coefficient
can be taken as the smallest among the finitely many weighted coefficients.

For (8), work within the corresponding part, using its own finite
formulas, contact paths, and overlapping affine bases. Increase $D,H$
as needed for the latter bases, with $D$ fixed before $A,R$. Take a
common $K$ sufficient for all versions. The label comparisons on full
patches of $X$ transport any one version at the center to a version at
each intermediate site. Its errors and extensions are bounded by the
number of versions times the corresponding averages. Hence (8) holds
with enlarged constants for the averaged quantities. Bad sites are
controlled by deficient sites via the connected bounded-step graph
specified above. The summation of §6 proves the desired count, with
the same stability conclusion for the modified errors.

In periodic equality all sites are good and all errors vanish for
each version. If there are no cross contacts in $X$, take $\epsilon$
smaller than a quarter of the positive gap to the next model distance.
Every actual contact is then internal to the component indicated by
a chart. Within that component each full patch is exactly isometric,
and every model contact there occurs. Along any contact path the label
comparisons transport the same component, since the partition into
contact components is intrinsic. The isometries on that part agree on
a shared affine basis. Propagating gives the entire model component
as one actual contact component, and accounts for all its incident
contacts. Each such component has the density of a single part.
If these densities agree, there can be at most as many components as
in $X$ by the counting bound applied to their union. Equality in the
total density then gives exactly that many.

