# A short test radius for transitive models, with any number of vacancies

**Theorem 6.** Suppose a periodic model $X$ of minimum distance $r$
has [properties 1 and 2](README.md#two-properties-of-the-reference-framework)
and its isometry group acts transitively on its sites. Let $\rho$ be
its covering radius. Let $D\ge r$ be such that every isometric inclusion
of a full closed model $D$-ball about a site into $X$ is the restriction
of a symmetry. Then [Theorem 2](local.md) holds with any prescribed
$$
 L>\max(2\rho,D+r).
$$
The positive tolerance may depend on $L$. There is **no** restriction
on how many model positions can be vacant in the local charts.

For a lattice, one can take $D=r$. The contact vectors generate the
lattice by connectivity from §1 of Theorem 2. Hence any isometric
inclusion of the full contact star takes its generators to the lattice,
and covolume gives equality.

## Proof

Use the proof of Theorem 2 with the following changes. Choose
$\max(\rho,D/2)<R<L/2$ in the smooth integral for $U_p$. The model
volumes $U_a(X)$ equal $V$ individually by transitivity and coverage.
There are no constant transfers to make. Call a site deficient if its
chosen chart misses a label within radius $D$. Then
$$
 U_p(Y)\ge V+\beta{\bf1}_{p\ \mathrm{deficient}}-C\epsilon
$$
for a fixed $\beta>0$. Indeed comparison of the denominators as in
(3) works since the chart sees more than $2R$ and the model denominator
is bounded away from zero. The term from a missing label and the
numerator are both bounded below on a ball about the midpoint of fixed
positive radius smaller than $R-D/2$.

We justify using larger patches away from these deficiencies. Given
any finite target radius $T$ avoiding model distances, there is a
**fixed** finite $J$ such that if there are no deficient sites within
$J$ of $p$, its full $T$-ball matches a full model patch with error
tending uniformly to zero as $\epsilon\to0$. To see this first work
with an exact limiting configuration, where each indicated chart is
full to $D$ and defined on the open $L$-ball. Across a model contact
step the labels agree up to a symmetry, since one chart sees the entire
full $D$-ball about the other center and $L>D+r$. Thus one can develop
the model along contact paths. Use fixed paths from the starting site
to every model site within $T+2\rho+1$. There are finitely many of
them by §1 of Theorem 2 and transitivity. Take $J$ larger by one than
the maximum distance reached along them. The development supplies all
these model points in the same frame and compatible charts at each of
them. No additional point within $T$ is possible. It would be within
$\rho$ of a developed point and therefore mapped into the model by
its chart, contradicting the fact that the entire nearby model has
already been supplied. Taking local limits, as in §4 of the
[Kummer patch proof](patch.md), gives the assertion for approximate
charts with this same $J$.

Fix $H,K$ and all the finite supports in (5), (7) and (8) of Theorem 2,
with enough room for comparing overlapping charts. Then choose $T$
much larger than these radii and $J$ as in the preceding paragraph.
Call sites with no deficiency within $J$ safe, and use at each safe
site a full $T$-chart with tolerance $\delta\to0$. Turn on the
first-order transfers only between safe sites. Let $e_p,S_p$ be as
before in those full charts and zero elsewhere. Call $p$ good if
every site within $2T$ of it, including itself, is safe. Every other
site lies within $2T+J$ of a deficient one, a fixed radius independent
of both error tolerances. The arbitrary overlaps of safe charts agree
on the necessary labels up to a symmetry by §3 of Theorem 2.

On good sites (7) and (8) now apply unchanged. On the other sites the
general lower bound on $U_p$ above loses at most $C\delta$ from
transfers. The same summation in §6 of Theorem 2, using
$\epsilon+\delta$ as the small parameter, proves the count. In periodic
equality the charts may again be chosen periodically and exact
congruence follows as there.

## Simply laced irreducible roots

In particular the hypotheses hold for every irreducible simply laced
root lattice, taking squared minimum two. Here are elementary details.
The norm-two roots generate the lattice, and their reflections preserve
them. The sum of the root dyads is scalar since it commutes with every
reflection. Every root is then an eigenvector and nonorthogonal ones
have the same eigenvalue by symmetry of the sum and irreducibility.
The dyads span the symmetric matrices. Indeed if a symmetric form
vanishes on all roots, use the basis of simple roots. The sum of
simple roots along any shortest diagram path is a root, by successively
reflecting in the next vertex (its pairing with the partial sum is
$-1$). Induction on path length gives vanishing of every mixed entry
of the form. This proves property 1.

For any nonzero real vector $x$, the roots not orthogonal to $x$ span
the space. Their span is invariant under reflection in each of them
and also in each orthogonal root since such a reflection fixes $x$.
Irreducibility gives the assertion. Thus any root $r$ orthogonal to $x$
pairs nontrivially with a nonorthogonal root $s$. Their pairing is
$\pm1$ and the reflection of $s$ in $r$ is another nonorthogonal root.
Their difference gives $\pm r$, so the nonorthogonal roots generate
the whole lattice over the integers. Applying this to any nonzero
real or imaginary part of a displacement proves property 2.

For $A_2,D_3,D_4,D_5,E_6,E_7,E_8$ the counting result gives the
respective lattice densities under arbitrary locally embedded subsets
with small positive errors. In dimensions 5–7 the earlier
[approximate root theorem](../../geometry/stability.md) gives other
conditions allowing some unconstrained neighborhoods.

