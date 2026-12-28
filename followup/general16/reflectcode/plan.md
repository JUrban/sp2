# Symmetry about every site

28 December 2026, 12:34 UTC. A reader proposes this class as a step toward general optimality. No condition on the metric of the period lattice.

## Exact reduction

Translate a site to zero. Composing point reflections gives periods $2(x-y)$ for every pair of sites. Thus $M$ generated over the integers by the sites satisfies $2M\subseteq X\subseteq M$, with $X+2M=X$. In particular $M$ is discrete. Lower rank has zero density. In rank sixteen write $C$ for the image of $X$ in $V=M/2M$. Conversely every such union is invariant under every one of its site reflections. The target is

$$|C|/65536\ \le\ \operatorname{covol}(M)/16.$$

The smallest nonzero vector of $M$ has length at least one. Let $F\subset V$ be the classes of all nonzero vectors of length less than two. Then $F$ excludes zero and is disjoint from $C+C$. A subspace of $V$ disjoint from $F$ of size at least $|C|$ recovers the [lattice theorem](../../solo16/single/README.md) directly. Do not assume that such a subspace always exists. If $C$ consists of zero and four independent vectors, the sums have weight at most two and contain no subspace of size eight. The forbidden five labels give a circuit of length five. Any three points give an affine plane of four points in the difference set after translation. This resolves up to four cosets over a period lattice.

We may use any full period lattice $L$ containing $2M$ and contained in $M$. The quotient $M/L$ is an elementary abelian two-group. When every labeling is considered only up to the **full** period lattice, the code has trivial translation stabilizer and spans affinely. In a proof by reduction, allow a smaller period lattice as well.

## Issues and tests

* All equality models in the [integral star classification](../../solo16/stars/stars.pdf) have these symmetries, by Section 12 there. The reciprocal grid case is already contained in the [torus theorem](../sparsegrid/README.md) with its larger allowed period cell. The lattice case uses one translate over the full period lattice. The problem allows arbitrary binary codes with no linearity.
* The cyclic triangle sum works on the new class. The inverse half combinations need not be allowed differences. For a fixed label $d$ the set $C\cap(C+d)$ is invariant under adding $d$. For representatives $u,v$ in class $d$, if $(u-v)/2$ is a difference from this smaller set then both halves are allowed. Try to exploit the associated multiplicities. With the larger set $C$ the assertion for both halves can fail.
* If the fraction of occupied classes exceeds $1/4$, $F$ must be sum-free. Three forbidden differences on a plane force occupancy at most one per plane. A sum-free $F$ implies that the short vectors of $M$ form an antipodal packing among themselves. If the short labels are contained in an affine hyperplane avoiding zero, reduce to an index-two packing lattice. Otherwise look at minimal odd relations.
* Test a radial Fourier bound on $M$ together with angular inequalities on its short vectors. The first sampled results gave a covolume around four, insufficient even to treat the five-coset case. Add long vectors to the triple inequalities. For codes with few translates one can also label the characters by the finite quotient. The aim is to find a sharp test before developing any large certificate.
