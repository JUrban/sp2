# A large rational part forced by complementary distance bands

[Eight-page proof](offset.pdf) · [LaTeX](offset.tex) · [Finite-order companion](finite.md) · [Research notes](plan.md)

## Result for real packings

Use mass equal to 256 times upper uniform number density. Barnes–Wall at minimum distance two has mass 16. Suppose all squared distances between distinct centers are four or belong to $[6,8],[10,12],[14,16],\ldots$.

* At mass at least **15.996**, an actual subset of mass above **15.9** is contained in a translate of a full lattice with rational Gram matrix.
* If every rational squared distance is integral, **the sharp upper bound holds**. Irrational squared distances can be arbitrary within the stated bands. Even one of them forces mass below 15.996.

The [endpoint theorem](../endpoint.pdf) first gives finitely many offsets of one rational lattice. Periodic approximation could introduce new rational nonintegers. Here the subset is taken from the original packing, so the [integral-subset corollary](../anchor/large.pdf) applies directly.

## Independent estimate on the offsets

Theorem 3 takes arbitrary sets on translates of a common rational lattice, where offset differences are irrational in its coordinates. It needs only that the half squared distances modulo two between each two sets lie in one closed semicircle. This semicircle can depend on the pair of sets. There is no separation or sign condition within a set.

1. For two sets the product of their upper masses is at most **1/16**, sharply. The phases at a given residue must fit in a short arc. Center the arcs and compare a weighted sum with a finite character table norm.
2. Order the offsets by an injective real linear form on their integer coordinates modulo the rational span of the lattice. Conditioning on the character for two offsets leaves distinct characters from all intervening offsets. Bessel's inequality gives a sharper product bound, decreasing as the inverse square of their index distance in the order.
3. If the largest mass is $M>0$, all the others together have mass at most $\min(11,1.52/M)$. In particular many tiny groups cannot replace a single large group near the target.

The proof is analytic and uses no computer certificate. The finite-order companion instead counts pairs having non-even squared distance between two translates of one even lattice. The rational squared distances left in the largest group remain a major issue. The unrestricted packing problem remains open.
