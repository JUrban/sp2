# December 31 at 07:51 UTC · A possible arithmetic reduction

[Complementary distance bands](../defect/interpolate/full/even/quad/reverse/README.md) · [Recurrence of rows](../distant/README.md) · [Clique tests](../mean280/clique/README.md)

A violation of the sharp bound under the complementary distance bands would have a positive upper density of centers whose contacts span the whole space. The contact cost bound forces mean degree above 4320. For a configuration contained in dimension fifteen the extra second moment in the cap inequality should give a strict bound below this number. By local finiteness of differences some full contact frame would repeat at positive upper density.

## Repeated endpoint

Normalize with $Q(h)=|h|^2/q$ and $B(h,t)=2h\cdot t/q$, working modulo one. If $Q$ is restricted to the negative half-circle and $x,x+u$ are a repeating pair with $Q(u)=0$, then for a difference $h$ of starts
$$ Q(u\pm h)=Q(h)\pm B(h,u). $$
When the rows are close, the linear term in $u$ must be bounded by the quadratic term.

The proof of row recurrence supplies a lattice in physical and internal space. Each difference $u$ has a lift $(u,u')$. On a positive-density subset of the starts the differences $h$ have bounded internal coordinates $h'$ as well as a dual lift $(2h/q,h'')$ in the dual lattice. Thus
$$ B(h,u)\equiv-h''\cdot u',\qquad 2Q(h)\equiv-h''\cdot h'. $$
For small internal coordinates any such difference of starts must satisfy
$$ |h''\cdot u'|\le |h''||h'|/2 .$$
In the group of differences with both lifts, take the closure of the internal coordinates. The linear term must vanish on the vector part. Otherwise, arbitrarily many small multiples of a suitable internal coordinate would violate the inequality. Translating the starts by the corresponding multiples in physical space yields arbitrarily many disjoint copies within a single bounded strip. This contradicts positive upper density. The remaining discrete quotient sees only finitely many values on a bounded set. Relative denseness of differences of starts and local finiteness of the iterated differences of the whole packing should extend finiteness of $B(u,\cdot)$ to the entire set.

## Physical patching

A spanning family of repeated endpoints would therefore put the packing in a finite union of translates of a common lattice. The lattice must have rational Gram matrix in this scale. The offsets might be irrational. Group the rationally shifted components and select a sublattice so that on any two fixed cosets, the distance residue is the sum of two characters and a constant. For an irrational cross character the two positive-density supports must fit in arcs whose total length is at most one half. Trim the ends, approximate the characters by rational ones, and repeat large blocks on a sublattice preserving the approximations. The aim is to obtain a rational periodic counterexample if there is any. Check short separations across blocks and possible loss from gaps in the compact phase sets.

This reduction would apply to complementary bands, still a restriction. The main open problem is to avoid assuming distance gaps in the first place.
