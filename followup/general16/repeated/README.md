# Repeated contacts and arithmetic structure

**[A large even subset controls every real point](anchor/anchor.pdf)** · [Stability for integer squared distances](anchor/large.pdf) · [Proof guide and checks](anchor/README.md). In either sign of the distance bands, the sharp bound holds if even squared distances occur throughout a subset of density at least $39/40$ of the target, or integer squared distances throughout a subset at $159/160$. Every squared distance in the whole packing must then be integral.

**[The mixed case under a triangle condition](mixed/separated.pdf)** · [Earlier estimate](mixed/pure.pdf) · [Proof guide and verification](mixed/README.md). Assume the same sign of the sine of half the squared distance times $\pi$ throughout. Squared distances may now have any common odd denominator, including odd numerators. The sharp bound holds if every triangle with two integral squared sides has all three integral. This includes cyclic odd quotients. A fractional squared distance forces a relative gap of at least $1/4096$.

**[Sharp in the complementary bands at every odd denominator](oddall/odd.pdf)** · [Companion proof](oddorder/roots.pdf) · [Guide and checks](oddall/README.md). Take half the squared distances in $\frac1q\mathbb Z$ for any common odd positive integer $q$, with squared distances avoiding all $(4j,4j+2)$ or all $(4j+2,4j+4)$. A single squared distance that is not even forces upper density at most $4095/4096$ of the target. No prescribed grid or period is needed.

**[A sharp bound allowing thirds](three/ternary.pdf)** · [Companion proof](three/thirds.pdf) · [Guide and checks](three/README.md). In dimension sixteen take squared distances $s$ with $3s/2$ integral and always in $0,3,4,5$ modulo six, or always in $0,3,1,2$. A single fractional squared distance forces a density gap of at least $1/4096$ relative to Barnes–Wall.

**[The sharp bound with integral squared distances and a single odd residue](odd/integer/integer.pdf)** · [Proof guide and checks](odd/integer/README.md). In dimension sixteen, allow all integer squared distances provided the odd ones are congruent to each other modulo four. No assumption on binary rank, determinant or periodicity. The bound includes a quantitative cost for each site involved in an odd pair.

**[Sharp in all binary ranks on two grids](odd/layers/slice/README.md)** · [Five pages](odd/layers/slice/grids.pdf) · [Four-page slice estimate](odd/layers/slice/slice.pdf). On either even unimodular lattice scaled down by $\sqrt2$, the sharp bound holds when all odd squared separations have a single residue modulo four. This includes all ranks on those grids. This forms the grid case in the proof for all determinants.

[The dual lattice index bound](index/README.md) narrows the rational periodic problem. Beyond these bands, [four-site phase averages](phase/README.md) give an equality test. The [new lattice embedding](embedding/README.md) settles the periodic equality case. [Period recovery](short/README.md) provides a test on short frequencies in arbitrary packings.

[Six-page proof](endpoint.pdf) · [LaTeX](endpoint.tex) · [Arithmetic and example](check.py) · [Output](check.log) · [Plan](plan.md)

The **complementary bands** for packings of unit balls allow squared distances
$$
          4,\quad [6,8],\quad [10,12],\quad [14,16],\quad \ldots .
$$

## Result in dimension sixteen

* Above $20071/24576$ of the Barnes–Wall density under this rule the entire set of centers lies in finitely many translates of one lattice with rational Gram matrix. A single translate need not suffice for the general arithmetic statement. Remark 5 gives an example with irrational offsets at low density.
* The supremum of densities under this rule equals the supremum for **periodic packings on rational lattices** with the same rule. A strict violation of Barnes–Wall would give such a periodic violation. The period and denominators are unbounded in the argument. Different sites in the period cell need not form a subgroup.
* For this equality of suprema one can even assume the rule only asymptotically in a chosen open cone, with errors tending to zero. See Corollary 4 for the precise quantifiers.

The sharp density bound remains open for the resulting periodic examples. For arbitrary distances we still need an argument that can allow the missing bands.

[Integer squared distances](odd/layers/README.md) at binary ranks twelve through sixteen now give a strict density gap. This leaves integer examples at binary ranks up to ten and examples with noninteger distances. The [dual index bound](index/README.md) holds on rational grids without integrality.

## Why arithmetic appears

Theorem 2 applies in any dimension with any omitted open arc of squared distances modulo a period. A displacement $u$ at the endpoint of that arc which repeats at positive upper density forces every center onto finitely many congruence classes of planes perpendicular to $u$. In the proof, shifts $h$ between occurrences force both $u+h$ and $u-h$ to be permitted. Small changes in the linear term in $u$ must then be bounded by a quadratic term. In the internal coordinates of the [row theorem](../distant/distant.pdf) this would permit arbitrarily many disjoint translates of one positive-density set inside a fixed strip unless the linear term vanishes on a subspace.

Two further steps matter. The [reversed kernel and cap proof](../defect/interpolate/full/even/quad/reverse/reverse.pdf) force enough repeated contacts to span sixteen dimensions. One gets at most 3419 contacts in any fifteen-dimensional subspace under these bands. Then Lemma 3 handles the irrational shifts between lattice cosets. Removing a few sites gives a uniform margin on cross distances and permits rational approximation and periodic repetition.

## Checks and dependencies

Run in this directory with Python 3 and the standard library.

~~~sh
python -ISB check.py | diff -u check.log -
cd ../defect/interpolate/full/even/quad/reverse
python -ISB exact.py | diff -u exact.log -
~~~

The first program checks the new constants in Section 4 and five periodic approximations to the example in Remark 5. The second checks the earlier cap arithmetic. The arguments using recurrence, linearity and limits are mathematical proofs requiring independent review.

For Section 2, the simultaneous lifts in the second item come from the **last proof** in Section 3 of the [row paper](../distant/distant.tex), taking differences in each part after fixing the index, translate and residue. Section 2 of that paper uses the finite counting argument in Section 3 of the [spectral gap paper](../gap/gap.pdf). For Section 4 only Sections 4 and 6 of the [reversed kernel paper](../defect/interpolate/full/even/quad/reverse/reverse.tex) are invoked, with all caps included.
