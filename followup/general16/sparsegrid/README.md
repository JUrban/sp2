# Arbitrary occupation with doubled Barnes–Wall periods

**[Both individual parity sets](../distant/steps/steps.pdf#page=5)** now have sharp bounds and stability for arbitrary occupancy. The odd part uses the [maximum outer shell](star/maximum/README.md). Mixing the two parity sets remains open.

[Paper](torus.pdf) · [TeX](torus.tex) · [Independent integer check](check.cc) · [Log](check.log) · [Original experiment](plan.md)

**[Marked contacts](marked/README.md)** gives a factor below 1.029653 for arbitrary occupation, with no periods. It uses two directional inequalities in addition to the four-shell test.

**[Contact deficits and missing periods](kiss/torus/README.md)** gives a sharp averaged criterion on all 256 phases, with a price for missing periods. The local variant applies on approximate grids in varying orientations and permits some pairs at squared distance five.

**[The full eight-step cell](columns/eighth/eighth.pdf)** · [Tests and proofs](columns/eighth/README.md). With this grid and these periods the density is at most 1.022662 times the target for arbitrary occupation. The sharp bound follows if sufficiently few of the squared-distance-ten pairs occur alongside certain contact triangles. The local part needs no periods. It uses two projected shell counts and a separate determinant argument for odd products.

**[Fourwise uniform lifts](columns/columns.pdf)** · [Hypotheses and checks](columns/README.md). Eight-step periods on the Hamming grid suffice if each fiber over a position modulo four has uniform projections on four bits. This includes all period subspaces with dual minimum distance at least five. Equality recovers all four-step translations. Two separate contact inequalities and an estimate for the exceptional Fourier modes also hold beyond this class.

**[4320 contacts on the reciprocal grid](kiss/README.md)** for arbitrary occupancy without periods, with first and second moment rigidity even at deficit one.

**[Sixteen at a signed axis](halves/axis/README.md)** removes the restriction on outer distances in the mixed count. The maximum finite charge for a pair at squared distance five is now 102 in units of 131072 per center.

**[Pair charges between short shells](transfer/README.md)** prove the sharp bound when mixed neighborhoods with local odd distances obey a coset condition. This includes neighborhoods with weight up to 528.

**[A single forbidden distance](halves/one/README.md)** suffices for arbitrary sites on the grid. Avoid squared distance five or allow a vanishing density of such pairs. Squared distance seven is fully permitted.

**[A sharp bound without squared distances five and seven](halves/README.md)** uses arbitrary sites on the grid with no period assumption. It gives a quantitative bound for violations. The new single-distance result handles the exceptional mixed neighborhoods.

**[A sharp result on all 136 even classes of the dual](even/even.pdf)** · [Hypotheses and checks](even/README.md). No periods required. Equality for a periodic packing forces periods $2L$ and even squared distances. There is a local stability term and an inequality on all 256 classes with an error depending on correlations.

**[A sharp bound on all 2048 parities with four-step periods](paired/paired.pdf)** · [Hypotheses and checks](paired/README.md). Arbitrary occupation allows at most 1,048,576 of 134,217,728 sites. Equality forces all 31 translations by twice an affine word in integer coordinates, and all squared distances even in unit ball coordinates. The scalar Fourier bound on this group leaves a strict gap. The proof now permits the doubled cell with periods $4D_{16}$, recovering the original periods at equality.

**[A sharp result on 1152 parity classes and a contact test on all 2048](flow/faces/README.md)** uses the signed subsets of the earlier argument and two new orientations. It needs no period assumption.

**[A sharp result without period assumptions on 928 parity classes](flow/README.md)** uses the coordinates of the extended Hamming code, divided by $\sqrt2$. Arbitrary affine and bent parity words are allowed, with no restriction on the lifts. The proof also gives a sharp mixed count for inner axis vectors and outer signed six-sets of index sum zero.

**[Squared separation eight in the same torus](eight/README.md)** has sharp size 256. In packing coordinates this allows arbitrary occupation of half Barnes–Wall with periods containing twice its dual. This extends the two comparable cases for binary grids.

**[A factor of 1.032946 without period assumptions on the reciprocal grid](five/five.pdf)** · [Source and checks](five/README.md). With all sites through squared radius five, the occupied and vacant tests can use the same three-point probabilities. The restriction on locations of centers remains.

**[A factor of 1.047551 on the reciprocal grid](contact/contact.pdf)** · [Source and checks](contact/README.md). Identifying contact triangles with triples in the previous test reduces the gap on this grid by more than half. Arbitrary periods and nonperiodic choices are allowed.

**[A bound with no period assumption on the reciprocal grid](mean/mean.pdf)** · [Source and checks](mean/README.md). Arbitrary subsets of $G=L^*$ have at most 1.109107 times the Barnes–Wall density at separation two. This goes below the exact scalar Fourier barrier of $623/548$.

Let $L$ be Barnes–Wall of minimum length two, $G=L^*$ the reciprocal grid. Any subset of $G$ at minimum distance at least two with periods containing $2L$ has number density at most $1/16$, with equality only on the [periodic equality list](../../solo16/modular.pdf). This is a sharp bound on **every** arrangement of up to $2^{24}$ possible sites under these periods. No linearity assumption on the occupied classes is needed. The question with arbitrary periods remains open here.

* More precisely, if $m$ classes are occupied and $P$ ordered pairs between them have odd squared distance then $m^2+P\le65536m$. Equality in the bound on $m$ forces even squared distances.
* The same density bound allows displacements of the sites by less than $(2-\sqrt3)/2$ for the given periods. The paper also treats small simultaneous affine deformation and individual movements and gives a rigidity statement. This last result uses [vacancies and strain](../holes/holes.pdf) and the [discrete Korn inequality](../korn/korn.pdf).

## Verification

The sign proof in the paper is analytic. For a separate verification, run from this directory with a C++20 compiler and 300 MB available memory.

~~~sh
g++ -std=c++20 -O3 check.cc -o /tmp/check16
/tmp/check16
~~~

The program constructs the two forbidden shells and the full odd indicator. It transforms the resulting integer array by the direct product decomposition and checks every Fourier coefficient. See the last section of the paper for the coordinates and size bounds.

## Intermediate period cells

[The classification](periods/README.md) proves the sharp bound for 133,523 period lattices between $4G$ and $2L$, and recovers $2L$ periods at equality. All other cases in this range admit a strict obstruction to the Fourier linear program.

## Largest period cell in this range

[The exact limit of two-point Fourier tests for periods $4G$](four/README.md) is $140288/623$ where 256 would be needed. This is a restriction on a proof method. No larger packing has been obtained.

## A local result without periods

[All 512-point maxima](star/maximum/README.md) come from pairs of binary partitions and are antipodal. The classification also holds without a grid hypothesis for systems of 256 real lines with absolute cosines at most one third.

[The largest separated subset of the outer shell has size 512](star/README.md). An antipodal mark gives an exact four-point certificate. The mixed case involves the inner shell as well.
[The two short shells](mixed/README.md) yield a sharp weight 528 under a coset hypothesis. Examples of weight greater than 512 show that a simple pointwise argument for density fails.
