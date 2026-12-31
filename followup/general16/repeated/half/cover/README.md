# All half-integral squared distances under a common band condition

[Final step, nine-page draft](cover.pdf) · [LaTeX](cover.tex) · [Previous steps](../README.md) · [Development notes](../rotations/plan.md)

## Result

Let $P$ be any packing in dimension sixteen with separation at least two. For every squared distance $d$ between sites, suppose $2d$ is an integer and the values $\sin(\pi d/2)$ have a common weak sign. For the nonpositive sign the allowed squared distances between distinct sites are four and the half-integers in $[6,8],[10,12],[14,16],\ldots$.

The proof gives the sharp upper uniform ball density $\pi^8/(16\cdot8!)$. If a single squared distance is nonintegral, the density is strictly below $3199/3200$ times this value. This applies to arbitrary subsets, including nonperiodic sets, even if the exceptional distance occurs only once.

**Scope.** The proof needs the sign restriction. The unrestricted 16D problem remains open. [Odd denominators](../../mixed/modules/README.md) have a separate proof. Denominator two and odd denominators together do not yet handle a common denominator of six.

## Reading order

1. [Initial reduction](../half.pdf) uses a modified product on binary labels to reduce to subsets of two half grids. It also bounds the mass lost in selecting an integer subset. [The integral case](../../odd/integer/integer.pdf) and [the large subset theorem](../../anchor/large.pdf) supply earlier inputs.
2. [Opposite pairs](../pairs/pairs.pdf) establishes a product bound between mass in a prescribed pair direction and mass of sites rotating the phase in this direction. It resolves polar rank two.
3. [Two tests](../faces/faces.pdf) requires four sites with independent differences and integral squared distances in any high-mass example of positive rank. This resolves polar rank four.
4. [Twelve bits](../rotations/twelve.pdf) shows the loss in mass capacity from restricting to a smaller parity coset. Seven arithmetic steps resolve polar rank twelve.
5. [A necessary quarter turn](../rotations/aligned.pdf) forces at least one rotation and combines the mass-weighted losses on many characters.
6. [The present proof](cover.pdf) settles the remaining ranks six, eight and ten. Section 4 compares the two charts of binary tests simultaneously. For their overlapping directions the worst product of weights comes from aligning the two lists in decreasing order. Section 5 charges low root counts more in the outer selection. Section 6 counts unpaired directions also forced by odd neighbors. Section 7 checks all cases.

## Reproduction

The first computation uses padded sorted price lists and a bisection cover in the two exterior masses. It excludes 4,230 closed rectangles across 405 choices of dimensions and universality, or 2,490 cases including root data. The second uses actual list lengths, explicit word sums and subdivision by thirds in the total exterior and aligned masses, excluding 5,872 regions. These are interval checks. Neither samples a grid of masses.

~~~sh
python -ISB cover.py | diff -u cover.log -
python -ISB cross.py | diff -u cross.log -
~~~

Use Python 3.10 or later with the standard library and assertions enabled. Both programs check the finite implications of the inequalities in the draft. The mathematical derivation and the cited drafts still need outside review.
