# Arbitrary denominators, including irrational offsets

[Eleven-page proof](four.pdf) · [LaTeX](four.tex) · [Plan and translated-sphere correction](mixed-plan.md) · [Independent finite tests](colors.py) · [Output](colors.log)

**Main consequence for packings.** Suppose all squared distances between distinct centers are four or belong to $[6,8],[10,12],[14,16],\ldots$. There is no assumption on denominators, a grid or periods. Use mass equal to 256 times upper uniform number density. If the total mass $F$ is at least 16, then

* in growing balls realizing the mass at least three quarters of ordered pairs in the limit have even squared distance,
* an actual subset of mass at least $3F/4$ has every squared distance rational with individual denominator below 17,000,
* an actual larger subset of mass above $F-1.452$ has all squared distances with one common denominator dividing $L_{17000}L_{1600000}^2$, where $L_n=\operatorname{lcm}(1,\ldots,n)$. Its power of two is at most $2^{54}$.

The first claim means the lower limit is at least three quarters. The arithmetic subsets need not be periodic or have positive lower density. The diameter of a ball does not enter the denominator bounds. The common integer is very large. These statements do not suffice for the sharp density bound, even within the bands.

The proof first bounds the operator norm of the graph of all non-even pairs by four in mass units. This part is independent of packing separation and works for either weak sine sign on a finite union of translates of any rational lattice. It is also the first step of the real-packing corollary, using [the endpoint theorem](../../endpoint.pdf) to put the sites on such translates at high density. To keep all the limiting masses simultaneously, the proof enlarges the supports on a compact group and then periodically extends rational approximants. This construction is for the graph alone and may lose packing separation.

The [dyadic argument](README.md) provides the underlying line count and has better constants for those grids. For the new general case, colors at one label differ by elements of a finite quadratic group. An endpoint repetition in the scalar induction enforces singular differences in the odd part across two sets of colors. Lemma 4 controls their combined size. A translated zero set need not descend through an arbitrary quotient. The proof uses a separate three-element argument at the smallest odd quotient.

## Checks

~~~sh
python3 -ISB colors.py | diff -u colors.log -
python3 -ISB verify.py | diff -u verify.log -
~~~

The paper does not need these programs. They check the constants and small models. For the color lemma the code calculates the exact maximum sum of two nonempty sets by solving a clique problem on two copies of the color graph. For each of 49 models the two orientations are tested. Each row gives two model indices, group size, the integer part of four times its square root, then the maxima for the single, singular and joint problems under each orientation. The first lines also enumerate all possible scalar supports modulo two and four allowing an arbitrary additive phase per pair of low labels. These finite tests are separate from mathematical review of the proofs.
