# A 27-dimensional upper bound for arbitrary planar sites over Vardy’s punctured stocks

The two explicit binary stocks from the Vardy-type 28-dimensional construction give a family in dimension 27 when three coordinates are replaced by a plane. Every packing in the family below has center density at most `1/sqrt(2)`, the published unrestricted lower bound in dimension 27. The earlier finite-family bound allowed one planar site per puncture label in each stock. The result here allows arbitrarily many independent planar sites per original codeword, with arbitrary choices between the two whole horizontal parity cosets at each site and with planar arrangements that need not be periodic. [Earlier planar obstruction and explicit stocks](https://github.com/alexlegeartis/SpherePackings/tree/main/research/vardy27_puncture_planar_20261127) · [Vardy, density doubling](https://doi.org/10.1090/S0002-9947-99-02169-8) · [Published density comparison](https://dspace.mit.edu/handle/1721.1/153311)

## The family

Let `C = {(x, Ax)}` and `D = {(Aᵀy, y)}` be the binary linear codes of length 28 whose matrix `A` has columns given by the cyclic shifts of the 14-bit integer 471. Choose three coordinates `F` and write a codeword as `(u,f)`, with 25 unpunctured bits `u` and three puncture bits `f`. The stocks have indices `b=0,1` respectively.

For each stock and each codeword, choose any collection of planar sites. At each site, include either or both whole translates

```text
b 1 − 2u + 4η + 4D25,
D25 = {x ∈ Z^25 : sum_i x_i is even},
```

where the choice is the parity of the sum of the integer vector `η`. One occurrence means one such parity coset at one planar site. The common horizontal period has covolume `2·4^25` and squared minimum 32, so the squared separation `μ` of every nonempty packing in the family satisfies `0 < μ ≤ 32`.

## Constant-weight blocks

For either stock and every selection of three coordinates, the checker finds a three-dimensional binary subspace whose seven nonzero words all have weight eight and whose projection onto the three coordinates is an isomorphism. Its cosets partition the stock into `N = 2^11` blocks of eight words. In each block, distinct words have differences of weight eight before puncturing. If their puncture labels differ by `g`, the horizontal squared distance between their cosets is exactly `4(8−wt(g))`. Every changed unpunctured coordinate permits either sign of the displacement of magnitude two, so the parity constraint never increases the minimum.

Let `A0 = μ−28` and suppose `μ > 28`. Colour the sites from a block by the parity of the puncture label attached to their codeword. Two different labels of opposite colour differ in one or three bits, so their occurrences have planar squared distance at least `A0`. Two different labels of the same colour differ in two bits, giving a planar squared distance at least `μ−24 ≥ 2A0`. Two occurrences of the same word have horizontal squared distance zero for the same horizontal parity and 16 for opposite horizontal parities. Their planar squared distance is at least `μ−16 ≥ 2A0`. Thus each block gives a two-colour planar set with squared minimum `A0` for unlike colours and `2A0` for like colours.

## The planar bound and all radii

Every such two-colour planar set has at most `1/A0` sites per unit area in the limit, uniformly over translated large squares. To prove this, intersect each Voronoi cell with a disk of radius `sqrt(A0/2)` about its site. Only sites of the opposite colour can remove positive-area caps. A cap from a neighbor at distance `d` has half-angle `θ = arccos(d/sqrt(2A0))` in `[0,π/4]`. The angular intervals of these caps have pairwise disjoint interiors. If an angle between two directions were smaller than `θ+φ`, the two neighbors would be closer than they would be at angle `θ+φ`, where their squared separation is `2A0 sin²(θ+φ) ≤ 2A0`. The cap area `A0(θ−sin θ cos θ)/2` is convex on `[0,π/4]`. Its chord bound and `Σ θ ≤ π` show that their total area is at most `A0(π/2−1)`. The truncated Voronoi cells therefore have area at least `A0` and disjoint interiors. Counting the cells in a square enlarged by `sqrt(A0/2)` proves the stated uniform bound. This is the two-colour area argument used in the earlier obstruction. [Prior planar area argument](https://github.com/alexlegeartis/SpherePackings/tree/main/research/vardy27_puncture_planar_20261127)

For any `μ > 0`, there is also a crude bound of `64/(3μ)` occurrences per unit planar area for each block. Partition its occurrences into the 16 classes distinguished by codeword and horizontal parity. Within each class the planar disks of radius `sqrt(μ)/2` have disjoint interiors, and each disk has area greater than `3μ/4` by the inscribed regular dodecagon. Counting in enlarged squares again gives a uniform bound.

Let `t = μ/32` and let `B` be either bound on occurrences per unit planar area for one block. The number of horizontal sites per occurrence has leading coefficient `1/(2·4^25)` in large horizontal cubes, uniformly over coset shifts by covering with bounded fundamental cells. The 27-dimensional count in a cube is bounded by the product of those horizontal counts and the normal occurrence counts. Combining the `2N` blocks and multiplying by `(sqrt(μ)/2)^27` gives a center density relative to `1/sqrt(2)` of at most `4B t^(27/2)`. The cube estimate is uniform over translations, so subdivision into large fixed-side cubes followed by the large-ball limit gives the same bound for densities measured in balls.

For `t ≤ 23/25`, the crude bound makes the relative density at most `(8/3)t^(25/2) < 1`. For `23/25 ≤ t ≤ 1` use `A0 = 4(8t−7)`. The concave function `8t−7−t^(27/2)` is nonnegative at the two interval endpoints and hence throughout the interval. Therefore `4t^(27/2)/A0 ≤ 1` also in this range. The endpoint comparisons are between positive quantities and are checked as integer inequalities.

Run `python constructions/vardy27/verify.py`. The stock computation and all 6552 triple checks use only the Python standard library. The geometric upper bound applies to the complete horizontal parity cosets and the specified stocks.
