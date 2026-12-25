# A sharp 28-dimensional bound for two affine binary stocks

Use the horizontal period `4D28` in all 28 dimensions. A word `u` in stock `b ∈ {0,1}` may supply one or both parity cosets `b 1−2u+4η+4D28`, where the possible parity choices are the sum of the coordinates of `η` modulo two. The two word sets may be any affine binary codes. They may also be arbitrary subsets of affine spaces of dimension at most 15. In either version the exact maximum center density in this model is `1`, attained by the two original dual stocks. This extends the family calculation to variable stocks while leaving the unrestricted 28-dimensional question open. [Vardy, density doubling](https://doi.org/10.1090/S0002-9947-99-02169-8) · [Published density comparison](https://dspace.mit.edu/handle/1721.1/153311)

## Lower radii

The horizontal period has squared minimum 32 and volume `2·4^28`. If the squared packing separation is `μ`, two distinct words in one stock must have Hamming distance at least `d = ceil(μ/4)`, since their horizontal squared distance is four times Hamming distance. Both parity cosets of the same word have squared distance 16, so at most one can be present if `μ > 16`.

For `d ≤ 7`, the binary Hamming bound gives at most `2^28 / V(d)` distinct words per stock, where `V(d) = sum_(j=0)^floor((d−1)/2) binomial(28,j)`. With both stocks, the upper center density is

```text
[2 · copies · 2^28 / V(d)] · (sqrt(4d)/2)^28 / [2 · 4^28]
    = copies · d^14 / [2^28 · V(d)],
```

where `copies` is two for `d ≤ 4` and one otherwise. All seven exact fractions are below one. This part applies to arbitrary binary stocks.

## Higher radii

For `μ > 28`, each word set has minimum Hamming distance at least eight. The checker uses a short binary linear-programming certificate for a uniform cardinality bound below `2^15`. Any such word set can be made even by toggling the last bit of each odd word. Puncturing that bit is injective on the original code. Distances of originally odd pairs decrease by at most one from at least nine, and even pair distances stay unchanged. Thus it suffices to bound the cardinality of an even code.

Write `K_j(i)` for the binary Krawtchouk polynomial at length 28. For any code `S`, the sum of `K_j(d_H(x,y))` over ordered pairs in `S` is a sum of squares. Indeed `K_j(d_H(x,y))` is the sum of the products of the characters of `x` and `y` supported on `j` coordinates. The checked polynomial is `F(i) = 1 + Σ_(j>0) c_j K_j(i)`, with positive rational `c_j`, `F(0) = 5636096/175`, and `F(i) ≤ 0` at every even `i ≥ 8`. The pair sum lies between `|S|²` and `|S|F(0)`, giving the required upper cardinality bound.

An affine stock has power-of-two size and therefore contains at most `2^14` words. For an arbitrary subset of a 15-dimensional affine space, its direction space contains a nonzero vector of weight at most seven because its 32768 words cannot have minimum distance eight. This vector pairs the entire affine space into pairs at distance at most seven, so at most one word of each pair can be used. The same cardinality cap `2^14` therefore applies. Spaces of lower dimension give the cap immediately. At most `2^15` sites remain in the period cell, and at radius `sqrt(32)/2` their center density is one.

The upper proof uses only distances inside each stock, so it also allows an arbitrary common displacement of either stock as a whole. With the specified relative displacement `1`, there is a further restriction on arbitrary nonlinear stocks. At `μ > 28`, a cross-stock pair with words `u,v` must have high-digit parities adding to `1+wt(u)+u·v` modulo two. Adding this equation for the four corners formed by two words from each stock shows that their affine direction spans are orthogonal. Their dimensions therefore sum to at most 28. Any packing beating density one must have one direction span of dimension at least 16 by the preceding argument. The global code bound gives at most 32206 words per stock, so a direction space of dimension nine or less in either stock also rules out an improvement. The remaining sorted pairs of possible affine dimensions are `(16,10)`, `(16,11)`, `(16,12)`, `(17,10)`, `(17,11)` and `(18,10)`. In particular, the relative displacement `1` model with arbitrary nonlinear stocks has center density at most `(32206+4096)/32768`.

Run `python constructions/vardy27/verify_full_banks.py` for the polynomial, integer counts and attaining construction. The matching construction uses the unpunctured stocks `C,D`. The high-digit parity in stock zero is the word’s Hamming weight modulo two, and in stock one it is one. Binary orthogonality then forces at least one across-stock coordinate to have magnitude at least three, giving squared separation at least 36 across stocks and 32 within each stock.
