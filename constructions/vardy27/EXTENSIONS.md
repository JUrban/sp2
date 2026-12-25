# Sharp puncture-family bounds in dimensions 26–28

The constant-weight argument also covers `k` punctured coordinates and `m` normal dimensions for `1 ≤ m ≤ k ≤ 3`. Use the same two binary stocks, arbitrary normal sites over each word, and either or both whole horizontal parity cosets at each site. In dimension `n = 28−k+m` the exact maximum center density in this family is `2^((m−k)/2)`. The three-normal-dimension upper bound uses the unrestricted 4D packing bound `π²/16` as an input. All other cases have elementary distance and volume proofs. [4D input reported in the supplied Cohn snapshot](https://github.com/alexlegeartis/SpherePackings/tree/main/research/cohn_listing_20261225)

| Punctures `k` | Normal dimension `m` | Dimension `n` | Family optimum |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 28 | 1 |
| 2 | 1 | 27 | `1/sqrt(2)` |
| 2 | 2 | 28 | 1 |
| 3 | 1 | 26 | `1/2` |
| 3 | 2 | 27 | `1/sqrt(2)` |
| 3 | 3 | 28 | 1 |

The 26-dimensional family maximum lies below Kummer’s published lower bound of `0.5784819611289313…`. The 27- and 28-dimensional family maxima agree with the corresponding published unrestricted lower bounds. [Kummer’s 26-dimensional construction](https://doi.org/10.5281/zenodo.25582916) · [Published density comparisons](https://dspace.mit.edu/handle/1721.1/153311)

## The stretched families

Extend the `k` chosen coordinates to a triple and take one of the checked three-dimensional constant-weight subspaces. Pulling back the words whose bits vanish on the added coordinates gives a `k`-dimensional constant-weight subspace projecting bijectively to the chosen `k` bits. Thus both stocks partition into `2^(14−k)` blocks with `2^k` words each. For two distinct word labels differing in `r` bits, the horizontal squared distance between their cosets is exactly `4(8−r)` just as in the three-puncture case. For identical words the horizontal squared distance is zero or 16 depending on the high-digit parity choices.

For `t = μ/32`, a uniform upper bound `B` on normal occurrences per unit volume of one block gives a center density relative to `2^((m−k)/2)` of at most `2^m B t^(n/2)`. This follows from the count over the two stocks, the horizontal covolume `2·4^(28−k)`, and the sphere radius `sqrt(μ)/2`. Uniform normal bounds over large translated cubes suffice by the same enlarged-cube argument. Within each of the `2^(k+1)` word-parity classes the normal sites have squared minimum `μ`. Disjoint radius-`sqrt(μ)/2` balls give crude bounds on `B`. Their volumes are `sqrt(μ)` in one dimension, greater than `3μ/4` in two, and greater than `μ^(3/2)/2` in three.

## Upper bounds for one and two normal dimensions

For `m=1` and `t ≤ 4/5`, the crude bound gives relative density at most `4sqrt(2) t^(25/2) < 1`. For `4/5 ≤ t ≤ 22/25`, all occurrences of each individual word have squared separation at least `μ−16`. The relative density is at most `4t^13/sqrt(2t−1)`, which increases on this interval and stays below one at `22/25`. For `22/25 ≤ t ≤ 1` every occurrence in a block has normal separation at least `sqrt(μ−28)`, giving `B ≤ 1/sqrt(μ−28)`. The concave function `8t−7−t^26` is nonnegative at the two endpoints, proving the upper bound also in this range.

For `m=2` and `t ≤ 23/25`, the disk bound gives relative density at most `(8/3)t^(25/2)`. Above that cutoff colour each block by the parity of the puncture label. The squared thresholds are `μ−28` and `2(μ−28)` as before, giving `B ≤ 1/(μ−28)` by the two-colour area argument. Since `n ≥ 27`, the endpoint and concavity proof for `8t−7−t^(27/2)` applies unchanged.

## Upper bound for three normal dimensions

Here `n=28`. For `t ≤ 23/25` the ball bound gives relative density at most `sqrt(2)t^(25/2) < 1`. For `23/25 ≤ t ≤ 1`, the colour thresholds in one block are squared separation `μ−28` for unlike colours and `μ−24` for like colours. Lift the two colours into four dimensions at heights `4Z` and `4Z+2`. The lifted squared separation is at least `μ−24`. Apply the 4D center-density bound `1/8` to obtain `B ≤ 8/(μ−24)^2`. This estimate holds uniformly for the count in translated large normal cubes by extracting the cube’s sites and periodically repeating them behind gaps of width `sqrt(μ−24)` before lifting. The relative density is at most `t^14/(4t−3)^2`, which is at most one by concavity of `4t−3−t^7` and its values at the endpoints.

## Matching grids

For `x ∈ Z^m`, put a stock `b` site at `2x+b 1`. The puncture label is the ordered list of the `m` index parities followed by `k−m` zero bits. Use the parity `b + sum_j floor((x_j+b)/2)` for stock one, and add the unpunctured weight in stock zero. The same grid argument as in the two-dimensional normal case shows squared separation 32. In particular every cross-stock pair with non-nearest normal sites has squared normal distance at least `m+8`, and horizontal squared distance at least `28−k`. A nearest pair gets the extra eight in its horizontal squared distance by the parity identity, instead. Both cases give total squared distance at least `n+8`.

Each bank has `4^m` sites in the normal period cube of side eight, and each site has `2^(14−k)` words since the puncture projection is surjective. Thus the center density is

```text
[2 · 4^m · 2^(14−k)] · (sqrt(8))^n / [(2 · 4^(28−k)) · 8^m] = 2^((m−k)/2).
```

Run `python constructions/vardy27/verify_extensions.py` to replay the constant-weight coverage and the rational endpoint and parity checks. The upper bounds concern these specified code stocks with whole horizontal parity cosets and arbitrary normal arrangements.
