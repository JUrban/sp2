# The 26-dimensional Kummer packing

Mario Kummer gives eight translates of a common period lattice with center density about `0.5784819611289313`. The accompanying rational construction uses the same horizontal period lattice and rounds the two remaining period vectors and eight translates in Euclidean coordinates. Its certified center density is `0.578481930185128929…`, which exceeds the laminated lattice’s `1/sqrt(3)` by about `0.196%`. The rounded construction falls slightly below Kummer’s published density. [Kummer’s preprint and construction](https://doi.org/10.5281/zenodo.25582916) · [Cohn’s comparison table](https://cohn.mit.edu/sphere-packing/#data)

## Finite distance calculation

Let `C` be the binary linear code obtained from the even columns of the published 24-dimensional horizontal period basis by dividing by two and reducing modulo two, together with the all-ones word. The code has 1024 words and minimum nonzero weight eight. The horizontal lattice consists of integer vectors `x` of common parity `m` satisfying these two conditions.

1. The vector `(x - m)/2` reduced modulo two belongs to `C`.
2. The sum of the coordinates of `x` is `4*m` modulo eight.

These conditions define a subgroup because the code contains the all-ones word. The conditions hold for all 24 basis columns and give a subgroup of index `4^24/1024 = 2^38` in `Z^24`. The published horizontal basis has determinant `2^38`, so the conditions describe the full lattice. A nonzero even vector in a nonzero word has at least eight coordinates of magnitude at least two. In the zero word, a single coordinate of magnitude four cannot satisfy the sum condition. An odd vector whose coordinates all have magnitude one has sum divisible by eight because every codeword weight is divisible by four. Thus every nonzero horizontal period has squared length at least 32. The horizontal vector `4e1 + 4e2` attains 32.

For a fixed difference of translates and fixed coefficients of the two oblique periods, the last two coordinates are fixed. To minimize the squared length over horizontal periods, take each of the 2048 allowed residues modulo four in turn. First choose the best multiple of four separately on each axis. If those choices give the wrong sum modulo eight, an odd number of axes must change their multiple of four by an odd amount. The cheapest correction changes only the axis with the smallest cost, by a single multiple of four. This computes the exact horizontal minimum even when closest choices tie. The last two coordinates bound the coefficients of the oblique periods for all lengths at most `sqrt(32)`.

## Reproduce the rational packing

Run `python constructions/kummer26/verify_rational.py` with NumPy installed. The check uses integer arithmetic on a grid with denominator `10^8` and certifies squared separation `319999998667869612/10000000000000000`, with period covolume `2969819342285307904/390625`. The exact center density comparison squares both positive quantities and tests the resulting rationals. The density of the packing by volume is approximately `0.0002697477471311`.
