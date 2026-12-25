# The 26-dimensional Kummer packing

Mario Kummer gives eight translates of a common period lattice with center density about `0.5784819611289313`. The verifier below confirms the original construction’s minimum squared distance of 32 and its reported density. An accompanying rational construction uses the same horizontal period lattice and rounds the two remaining period vectors and eight translates in Euclidean coordinates. Its certified center density is `0.578481930185128929…`, which exceeds the laminated lattice’s `1/sqrt(3)` by about `0.196%`. The rounded construction falls slightly below Kummer’s published density. [Kummer’s preprint and construction](https://doi.org/10.5281/zenodo.25582916) · [Cohn’s comparison table](https://cohn.mit.edu/sphere-packing/#data)

## Finite distance calculation

Let `C` be the binary linear code obtained from the even columns of the published 24-dimensional horizontal period basis by dividing by two and reducing modulo two, together with the all-ones word. The code has 1024 words and minimum nonzero weight eight. The horizontal lattice consists of integer vectors `x` of common parity `m` satisfying these two conditions.

1. The vector `(x - m)/2` reduced modulo two belongs to `C`.
2. The sum of the coordinates of `x` is `4*m` modulo eight.

These conditions define a subgroup because the code contains the all-ones word. The conditions hold for all 24 basis columns and give a subgroup of index `4^24/1024 = 2^38` in `Z^24`. The published horizontal basis has determinant `2^38`, so the conditions describe the full lattice. A nonzero even vector in a nonzero word has at least eight coordinates of magnitude at least two. In the zero word, a single coordinate of magnitude four cannot satisfy the sum condition. An odd vector whose coordinates all have magnitude one has sum divisible by eight because every codeword weight is divisible by four. Thus every nonzero horizontal period has squared length at least 32. The horizontal vector `4e1 + 4e2` attains 32.

For a fixed difference of translates and fixed coefficients of the two oblique periods, the last two coordinates are fixed. To minimize the squared length over horizontal periods, take each of the 2048 allowed residues modulo four in turn. First choose the best multiple of four separately on each axis. If those choices give the wrong sum modulo eight, an odd number of axes must change their multiple of four by an odd amount. The cheapest correction changes only the axis with the smallest cost, by a single multiple of four. This computes the exact horizontal minimum even when closest choices tie. The last two coordinates bound the coefficients of the oblique periods for all lengths at most `sqrt(32)`.

## Verify the original algebraic packing

Run `python constructions/kummer26/verify_algebraic.py` with NumPy and SymPy installed. The code counts and isolates the initial positive root of each defining polynomial using rational arithmetic. It obtains a linear subresultant in `c` between the two explicit contact equations `F(c,d) = G(c,d) = 0`. Its coefficient of `c` stays away from zero throughout the interval for `d`. Substitution and exact polynomial division verify that the resulting rational function of `d` solves both contact equations and the published polynomial for `c`. Its interval enclosure selects the initial positive root for `c`.

Write `a,b` for the coefficients of the two oblique periods. The latter period has final coordinate `2h > 6.5` and the motif’s span on that axis is below five, so a difference vector of length at most `sqrt(32)` must have `|b| ≤ 1`. The penultimate coordinate is `4(a-b)` plus a motif difference of magnitude below three, hence `|a-b| ≤ 2`. The first oblique period is already on the rational grid, and the interval check bounds the error of each of the other rounded coordinates by `1/10^8`. Any original difference vector of length at most `sqrt(32)` is therefore within `18/10^8` in norm of its rational counterpart.

The verifier enumerates every horizontal period whose rational difference vector lies in that enlarged ball. For each residue modulo four, it starts at the same coordinatewise nearest point and branches through all single-axis moves that fit the remaining squared-distance budget. It enforces the sum condition at the end of each branch. The zero oblique coefficients for equal translates are covered by the horizontal minimum calculation. Opposite orientations and copies of the same difference in another translate are counted once. Of the 2864 enumerated vectors, multiplying the excess squared length over 32 by `h^2` gives an identically zero polynomial for 304 vectors, `-F/2` for 2304, and `G` for 256. Consequently all of them have exact squared length 32. The eight distinct translates have period covolume `2^41*h`, giving center density `2/h` in the certified interval `(0.5784819611289313, 0.5784819611289314)`.

## Optimality in the published two-parameter family

On the rectangle `0.02 ≤ c ≤ 0.05`, `0 ≤ d ≤ 0.02`, Kummer’s parameter pair uniquely maximizes density among the members of the displayed family with squared minimum at least 32. The same candidate vectors defining `F` and `G` have squared distances at least 32 whenever this family gives such a packing, which implies `F ≤ 0` and `-G ≤ 0`. Its density at squared separation 32 increases with `T = 40c² + 8d²`.

For any second pair in the rectangle, integrate `∇F`, `∇(-G)` and `∇T` along the line segment from Kummer’s pair to get average gradients `u`, `v` and `w`. The checker bounds the two components of each gradient on the full rectangle and certifies that `det(u,v)`, `det(w,v)` and `det(u,w)` are positive for any vectors satisfying those component bounds. Thus `w = λu + μv` with `λ, μ > 0`. Taking the dot product with the parameter change gives `ΔT = λ ΔF + μ Δ(-G) ≤ 0`. Equality forces the parameter change to be orthogonal to the independent vectors `u` and `v`, hence the parameter pairs agree.

## Strict local optimality with the eight-translate period cell

Kummer’s packing is a strict local minimum of period volume among packings with this period-cell size and motif count, subject to squared separation at least 32 and modulo Euclidean isometry. The cell basis and all eight translates may move independently. This is a local result in the parameter space for the displayed period lattice and eight motif sites.

Rotate the span of the first 24 period vectors back to its original horizontal space. Polar decomposition on that space leaves a symmetric horizontal metric perturbation `G` with 300 independent entries. Keep the final coordinate in units of the original `h` and use the remaining rotation in the two-dimensional orthogonal space to fix the final coordinate of the first oblique period at zero. Fix one translate to remove translations. This leaves 533 independent parameters, including the 233 free coordinates of the two oblique periods and the remaining seven translates. In this gauge the logarithmic volume derivative is

```text
tr(G)/2 + u_25/4 + v_26/2
```

Here `u_25` is the penultimate coordinate variation of the first oblique period and `v_26` is the final coordinate variation of the second, measured in units of the original `h`. For a contact separation `s`, write `δs` for the difference of the two motif displacements plus the corresponding integer combination of oblique period displacements. The contact derivative is `s_horᵀ G s_hor + 2〈s,δs〉`, with the last-axis metric coefficient `h²` in the normalized coordinates.

Run `python constructions/kummer26/verify_jamming.py` with NumPy and SymPy installed. The checker verifies that the logarithmic volume derivative is a strictly positive linear combination of the 2864 algebraic contacts and the 552 horizontal contacts `4e_i ± 4e_j` with `i < j`. It also verifies that 533 selected contact derivatives span all parameter directions. The integer weights in `stress_data.json` give an approximate stress, obtained by maximizing the minimum weight in a numerical linear program. Pivoted QR selected the anchor indices. The verification encloses each exact contact derivative by its integer-grid approximation, checks a rational bound on an approximate inverse residual for the anchors, and uses that bound to certify that an exact correction of the weights exists and preserves positivity. The exact conclusion uses rational and integer inequalities, including the check on the approximate inverse constructed with NumPy.

Every nonzero first-order displacement satisfying the contact inequalities must therefore increase the logarithmic volume. For actual local strictness, suppose a sequence of distinct feasible cells with no greater volume converges to the given cell. Put each in the gauge above, divide the perturbations by their parameter norms, and pass to a limit on the unit sphere. The exact inequalities then yield a nonzero feasible first-order displacement whose logarithmic volume derivative is nonpositive, a contradiction.

## Reproduce the rational packing

Run `python constructions/kummer26/verify_rational.py` with NumPy installed. The check uses integer arithmetic on a grid with denominator `10^8` and certifies squared separation `319999998667869612/10000000000000000`, with period covolume `2969819342285307904/390625`. The exact center density comparison squares both positive quantities and tests the resulting rationals.
