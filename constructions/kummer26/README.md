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

## Strict local optimality in every fixed finite supercell

The strict local volume minimum also holds separately in every fixed finite-index sublattice of the displayed period lattice `P`. Such a supercell can have arbitrary index and need not align with the horizontal plane. The proof uses the base-cell stress and checks finitely many horizontal characters and two ranks. Run `python constructions/kummer26/verify_supercells.py` to replay the checks.

Let `H` be the horizontal period lattice, and let `U,V` be the two oblique periods, so `P = H ⊕ ZU ⊕ ZV`. For a sublattice `P'` of finite index, use one displacement `u_i(z)` for each site `i` and each `z` in `P/P'`, together with a common symmetric metric perturbation. Averaging the contact inequalities over `z` gives precisely the first-order inequalities in the base cell with averaged site displacements. The logarithmic volume derivative is unchanged by passing to `P'`. If it is nonpositive, the base-cell certificate forces the averaged deformation to be an infinitesimal isometry. The symmetric metric change is then zero, and the averaged site displacements agree. Every individual contact derivative is nonnegative with zero average, hence vanishes. This includes the horizontal contacts in all sites and repetitions.

For a nontrivial character `χ` of `P/P'`, let `w_i` be the site’s displacement coefficient. A contact with separation `s` and translation `t` now gives

```text
〈s, χ(t) w_j − w_i〉 = 0.
```

The common mean displacement is the trivial character and is removed by a translation. The following cases eliminate every nontrivial coefficient.

### Characters nontrivial on the horizontal lattice

Let `M = 4D24`, the sublattice of `4Z^24` for which the sum of the divided coordinates is even. For every nonzero real vector `x` in the horizontal plane, the contact periods `p` with `p·x ≠ 0` generate `H`. First, the nonorthogonal roots from `4(±e_i ± e_j)` already generate `M`. Given an orthogonal root `r`, choose a root `s` sharing exactly one of its axes, with the same sign on that axis, and with `s·x ≠ 0`. If both components of `x` on the axes of `r` vanish, take the second axis from a nonzero component of `x`. Otherwise either sign on any axis outside `r` can be tried. Then `r−s` is also a nonorthogonal root, and `r` is in their integer span.

In each odd residue class modulo four, let `q` be the representative with coordinates `±1`. Its coordinate sum is divisible by eight because every weight in the binary code is divisible by four. All 24 vectors `q−4q_k e_k` lie in `H` and have squared length 32. If all of them were orthogonal to `x`, then `q·x = 4q_k x_k` for every `k`. Summing the equations gives `q·x = 0` and hence `x = 0`. Thus the contact generators include a member of every odd residue class modulo `M`. These classes generate `H/M`, since every even class is a difference of two odd classes. The generation claim follows. For a character nontrivial on `H`, any nonzero real or imaginary part of `w_i`’s horizontal component would force `χ(p) = 1` for the generators in this claim. Consequently every `w_i` has only two vertical coordinates.

The self contacts with oblique coefficient pair `(1,0)` have horizontal period displacements `±4e_k−4e_1` and vertical separation `(4,0)`. The horizontal differences between these displacements generate `M`. If `χ` is nontrivial on `M`, some self contact has phase different from one, forcing the penultimate coordinate of every `w_i` to vanish. Group the cross contacts by `(i,j,a,b)`, where `a,b` are the oblique period coefficients. Each group uses a fixed vertical contact direction and a list of horizontal periods. The checker verifies that the differences of horizontal periods within these groups collectively generate `H`, and that the graph of groups with nonzero final coordinate is connected. Some group must therefore contain two different phases. Subtracting its two equations forces the remaining coordinates at its two sites to vanish, and connectivity propagates zero.

If `χ` is trivial on `M` and nontrivial on `H`, its restriction to `H` is one of 2047 nontrivial characters of `H/M`. The even classes correspond to the 1024 binary codewords. The all-ones class is the square of the odd generator. A binary linear functional on the code specifies the signs on the even classes, and the odd generator can be assigned either fourth root with the required square. The checker enumerates those restrictions and certifies that at every site there are two groups with independent vertical directions and with two different horizontal phases within each group. Each such group gives a vanishing scalar projection at both incident sites, so both vertical coordinates vanish.

### Characters trivial on the horizontal lattice

If `χ(U) ≠ 1`, the self contacts with coefficients `(1,0)` have identical phase `χ(U)` and span the first 25 coordinates. Thus every `w_i` has only a final component. Sites 0 and 4 have contacts with oblique coefficient pairs `(0,0)` and `(1,0)` and nonzero final components. Their equations force the last components of `w_0,w_4` to vanish. The same connected graph propagates zero.

In the remaining case `χ(U) = 1` and `χ(V) ≠ 1`. All groups with `b=0` have phase one. Their equations have rank 182 on the seven site displacements after fixing site 0, so they force all eight `w_i` to agree. The check then uses 26 independent separation vectors from contacts with `b=-1`. Their equations force the common displacement to be zero since `χ(V)^(-1) ≠ 1`. Both rank claims use selected square minors and exact integer inverse-residual bounds as in the stress checker.

All displacement coefficients therefore vanish modulo the common translation. The same compactness argument as for the base cell gives local strictness for each finite supercell. The size of the neighborhood can depend on the supercell.

## Reproduce the rational packing

Run `python constructions/kummer26/verify_rational.py` with NumPy installed. The check uses integer arithmetic on a grid with denominator `10^8` and certifies squared separation `319999998667869612/10000000000000000`, with period covolume `2969819342285307904/390625`. The exact center density comparison squares both positive quantities and tests the resulting rationals.
