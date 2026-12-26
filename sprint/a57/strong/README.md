# Three uniform corrections to the limiting packing exponent

For arbitrary equal-ball packings in **every integer dimension**
$n\ge1$, set $\gamma=\tfrac12\log(2\pi/e)$. Then
$$
 \boxed{\displaystyle
 \Delta_n<e^{-\gamma n}
 \min\left\{e^{2.8375 n^{1/3}},\;
 n^{-1/8} e^{2.86 n^{1/3}},\;
 n^{-1/3} e^{2.90 n^{1/3}}\right\}.}
$$
The three constants are upper bounds. Optimality is open.
All logarithms are natural. The second correction improves the
other two on an intermediate range because $\log(n)/n^{1/3}$
eventually decreases.

The [graph proof](proof.md) treats the range 65,537 through
99,999,999. It uses only three to five ambient rows. The last row
is summed exactly down to length zero, with power-of-Poisson trial
weights. In this range the center of the last row can be less than
one. The other transverse directions use polynomial profiles.
The calculation keeps the entropy curvature in every direction
and integrates the edge weights by polynomial moments. A compact
piecewise linear perturbation of the Airy profile at the cutoff
further reduces the finite loss.

## Replay

From the repository root, using python-flint and assertions enabled,

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 7 venv/bin/python -B sprint/a57/strong/replay.py
~~~

The [replay log](replay.log) shows upper endpoints rounded for display.
Each line gives the covered dimensions, number of tests, and three
largest values of the checked left sides with the lower endpoint of
the corresponding block. For $t=0,1/8,1/3$ respectively those
left sides are
$$
 B_t(n)=\frac{\log\Delta_n+\gamma n+t\log n}{n^{1/3}},
$$
with $\log\Delta_n$ replaced by its upper bound. The script compares
the unrounded Arb enclosures to the stated constants. On the middle
range $\log(n)/n^{1/3}$ decreases, so that part uses its value at
the left endpoint. [ranges.py](ranges.py) records the trial parameters.
The continuous transverse widths are the listed multiples of
$\sqrt{m a_i}$ and the polynomial powers are 7. A zero maximum index
in the list requests an automatic proposal for the final discrete
row. The span list in [replay.py](replay.py) specifies the trial and
a maximum step for each range. The script bisects inconclusive blocks.
Use `--middle` for just these checks, or `--ends` for the other ranges.

[audit.py](audit.py) provides optional formula checks. It compares 360
centered dimensions with the original Weyl products in exact arithmetic.
It also checks 12 longitudinal and 39 transverse overlap cases by direct
Gaussian integration at orders exact for the piecewise polynomials.

The numerical search files are optional and have no role in the
verification. [asym.py](asym.py) estimates the transverse scales.
[tune.py](tune.py) and [measure.py](measure.py) explore row lengths,
transverse widths and discrete profiles. [wall.py](wall.py) fits
a compact perturbation to reduce the leading boundary loss.
All floating-point proposals used in verification are converted to
decimal parameters or integer weights and checked from scratch,
including the support conditions.

## Through dimension 65,536

Use the minimum of 1 and the Blichfeldt bound
$(n+2)2^{-n/2}/2$. Indeed the sum of $(1-|x|^2/2)_+$ over
displacements from a point to the packing centers is at most 1.
For the $k$ displacements inside the support,
$k\sum |x_i|^2\ge\sum_{i<j}|x_i-x_j|^2\ge 2k(k-1)$.
Averaging and integrating the weight gives the bound.

For $90\le n<3000$ also use the verified integer trials in
[finite.py](../finite.py) and, when needed, the updated integer
proposals from [tiny.py](tiny.py). The [earlier small-range proof](../uniform.md)
applies to the same graph test starting at 90. The trial proposal
runs 16 approximate iterations toward the variational stationarity
condition. All proposed vectors use the same direct verifier based
on the [two-row dimensions and edges](../../a34/casimir.md),
integer square roots, and the [radial gain](../../a34/blocks.md)
from dimension 1000.

For $3000\le n\le65536$ the input is the established
[three-row and radial table](../../a35/results.csv). The present
script checks all 62,537 decimal upper bounds against the three
claims. It checks dimension coverage and uses the table as an input
theorem. The [upstream proof and replay](../../a35/README.md)
cover the generation and verification of those decimal bounds.

## From 100 million onward

For $10^8\le n\le2\cdot10^{12}$ use the [scaled mixed-profile
result](../uniform.md). [endpoints.py](endpoints.py) calls
`formula` on its four samples with six to nine ambient rows and
checks that the extra logarithmic coefficient vanishes. The output
gives
$$
 \log\Delta_n+\gamma n\le \epsilon n + c n^{1/3}+b
$$
on each indicated interval. For $y=n^{1/3}$ and target $C$
compare $\epsilon y^3+(c-C)y+b+3t\log y$ to zero at the
two endpoints. This function is convex because the script checks
$6\epsilon n\ge1\ge3t$ throughout by using the lower endpoint.

For even $n\ge2\cdot10^{12}$ the [finite product-packet theorem](../../a55/product.md)
already gives $\log\Delta_n<-\gamma n$ even with its classical
cap choice. For odd $n$ stack periodic packings in parallel layers
at distance 2, obtaining
$$
 \Delta_n\le 2\frac{V_n}{V_{n+1}}\Delta_{n+1}
 \le 2\sqrt{(n/2+1)/\pi}\,\Delta_{n+1}
$$
for unit-ball volumes $V_n$. The second inequality follows by
Cauchy–Schwarz on the gamma integral. Periodic approximation follows
by partitioning large high-density balls into cubes of a fixed large
side, selecting a cube of at least the mean center count up to a
vanishing boundary error, and repeating it with a gap of 2. Let
the cube side tend to infinity. Thus the log loss at odd dimensions
is below $\log n$, and $\log n<n^{1/3}$ on this range. These bounds
imply all three corrections on the infinite tail.
