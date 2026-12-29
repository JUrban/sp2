# Common neighbors seen from both diagonals

29 December 2026. A screening experiment for [the unrestricted bound](../../flat/README.md). Work at separation one. The idea is to sum over both diagonals of all ordered quadrilaterals with four contact sides. This symmetric constraint can also be applied to projected common neighbors in a spherical code.

## Exact observation

For an ordered pair with squared distance $t$, write $M$ for the number of its common contacts. Those contacts lie on a sphere of squared radius $1-t/4$ in fifteen dimensions. Take any $F_t$ with nonnegative Gegenbauer coefficients for dimension fifteen, with constant coefficient $c_t$. Suppose
$$
 F_t(1-2s/(4-t))+F_s(1-2t/(4-s))\le0
 \qquad(t,s\ge1,\ t+s\le4).
$$
For any finite packing and any numbers $p_t$, sum over ordered distinct pairs with $t\le3$. Then
$$
 \sum \left\{c_t p_t^2+(F_t(1)-2c_t p_t)M\right\}\ge0 .
$$
Indeed, the sum of $F_t$ on the ordered pairs of common contacts, including repetitions, is at least $c_t M^2\ge c_t(2 p_t M-p_t^2)$. The diagonal costs $F_t(1)M$. For two distinct common contacts at squared distance $s$, the argument is $1-2s/(4-t)$. The term is canceled or exceeded in magnitude by the combined sign condition when summing over the other diagonal. This uses all four contact edges.

## Decision from the numerical test

The input to the [older proof](../../flat/fit.npz) is a fit on a finite sample. In an exploratory projection of the fitted dual multipliers, a pair at contact had roughly 534 common contacts. Optimizing opposite-diagonal constraints indicated a limit near 499, assuming the four lengths exactly one. Using extreme angles throughout a width of .0045 in squared distance erased that gap.

For a second, optimistic test, **ignore** the angle perturbation and sample the diagonal-pair sign conditions. Use weights $(1-128(r-1))_+(1-(r-1)/.61)$ on each of the two legs of a triangle of squared lengths $r,s$ to the opposite edge. Interpolate the coefficients of the single and triangle terms on a grid, and reoptimize *all* the variables of the older fit, with new costs of degree through six on the transverse sphere. Retain the old overlap correction as a variable. Use the same triangle and radial samples.

| Constant coefficient allowed | Mesh | Sampled objective |
|---|---:|---:|
| Original fit | | .02242843157 |
| At contact only | 1/32 | .02242070402 |
| Below 1.61 | 1/24 | .02241807037 |

The meshes include extra knots near 1.61. The second version needed more solver iterations and a looser absolute tolerance. The original overlap multiplier becomes negligible. Even in this favorable test the change is less than .05 percent. This is a reason to put the **particular** extension on hold. The models are neither rigorous bounds nor universal limitations on four-point methods.

[Added prices](joint.py) · [Patch](test.patch) · [Driver](exp.py) · [Reproduction](repeat.sh) · [Results](panel.log) · [First fit](basic.npz) · [Second fit](long24.npz). Run `bash repeat.sh` here with the numerical search dependencies of the unrestricted fit. No new density certificate is claimed.
