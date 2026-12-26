# A second rational implementation

Run `venv/bin/python -B sprint/a05/audit.py` from the project root. [The result](audit_final.log) checks the [reciprocal bound](README.md) using only integer and rational operations. This is a second implementation by the same author. It shares the geometric proof and the external cropped-volume input. It imports no project code.

For the [four-radius minorant](four.md), let $x_i=p_i z_i$. In the product of inverse roots, first expand in $x_3$, then in $x_2$, then in $x_1$. The coefficient of $x_1^i x_2^j x_3^k$ is
$$
 \frac{\binom{2k}k}{4^k}\binom{k+j}j
 \frac{\prod_{l=0}^{i-1}(2(k+j+l)+3)}{2^i i!}.
$$
For $n=i+j+k$, multiplication by $1-Z_4$ and integration gives the further factor
$$
 p_1^i p_2^j p_3^k\,i!j!k!
 \frac{5+n-(i+1)p_1-(j+1)p_2-(k+1)p_3-p_4}{(5+n)!}
$$
by simplex moments. The code sums all 560 terms of degrees zero through thirteen with a common denominator. It applies the interpolation factors of the proof and checks convexity directly through $J=1.98$. A separate comparison found every resulting sample equal to the corresponding one from [four.py](four.py). Only the range through $J$ is needed here.

The checker builds the integration mesh by enumerating the full three-dimensional cube grid, sorting each triple of bin indices, and grouping identical sorted triples. It uses grid sizes 15 for the first short-vertex test and 11 for the remaining tests, and rounds each of the four squared radii down to spacing $10^{-8}$ before integration. This preserves the lower bound, even if a comparison radius is rounded just below its regular minimum. The kernel formula still applies because the argument is a nonnegative affine combination of these four entries. The checker uses rational lower and upper square roots separated by $10^{-9}$.

For $t\ge0$, compute $\arctan\sqrt t$ by writing it as
$$
 \pi/4+\arctan((\sqrt t-1)/(\sqrt t+1)).
$$
The second argument has absolute value at most one. Truncate the alternating arctangent series after seven or eight terms, choosing the sign needed. For the bounds on $\pi$ use Machin's identity $\pi/4=4\arctan(1/5)-\arctan(1/239)$, verified by the tangent addition formula and the angle range. The checker squares the remaining area comparisons after checking signs.

For short intervals use a split at two-thirds. For long incidences subdivide all three variables $q,b,c$ in a single recursion, discarding impossible parts by the adjacent-radius relations. As in the main proof one may refine all radial intervals to a common partition so that each vertex has one valid conditional redistribution. All numerical comparisons must pass before the strict density endpoint is printed.

For the reciprocal weights the checker directly bounds the omission probability below by the maximum of $1-y/2$ and $t/(1+t)$ with $t=\sqrt{\max(0,1-r/x)}$ for an upper bound $r$ on the facet radius squared. It rounds the radical down. The multiplier on the first short intervals is the secant slope between the exterior estimates at the endpoints of the allowed facet squared radii, viewed as functions of the upper bound for the reciprocal weight. The checker verifies the final inequalities directly using this nonnegative multiplier.

For the comparison using the third reciprocal weight the checker can try $B_2$ whenever $b$ is bounded below by more than $1.81$ and the entire interval for $s$ lies below that for $b$. It verifies $h(b)=0$ directly before trying this comparison. It splits the $s$ interval at one third of the width.

For the final conversion put $m=(d/u)(1-F_0)-(1-p)$ with the constants in [§5](README.md). The checker verifies $m>0$ and $m^2>\tau^2(d(u-d)/u^2)^2$ by bounding each occurrence of $\pi$ above or below as appropriate, using the same Machin calculation. This avoids rounding $\tau$ separately.

Running with the additional flag `--weighted` instead checks the [earlier weighted bound](weighted.md) with short grid size 14, yielding [its separate log](audit.log). The flag `--reciprocal` checks the [intermediate reciprocal bound](reciprocal.md) with multiplier 1.02 times the deficit ratio in its §2, giving [its own replay](audit_reciprocal.log).
