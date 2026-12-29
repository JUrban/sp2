# Additional projection directions

[Plan](plan.md) · [General verification notes](../record/verification.md) · [Existing 7026 certificate](../record/README.md)

## Rule

For distinct $x,y$ in a spherical code with maximum inner product $1/2$ let $t=x\cdot y$. For any real $a,b$ put $L=(a^2+b^2)/2+abt$. Then the charges for the other points satisfy
$$
 \sum_{z\ne x,y}\Big(\big((a x+b y)\cdot z\big)_+^2-L\Big)_+\le L.
$$

Indeed $v=ax+by$ has squared norm $2L$. For $k>0$ positive contributors put $s_i=v\cdot z_i>0$ and $H=\sum s_i^2$. Then
$$
 H^2 \le 2L \left|\sum_i s_i z_i\right|^2
 \le L\left(H+\left(\sum_i s_i\right)^2\right)\le L(k+1)H.
$$
This gives $H-kL\le L$. Both signs and singular pairs are allowed. Average with the order $b,a$. This is a choice of direction in the elementary argument used in [Kravatskiy's inequalities](https://github.com/alexlegeartis/KissingNumbers/blob/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds/BISECTORS.md). The [sharper rank allowance](../record/rank.md) is used only for the earlier positive sum directions with nonpositive $t$.

Each new row in the optional JSON list `tilt` is $[d,i,P,Q,p]$. Use the hat $(1-|dt-i|)_+$, coefficients $a=P/64$, $b=Q/64$, and price $p/2^{42}$ multiplying the allowance minus $N-2$ times the averaged charge. Include all three cyclic placements. The price already incorporates the factor from averaging over the choices of the base pair. The two independent verifier inputs add the row count and the list after the zero number of projected subproblems.

## Checking the additional arithmetic

[First implementation](../record/tilt.hpp) and [input adapter](../record/tilt.py) · [Second implementation](../record/cover.cpp) in mode 2 · [Second reader](../record/independent.py)

For each order the argument $s=P u+Q v$ is monotone in each variable after reversing the negative coordinates. Put $H=4096L$, an affine function. A global lower bound on $(s_+^2-H)_+$ is either zero or $2s_0s-s_0^2-H$, for any $s_0\ge0$. Thus the price term has an upper bound of bidegree $(2,1)$ in $t,s$ on each linear piece of the hat. The second power of 64 from $H$ and the average over the two orders give the factor $1/8192$. Split the slope in $s$ according to the two absolute widths $|P|\Delta u$ and $|Q|\Delta v$, reversing as needed. All other details are the same as for the original prices, including the requirement of a single mixture coefficient across a box when trying two choices of lower bound.

In real units $|s|$ and the tangent point are at most 192, $0\le H\le18432$, and the tangent has magnitude below $2^{17}$. For $N\le10000$ the magnitude of the signed allowance after subtracting the multiplied tangent is below $2^{31}$ before division by 8192. For the first implementation one rounds after dividing the numerator in units $2^{64}$ by $8192\cdot2^{32}$. Thus the rounded value is at most $2^{50}$ in absolute value and the product with the weighted hat numerator is at most $2^{122}$. In the second implementation with 29 coordinate bits the shift is 37, giving at most $2^{52}$ before the product, hence at most $2^{121}$ afterwards. Slopes times a width use the smaller values after division by the remaining scale factor. They fit in signed 128-bit arithmetic as well.

The [regression test](test.cpp) tries 25000 boxes on all three supported meshes, at degrees 5, 7, 36 and 52. It compares each set of upper bounds against direct evaluation at the eight corners and four more positions on the grid of degree indices. It tests both hinge choices. [Output](test.log). Only exhaustive certificate replays can prove the bound.

~~~sh
g++ -std=c++20 -O2 -Wall -Wextra -fopenmp -fsanitize=undefined -fno-sanitize-recover=all test.cpp -lgmpxx -lgmp -o /tmp/angular-tilt
/tmp/angular-tilt
~~~
## Equivalent input as a regression check

Take the 7026 certificate. Use price indices starting at zero. Move nonzero prices from indices 2 through 6 to directions $(64,64)$ on mesh 16 at the original knots. The original positive allowance there is $1+t$ throughout those hats. Move indices 15 through 38 to directions $(-64,-64)$, and indices 39 through 46 to directions $(-64,64)$ with twice the price since the original difference terms added the two signs. This gives 37 additional entries in the test. The numerical search is not used. Both readers agreed on the exact integer reconstruction and both continuum checks passed for this rearrangement.

[Input comparison](split.read) · [Full-degree test](split.log) · [Separate replay](split.cover)
