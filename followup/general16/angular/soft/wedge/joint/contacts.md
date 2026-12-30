# At most 533 common contacts

[Polynomial data](z534.txt) · [Verification](verify-unit.sh) · [Mixed-radius estimates](split.md)

**Claim.** There are at most 533 unit vectors in $\mathbb R^{15}$ with all distinct inner products at most $1/3$. Consequently in any 16-dimensional unit ball packing, any pair of distinct centers has at most 533 common contacts. Indeed these contacts are at squared radius $4-d^2/4\le3$ about the midpoint, in the perpendicular bisector, for center distance $d\ge2$. Two or more contacts imply a positive radius and the inner-product restriction after normalization.

## Projection inequalities

Suppose there were $N=534$ such vectors, passing to a subset if necessary. Write $c=1/3$. Fix two distinct vectors $a,b$, with $x=a\cdot b$. For a third vector $r$ write $y=a\cdot r$ and $z=b\cdot r$. Use
$$
 L=\tfrac32(1+x),\quad H=\tfrac32(1-x),\quad S=\tfrac32(y+z),\quad V=\tfrac32(y-z).
$$
For each of three types we have $\sum_{r\ne a,b} J\le K$ with the following table.

| Type | $J$ | $K$ |
|---|---|---|
| 0 | $(S_+^2-L)_+$ | $2L$ |
| 1 | $((-S)_+^2-L)_+$ | $2L$ |
| 2 | $(V^2-H)_+$ | $4H$ |

Indeed for any vector $u$, sum over the $m$ vectors $r$ with $h_r=u\cdot r>\sqrt{c}|u|$. By Cauchy and the product bound,
$$
 \left(\sum h_r^2\right)^2\le |u|^2\left|\sum h_r r\right|^2
 \le |u|^2(1-c+mc)\sum h_r^2 .
$$
Thus the sum of the excesses $h_r^2-c|u|^2$ is at most $(1-c)|u|^2$, including the empty case. Use $u=\pm 3(a+b)/2$ for the first two rules. Add the rules for the two signs of $3(a-b)/2$ for the last.

## Polynomial test

Use $A(x;y,z)$ and $D(x)$ as in the [mixed proof](split.md), now with dimension 15, $d=11$ and $U_k(t)$ the Chebyshev polynomials of degrees zero through $d-k$ evaluated at $(3t+1)/2$. Put $B(x)=\sum_{j=1}^{13}b_j P_j^{(15)}(x)$ with $b_j\ge0$. Use nonnegative functions $p_\nu(x)$, each attached to a type from the table. The test is
$$
 \sum_{\rm cyc}\left[
 \frac{N-2}{N-1}A(x;y,z)+\frac{D(x)}{N-1}
 + B(x)+\frac{B(1)}{N-1}
 +\sum_\nu p_\nu(x)(K_\nu-(N-2)J_\nu)\right]<0
$$
for $x,y,z\in[-1,c]$ with $G=1+2xyz-x^2-y^2-z^2\ge0$.

Sum over ordered triples of distinct vectors. Each cyclic summand gives the same total. In the first two terms $D(x)$ is repeated $N-2$ times per ordered pair. This restores the diagonal so the sum is nonnegative by positive semidefiniteness at each pole. In the next two terms the same conclusion follows from $(N-2)\sum_{a,b}B(a\cdot b)\ge0$, now over all ordered pairs. Finally each projection inequality gives a nonnegative contribution for any fixed first two vectors. This contradicts strict negativity.

The first line after the tag gives $N,d$, maximum degree 13, price count 37 and denominator $10^{16}$. The next line is the vector $b$ with this denominator. Each price row $m,i,k,0,g$ means type $k$ with
$$
 p_\nu(x)=\frac{g}{500\cdot 10^{16}}\,(1-|mx-i|)_+ .
$$
Read the remaining lines as the matrices $F_0,\dots,F_d$ in upper triangular order by rows, with denominator $10^{16}$.

## Reproducing the proof

Run `bash verify-unit.sh` here with python-flint, gmpy2, NumPy and a C++20 compiler supporting signed 128-bit integers. For a check with undefined-behavior sanitization use `SANITIZE=1 bash verify-unit.sh`. Compare with the [log](unit.log).

The [direct expansion](unit.py) uses the [same library](polar.py) as the mixed proof. The [independent expansion](samples.py) uses scalar samples and exact interpolation. Both check positive definiteness by rational arithmetic. Excluding the price terms, the main polynomial and $G$ have degree at most 22 in each variable. For $A$ this uses the degree $k$ of each projected factor in either leg and the additional $d-k$ degrees in that leg. The degree of $D$ is at most $2d$. Use the coordinates $x=4t/3-1$ and likewise $y,z$ from $u,v$. Both expansions convert to Bernstein controls on the unit cube, using upward rounding. The resulting integer arrays and price rows are compared byte for byte.

Both runs then use [unit.cpp](unit.cpp), with different initial subdivision axes. Subdivision, the Gram multiplier and the bound on integer averages work as in the [mixed proof](split.md). Symmetry permits skipping boxes disjoint from $t\le u\le v$. Charges use new affine upper bounds on each box as follows.
## Bounding each charge

Write $K=kZ$ where $Z=L$ or $H$, $k=2$ or $4$. Price calculations are in the scale of the main polynomial. Bracket the price from above by a chord of upward rounded endpoint values $e_0,e_1$ unless the peak is interior, in which case use the constant peak, rounded up. This works since each half of a clipped tent is convex. Bracket it from below by the chord of downward rounded endpoint values $p_0,p_1$ when the box interval lies inside the support, since there it is concave. Else use zero. For $pK$ take the chord joining $k e_i Z_i$ and add
$$
 k\max(0,(e_0-e_1)(Z_1-Z_0))/4
$$
by the formula for the product of two affine functions on the unit interval.

For $J$, take $Y=S,-S,V$ respectively. Let $m_0$ be its central value, clipped below by zero in the first two cases. Use the zero bound if $m_0^2\le Z_{\rm mid}$. Otherwise $J$ is at least the affine expression
$$
 T=2m_0Y-m_0^2-Z.
$$
This holds on the negative side of the clipped square as well. If $s\in [0,1]$ is the position within the box interval of $t$, write $\alpha=(N-2)(p_0+p_1)$ and $\beta=(N-2)(p_1-p_0)$. Then
$$
 -(N-2)pJ\le
 -\frac{\alpha}{2}T-\beta(s-\tfrac12)T_{\rm mid}
 +\frac{|\beta|}{2}\max|T-T_{\rm mid}|.
$$
Indeed the lower chord is nonnegative, so first use it against $J$ and then against $T$. Expand the product around its center. The variation of $T$ is at most
$2|m_0|(\Delta u+\Delta v)+|Z_1-Z_0|/2$
for interval widths $\Delta u,\Delta v$. These are exactly the terms called `alpha`, `beta`, `m2` and `drift` in the program, with the latter two values scaled by twice the square of the coordinate denominator. Add the affine bounds at the Bernstein nodes $i/22$ in each variable and round upwards. All interpolation weights and all divisors used for the upward rounding are nonnegative and positive respectively.

## Size bounds

The dyadic subdivision grid has denominator $U=2^{30}$. The cut at depth 86 allows at most 29 bisections on any axis, so all box midpoints in use are exact. With $m\le128$ and $|i|\le m$ the two tent arguments in units of $3U$ have absolute values below $2^{41}$. By the input bounds the upward scaled price is at most $2^{45}$, since $g\le2\cdot10^{15}$ and the main scale is at most $2^{56}$. Thus $\alpha\le 2^{56}$ and $|\beta|\le2^{55}$. With $|m_0|\le3$ and $0\le Z\le3$, the largest products and summed numerators in the charge calculation are below $2^{124}$ before division, including the offset for rounding. After division each price contributes less than $2^{63}$ per coordinate endpoint, with at most $3\cdot120$ contributions. Subsequent interpolation is also in signed 128-bit arithmetic. Each interpolated value is explicitly checked to have magnitude at most $2^{60}$ before conversion. Including the base this gives at most $2^{62}$ in the final array. The Gram array still has magnitude at most $2^{60}$, so all multiplier comparisons fit signed 128 bits.
## Explicit stability and the dependence on distance

The same price and matrix data also prove that **534 vectors are impossible for maximum product $c'=666667/2000000$**. For this variant take $\tau=2000001/2000000$. In the preceding proof put $x,y,z$ equal to the three products of the unit vectors divided by $\tau$. The actual products are $\tau x,\tau y,\tau z$. Evaluate the projected factor in $A$, the powers of $1-t^2$ in $D$, the zonal polynomial $B$ and the Gram determinant with the actual products. The coefficient vectors $U_k$ still use $x,y,z$ as arguments. Indeed the Gram proof works with arbitrary real vector functions of the product. The shortened products lie in $[-1,1/3]$.

The projection rules and all price functions keep the shortened arguments. Apply the Cauchy proof to the original vectors divided by $\sqrt\tau$. In the estimate on the norm of the sum one can use the same diagonal upper bound 1. In the projections the correct thresholds are now
$$
 \tfrac32(1/\tau+x),\qquad \tfrac32(1/\tau-x).
$$
They can only increase when replaced by $L,H$ as in the table. This decreases each charge and increases each allowance. All other steps of the proof apply. The actual-product Gram determinant is required to be nonnegative and all sign tests are run afresh. Run `bash verify-unit.sh extended` for the two expansions and subdivisions.

**Geometric consequence.** For any fixed pair $p,q$, put $D=|p-q|^2/4-1$. There are at most 533 further centers with $v_r=(|p-r|^2+|q-r|^2-8)/2\le V$ whenever $V\ge0$ satisfies
$$
 V+\frac{1+c'}{4(1-c')}\frac{V^2}{1+D}
 \le D+\frac{1}{1333333}.
$$
For example $V=.732D+.0000007$ works for all $D\ge0$ by $(aD+b)^2/(1+D)\le a^2D+b^2$. At squared distance six one can take $V=.436$.

In the coordinates of the [mixed estimate](discount.md), use a common upper bound $Q=(3+V-D)/4$ on the total squared radius and $A=V/(4\sqrt{1+D})$ on the absolute axial coordinate. If $Q<0$ there is nothing to prove. If $Q\le1/2$ then the points have pairwise nonpositive products at the midpoint. With two or more points all vectors are nonzero. Normalize them and use the Gram matrix $G$. Then $\operatorname{tr}G^2\le 2n$ since $x^2\le-x$ for nonpositive products and the sum of all products is nonnegative. Hence $n\le2\operatorname{rank}G\le32$.

For $Q>1/2$ our inequality is exactly $2(1-c')Q+2(1+c')A^2\le1$. In particular $A^2<Q$ and $Q+3A^2<1$. For the latter bound maximize on the line of equality, checking both endpoints at $Q=1/2$ and $Q=1/(2(1-c'))$. Now the convexity argument from the mixed estimate at cosine $c'$ bounds the squared separation when the projected cosine is at least $c'$. At either zero projected radius the bound is strictly below one, and with both radii maximal the bound is $2Q+2A^2-2c'(Q-A^2)\le1$. Thus if at least two points contribute the projected vectors have nonzero length and normalized products at most $c'$, proving the result.
