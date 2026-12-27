# What changes at squared length 16/3

Status after bridge.tex. Try allowing equality at $g=16/3$ before reducing $g$ further.

A signed relation of four contacts with zero sum has three output squares adding to sixteen. There is one extra possibility, namely all three equal $16/3$. The three outputs are mutually orthogonal and the contacts are four body diagonals. In the rest of the cases the complementary values still balance. However the multiplier of the odd polynomial on a high pair at $t=4/3$ must count only the alternative representations involving a contact output. This is the common neighbor count $j$ in the contact graph. In particular total common neighbor counts at $t=2/3$ and $t=4/3$ are equal. At $t=2/3$ the rational equiangular reduction allows the diagonal 7, with multiplicity up to 21. At $t=4/3$ the projected longer vectors have absolute cosines $0,1/4$. The relative estimate permits 225, a degree four bound permits 123, and a projected bound for the common neighbors gives 115. A class of multiplicity $m$ has average $j\ge 16(m/15-1)$ by rank.

A numerical test enlarging the previous constraints in this way lost much of the control over rounding. Angular solutions place several hundred thousand ordered pairs at these two thirds. This makes the exact codegrees important.

## Counting paths

Write $D=\sum d_x$, $Q=\sum d_x^2$. For fixed $t$, write $C_t$ for the number of ordered pairs at that inner product with a marked common neighbor. At $t=0$ the common neighbor count in a class of $k$ orthogonal lines of square eight is exactly $4(k-2)$, from either orientation of either choice of sum and a third output. At $t=2$, the neighbor involution in the link gives $C_2=D+C_0$. Thus
\[
 Q=2D+2C_0+\sum_{0<t<2} C_t .
\]
This prevents taking $k=16$ in every orthogonal class. A variance bound on $Q$ uses the degree polynomial $t^2(t^2-1)/12$ and harmonic moments to control total squared deviation from 280. Experiments with even zero variance reduce the LP defect but leave large low and high populations. More constraints are needed.

## Shifted lattice

For a fixed output $v$ of square $a$, use Poisson summation on $L$ and on its translate $L+v/2$ with radial functions $f,g$ and $\hat f\ge|\hat g|$. The translate has $\pm v/2$, $m$ opposite pairs of square $4-a/4$ coming from contact representations, then only squares at least $(4+g_0)/2-a/4$ where $g_0$ is the squared length threshold. The two translates back into $L$ differ by $v$. A numerical upper estimate on $m$ at $a=g_0=16/3$ with 2160 contact lines is about 133, too large on its own. Additional contacts force pairs at $4+a/4\pm v\cdot x$.

## Next tests

Try triple distributions, starting with the discrete angles $0,2/3,1,4/3,2$. When one edge is a contact include the involution replacing a neighbor by its complementary neighbor. Require each common neighbor count above and the forced completions of triples with a fourth contact. For an output $v$ of square six, the $m$ long partners $b_i$ are equiangular of square ten, with absolute products two. The squared Frobenius norm of the difference from a scalar frame on $v^\perp$ is $(8/3)m(36-m)$. Evaluate this difference against each contact and sum. Its second moment is controlled by the norm of the degree two harmonic Gram matrix, giving aggregate constraints on the triple distribution. In particular a full class of 36 forces an exact second moment conditional on $v\cdot z$.
