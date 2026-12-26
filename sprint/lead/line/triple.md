# A three-point inequality for the exceptional rotation

Work in doubled coordinates with period two. Put $d(t)=\operatorname{dist}(t,2\mathbb Z)$ and $f(t)=(t^2+t)/2$. For $x_1,x_2,x_3$ in the three-dimensional torus define
$$
 A_{ij}=\sum_{h=1}^3 f(d(x_{ih}-x_{jh})),\qquad S=A_{12}+A_{13}+A_{23},
 \qquad B_i=\min_{r\in\{0,1,2\}}\sum_{h=1}^3 d(x_{ih}+2r/3)^2.
$$

**Lemma.** If the three $A_{ij}$ all exceed $1/2$, then
$$
 S+B_1+B_2+B_3\le9.
$$
This is sharp at the three coordinate vectors. The pair restriction matters. Coincident points can make the left side larger than nine.

In the $3+2$ case of [the exceptional change of frame](three.md), subtract a fixed point of the second frame from the three shifts in the first. Then $B_i$ is precisely the cost, before parity correction, on each of the three mixed edges. The lemma simultaneously controls these costs and the three within-frame distances.

## Proof by integer inequalities

Each $B_i\le11/9$ by [the three-shift average](three.md). Thus a counterexample has $S>16/3$. It also satisfies each of 27 strict inequalities obtained by dropping the minima in the desired inequality and choosing one shift $r_i$ per point independently. Together with the three pair inequalities there are 31 necessary strict lower bounds. Each left side is a sum of contributions from the three coordinates.

For one coordinate the three entries lie in $[0,2]^3$. Triangulate by cubes of side $1/3$ and the six orders of fractional parts within a cube. The resulting 1,296 tetrahedra have vertices consisting of a cube corner followed by three steps of $1/3$, one in each direction in succession. Every circle distance is affine on each tetrahedron. Indeed each shifted entry or pair difference lies between successive multiples of $1/3$. Consequently all 31 contributions are convex there.

A coordinate contributes at most two to $S$, either by $f(t)\le t$ and the triangle perimeter bound on a circle, or by checking its vertices. Since $S>16/3$, discard any tetrahedron whose maximum contribution to $S$ is at most $4/3$. Exactly 864 remain. Coordinate permutations preserve every constraint, so test the 107,868,960 unordered triples with replacement.

For example, the repeated point $x_1=x_2=(1,1/3,-1/3)$ and $x_3=(0,-2/3,2/3)$ have $S=6$ and mixed cost $30/9$.

For a product of three tetrahedra, sum any nonempty list of the strict lower bounds, allowing repetitions. On the left take the maximum at the four vertices separately in each factor and add these three maxima. If the result is at most the sum of the right sides, convexity excludes this product.

The checker [triple.cpp](triple.cpp) first tries each bound alone. For harder products it starts with the smallest upper margin and appends bounds using the following rule. Take a maximizing vertex in each factor for the list so far. Add to a running vector the 31 margins at this product vertex. The next inequality has smallest accumulated margin. This is only a way to find the list. For correctness the checker uses the actual maxima of the sums. In the routine named `play`, each factor's running vertex values are stored with their maximum subtracted. The variable `accum` stores the sum of maxima minus the sum of right sides. Each update adds the three changes in the maxima and subtracts the new right side. The product is excluded only when that variable is nonpositive.

If necessary bisect the longest edge in one tetrahedron and test both child products. The midpoint must be exactly representable. Vertices are integers scaled by $D=24$, and values and lower bounds by $2D^2$. No single coordinate contribution exceeds $6\cdot2D^2$ and the threshold is at most $9\cdot2D^2$. With lists of at most 50 entries even the sum of all absolute contributions and thresholds is at most $50\cdot27\cdot 2D^2<2^{21}$, within signed 32-bit range. No floating-point operations are used.

~~~sh
c++ -std=c++17 -O3 -ftrapv sprint/lead/line/triple.cpp -o /tmp/triple
/tmp/triple
~~~

The [replay](triple.log) used 3,296 bisections with maximum depth two. All 107,872,256 leaves passed. $\square$
