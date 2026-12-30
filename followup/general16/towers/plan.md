# Can a packing move freely in one direction?

December 30, 00:37 UTC. The positive weight question suggests looking for true configurations that can move relative to one another in layers or columns. This leads to a direct density test with a continuous coordinate. Separate the questions about the smoothed field and about the density.

## A projected grid

Use the normalization of minimum squared separation eight. The projection of one model of Barnes–Wall to fifteen coordinates is the union of 32 translates of $2\mathbb Z^{15}$ whose parities are punctured affine functions. For points located exactly over these columns with arbitrary heights, consider each of the 32 sets of columns separately. At any two neighboring columns distance two apart, the combined heights have minimum separation two. This gives a quarter of a point per unit of height per column, the sharp density after scaling back. Any 32 translates work, even rotating the set of axes separately in each color. Equality for a single color should force the scaled checkerboard on every component. Cross constraints are needed to distinguish the possible relative phases of different colors. The [earlier column proof](../replace/line/README.md) uses the projection along a shorter vector. It puts a different constraint on pairs in different columns.

## Allow independent lateral errors

Work first in dimension $n=d+1$ at separation $\sqrt2$, over $\mathbb Z^d$. At two adjacent columns a height gap greater than $1+\eta$ pays a definite loss and every other gap between successive sites has alternating labels. Form a graph of the small gaps. Add the horizontal edges corresponding to two steps of opposite vertical direction and distinct horizontal coordinates. Away from the ends and the large gaps the local combinatorial type is the $D_n$ contact star. All heights may drift.

At one complete star let $s=\alpha+\beta$ range over pairs of signed axes on distinct coordinates, and $d_s$ be the displacement difference from the center. For $s=\alpha+\beta$ and $t=\alpha+\gamma$ on three axes, put $e_s=s\cdot d_s$, $e_{st}=(s-t)\cdot(d_s-d_t)$. Expect the exact identity
$$
 \sum_s d_s=\frac n2\sum_s s e_s -
   \frac14\sum_{\{s,t\}}\left(\frac n{n-2}\alpha+\beta+\gamma\right)e_{st}.
$$
Indeed, in the coefficient matrix on $d_s$, each outside axis contributes its diagonal via the two signs of $\gamma$. The off-diagonal entries in the plane cancel. Sum against the bounded horizontal displacement at the center. The left gives squared horizontal changes. The right is small times the linearized openings and charges for bad sites. Vertical fluctuations across vertical edges are controlled by the horizontal change and opening on each such edge. Across horizontal edges use their paths. By separation, each linearized opening is bounded below by minus one half the squared error. After summing, the linear horizontal parts cancel apart from bad sites. If the constants in these arguments fit, the small gaps can be paid for entirely out of the large gaps. This should give an explicit tolerance and quantitative estimates of the motions.

## Deep holes of a section

The full level of the same reference lattice at height zero is the rank-fifteen lattice $2D_{15}+C$, where $C$ is the binary simplex code on the fifteen positions. A short proof that its covering radius is $\sqrt7$ seems to follow by folding each coordinate at its nearest integer, then averaging the distances over all sixteen parity classes. The idea is to bound the cost of the parity correction by the least rounding error on the mismatched positions. If the least Hamming distance $k$ is five or six, every other mismatch set meets this minimum set in at least $k-4$ positions. At distance seven the parity must be the complement of a linear word by Fourier inversion. A linear stability bound for these holes would supply another way to recognize layers from geometry.
## Resolution at 00:51 UTC

The [height kernel](line/README.md) settles the complementary question of entire checkerboard slices. It also simplifies the identification of their deep holes.

For the projected grid use $\epsilon=1/(32n^2)$ laterally and a good gap threshold $1+\eta=17/16$. Count vertical gaps over adjacent columns, then horizontal edges by opposite-sign two-step paths. Let $K$ count the missing vertical incidences. At most $(n-2)K$ horizontal incidences are missing. The linear part summed with weight one on vertical edges and $1/n$ on horizontal edges telescopes up to those losses. The opening identity should suffice with the explicit coefficients in the next proof. When changing finitely many sites in a full checkerboard the endpoint loss disappears completely, so every nonempty finite change should strictly drop the count. Check that the argument works also for free choice of a color on each new point.
