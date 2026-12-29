# Can an arbitrary extra site be paid for against one structured subset?

29 December, 09:11 UTC. Goal for the next experiment.

Take any marked subset $M$ in a packing at separation two. Suppose the marked subset has energy at most $|M|/16$ for a function with Fourier transform $\sigma(s)^2 D(s)$, $s=|\xi|^2$, $\sigma=\sin(\pi s)/(\pi s(1-s))$. Examples include the [color rules](../README.md) with $D$ from the lower estimates of [the short-edge paper](../cross/cross.pdf), and the more general short-edge hypothesis itself using $D$ from its explicit smaller function.

Seek a Fourier matrix
$$
      \begin{pmatrix}
        \sigma^2 D & \sigma E\\
        \sigma E & J
      \end{pmatrix}
$$
where $E^2\le DJ$ everywhere. Require $c,j$, the inverse transforms of $\sigma E,J$, to be nonpositive at squared lengths at least four. In contrast with a second diagonal entry constrained by the same spectrum, the mixed transform can have **simple** zeros at the integers starting at two. Signed values are allowed. The top left entry already deals with equality for the marked set.

Apply the matrix energy inequality with one coefficient per type. By integrating against a uniform background vector in the first component, the bound is
$$
        |M|+(2E(0)-16 j(0))|P\setminus M|
            \le \operatorname{vol}(B_R)/16+O(R^{15}).
$$
No condition on how the extra sites meet the marked ones. This would give an explicit price for erasing exceptions at the level of a global density bound. The gain at $|M|=0$ is limited by the ordinary linear programming obstruction.

The first numerical tests reach a credit over $1/4$ for the one-color rule, around $1/6$ for two colors, and about $1/20$ under the short-edge hypothesis. These values make continuous verification worth trying. A natural extension is to allow a controlled positive part at the shortest distances, as in the [first-shell estimate](../../../localcell/first/README.md).
