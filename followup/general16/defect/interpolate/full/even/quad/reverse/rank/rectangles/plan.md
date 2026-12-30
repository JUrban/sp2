# Can we bound the cost of a single exceptional chord length?

06:46 UTC. Allow integer squared chords with seven as the only odd possibility. Between adjacent labels in the binary reduction every product is exactly $1/2$. This gives affine orthogonality for each complete bipartite graph. Write $k_i$ for the population of a label and $b_i$ for its degree counting points rather than labels. Within a label all products are integral. Its direction dimension $d_i$ and squared distance $h_i$ of the affine flat from zero give two bounds.

* Each adjacent population has direction space orthogonal to the entire span of the label. The combined neighbors lie in a space of affine dimension at most $15-d_i$, at squared offset at least $1/(4h_i)$. Thus both $k_i$ and $b_i$ can be bounded by spherical codes in smaller dimension.
* In a clique of labels the direction spaces are orthogonal. Their affine offsets have mutual product $1/2$. The sum of dimensions plus the rank of this last Gram matrix is at most sixteen. In particular at most one squared offset can be below $1/2$.

Let $n$ be the size of the star and $p$ its number of points with their opposites. The polynomial $(t+3)J$ implies that $n>4320$ requires more than $(1024/7)(n-p)$ ordered odd pairs. When the binary rank is four, the nonzero labels embed in the edges of a six-vertex complete graph, adjacent when they meet. Thus each lies in two cliques, and each incident pair is counted exactly once. Seek weights $h$ for discharging the degree across the two cliques. If a local neighborhood upper bound is $B_i$, try to show
\[
  \sum_{i\in C} k_i \big(2(1-h_i)\sum_{j\in C,\ j\ne i} k_j+h_i B_i-1024/7\big)\le0
\]
on every one of the cliques (here the weight notation is temporary and unrelated to the squared affine offset). Summation would give the desired bound for all such graphs. The method would even apply to any line graph of a simple graph, after identifying equal rows. Numerical tests in the critical case $d_i=7$ require the additional spherical cap constraints on products $-2$ inside the class.
