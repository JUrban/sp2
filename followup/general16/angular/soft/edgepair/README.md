# Tests with two adjacent centers

These are numerical screens for proposed inequalities, **without any new bound**. All angles here are given by cosines on the unit sphere. Supports are artificial, the cap LP in one test is sampled, and some solves have warnings. Reproduce in this directory with NumPy, SciPy, CVXPY and Clarabel, preferably single threaded.

~~~sh
python -B both.py
for i in 0 2 3 4 5 6
do
  python -B links.py "$i"
done
~~~

## Using both ends of a packing contact

[Script](both.py) · [Log](both.log).

Scale the minimum distance to one. Average over ordered contact edges $xy$ of a finite packing. The left group consists of the contacts $a$ of $x$ other than $y$. Write $t=(a-x)\cdot(y-x)$. For the right group use the reverse edge. The two groups share the entire height $t=1/2$. Suppose for this test that all heights lie on a prescribed grid in $(-1,1/2]$. Write $p_t$ for the mean left population at height $t$ and $T_{tuv}$ for the mean count of ordered distinct left pairs of heights $t,u$ with mutual product $v$ at $x$. Then $T$ is symmetric in all three indices by permuting the three leaves at $x$. The score $1+\sum p_t$ is $\sum n_x^2/\sum n_x$, at least the average degree, where $n_x$ counts contacts.

Write $P_k^{(n)}$ for the normalized zonal polynomial on the unit sphere in $\mathbb R^n$. Use the constraints $1+\sum p_t P_k^{(16)}(t)\ge0$ for $1\le k\le25$, $p_{1/2}\le576$ and the transverse moment matrices for $0\le k\le11$,
$$
 H_k(t,u)=\delta_{tu}p_t+\sum_v T_{tuv}P_k^{(15)}\left(
  \frac{v-tu}{\sqrt{(1-t^2)(1-u^2)}}\right).
$$
They are positive semidefinite by summing the spherical harmonics at each height and taking their Gram matrix, with $p p^\top$ subtracted at degree zero by averaging.

For the joint test let $I$ index the heights below $1/2$. Add the cross moments $X_k$ on $I$ between exclusive left and exclusive right. These matrices are symmetric by reversal. A pair with heights $t,u$ must have transverse product at most
$$
 \min\left(1,\sqrt{\frac{(1-t)(1-u)}{(1+t)(1+u)}}\right)
$$
by separation. For speed sample each allowed interval at 29 nodes, another support restriction. Taking differences and averages of the two ends yields $H_k[I,I]-X_k\succeq0$ and the original positivity test for $H_k$ with the $I,I$ block replaced by $(H_k[I,I]+X_k)/2$, still subtracting $p p^\top$ at zero.

| Grid | Left | Joint |
|---|---:|---:|
| 1 | 6874.60 | 6874.63 |
| 0 | 7001.52 | 7001.53 |
| 2 | 7039.42 | 7039.43 |
| 3 | 7234.75 | 7236.30 |

The joint maximum can only go down in exact arithmetic. The increases illustrate solver error. There is no evidence here for a large effect.

## Counting common neighbors of a triangle

[Script](links.py) · [Log](links.log).

Take a contact code $X\subset S^{15}$. Compare its pair and triple counts to those inside each link $C_w=\{x\in X:x\cdot w=1/2\}$, $w\in X$. These smaller codes project to dimension 15 with products $(4t-1)/3$. The pair distribution in the links, summed over $w$, comes directly from the triples in $X$ with two heights $1/2$. A triple in $X$ can be counted only once for each common neighbor. This gives another inequality for the triple counts in the smaller codes.

In detail, if $G$ is its Gram matrix then the projection of a common neighbor on the span has coefficients $\alpha$ with $G\alpha=\mathbf1/2$. Take the minimum norm solution and put $L=\alpha^\top G\alpha$. Inconsistency or $L>1$ rules out common neighbors. For $L>1/2$ the count is at most
$$
 \min(17-\operatorname{rank}G,\lfloor 1/(2L-1)\rfloor).
$$
Indeed, the residual vectors have strictly negative mutual products, hence there are at most one more than the dimension, and the sum of $k$ neighbors has squared norm between $k^2 L$ and $k(k+1)/2$. At $L=1$ the norm argument alone suffices. Apply the same spherical moment tests to the links, summed over all $w$, restricting the transverse degree to three. Columns in the log after the grid number mark the use of links, the new triple constraint, the link width and the use of a linear taper.

On grids 0, 2 and 3, using sampled LP caps on pair common neighbors, the link matrices alone do little, then bounding each triple multiplicity gives apparent gains of 110, 95 and 100. On grids 4 to 6 the script instead uses elementary charges on the two heights at a fixed product, including ramps on their sum. Here the exact link test gains 53 on grid 6. Merely adding $0.4999$ (grid 4) reduces this to 0.02.

The two wider tests replace membership by $g(s)=\mathbf1_{s\ge1/2-H}$ or $g(s)=(1-(1/2-s)/H)_+$. For a triple, the common direction of squared length $L$ has inner product with an active neighbor at least $L-H\sum\alpha_i^+$. This gives a count test as above with $L$ replaced by $(L-H\sum\alpha_i^+)_+^2/L$. In the tapered case the sum of products of three weights over $k$ active neighbors is at most
$$
 k-\frac{(kL-\sqrt{Lk(k+1)/2})_+}{H\sum\alpha_i^+}
$$
by testing the sum against that direction and charging the largest deficit for each neighbor. These tests are heuristic in the script. It retains the *central* height $1/2$ for the smaller spherical moment matrices and uses finite searches in the charges. With both $0.4995$ and $0.497$ added to grid 6 (grid 5), none of the three variants shows a useful gain. One residual is about $10^{-3}$.

These experiments counsel requiring stability under small changes of angles and radii before investing in a continuous proof. They leave open stronger tests, including additional consistency between different edges.

[Mixed distances](mixed.md) compares two radii in the angular model and tests how far out a local count must reach.
