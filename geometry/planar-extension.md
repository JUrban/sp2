# A lattice extension theorem for sphere packings with a plane of free coordinates

Take minimum separation $\sqrt2$ throughout and call the number of centres per unit volume the **number density**. Multiply it by the volume of a ball of radius $1/\sqrt2$ for the packing density. Write $\Delta_n^{\rm lat}$ for the *minimum covolume* of a packing lattice in this normalization.

Let $\Lambda$ be a fixed packing lattice of rank $n-2$ with covolume $V$ in its span, covering radius $R$, and $m=2-R^2$. Consider **all** packings invariant under translation by $\Lambda$. They need not be periodic in the other two dimensions. Write $D(\Lambda)$ for the infimum of covolumes of full packing lattices containing this copy of $\Lambda$.

**Theorem.**

1. If $R^2\le1$, the maximum upper number density in this entire class is $1/D(\Lambda)$. A lattice realizes it. In fact one only needs to minimize an explicit triangle area over two points of the compact torus of shifts.
2. If $1<R^2<3/2$, the upper number density is bounded by
$$
 \frac1{\min\{D(\Lambda),V\sqrt{2m-1}\}}.
$$
In particular, $V^2(3-2R^2)\ge(\Delta_n^{\rm lat})^2$ suffices to rule out beating the best lattice packing in dimension $n$.
3. For $n=5,6,7$ and $\Lambda=D_{n-2}$, the exact maximum in this class is respectively the density of $D_5,E_6,E_7$. This includes arbitrary continuous shifts in all three cases.

The main step is to realize a reference triangle as a pair of new period generators, with a separate estimate for triangles whose fourth planar diagonal could create an overlap. The planar summation is the argument of [Nowicki](https://huggingface.co/datasets/PureOne/Cohn-Rajagopal-Density-Conjecture/blob/main/paper/main.tex) for [Cohn and Rajagopal's four shifts](https://arxiv.org/abs/2412.00937). See also the [direct five-dimensional proof](../local/d3-fibered-packings.md), which gives equality information without using lattice optimality.

## Planar reduction

In the orthogonal projection to the remaining plane each occupied point $p$ carries one coset $t_p+\Lambda$. Two different cosets there are impossible since their distance is at most $R<\sqrt2$. Write $d(t)$ for distance to zero in the flat torus. Then
$$
 |p-p'|^2\ge q(t_p-t_{p'}),\qquad q(t)=2-d(t)^2\in[m,2].
$$
Set $s(t)=\min(q(t),2m)$, including $s=q$ for $m\ge1$. For any three labels the three square roots of $s$ form a nondegenerate nonobtuse triangle, since the largest square is at most twice the smallest. Let $K_*$ be the minimum area of these triangles over the torus of labels. It is attained by compactness, with one label fixed to zero.

For completeness the projected number per unit area is at most $1/(2K_*)$. First repeat a finite rectangular piece of the labelled base with gaps $\sqrt2$ to obtain a periodic admissible base. Triangulate Delaunay polygons periodically and use a sufficiently large period torus, of area $A$ with $N$ vertices and thus $2N$ faces. For a face of area $K$ with edges $e$ and opposite angles $\theta_e$, the identity
$\sum\cot\theta_e\,ee^T=2K I$
follows by placing one edge on the horizontal axis. Apply a linear map $M$ taking the face to its label triangle, up to translation. Taking traces gives
$$
 \sum s_e\cot\theta_e=2K\operatorname{tr}(M^TM)
 \ge4K|\det M|\ge4K_*.
$$
The two cotangents at a common edge sum to a nonnegative value by the Delaunay angle inequality. Therefore replacing $s_e$ by $|e|^2$ in the global sum only increases it. The resulting sum is $4A$, so $A\ge2NK_*$. The periodic repetition costs only a boundary strip. Each coset contains at most $(L+O_\Lambda(1))^{n-2}/V$ sites in an aligned cube of side $L$ by tiling with fundamental cells. The resulting cube estimate, then covering growing balls with large fixed cubes, gives upper number density $\le1/(2VK_*)$.

## Completing an individual triangle

Order the three reference squares $a\le b\le c$. Write the adjacent planar vectors $u,v$ with $|u|^2=a$, $|v|^2=b$ and $|u-v|^2=c$. Then $d=u\cdot v=(a+b-c)/2\in[0,a/2]$. Suppose all three squares are uncut, so $s=q$ on those edges, and
$$
 2a+2b-c\ge2. \tag{1}
$$
Attach the two shift differences from the common vertex to $u,v$ and adjoin these vectors to $\Lambda$. The new lattice has covolume $2VK$, where $K$ is the reference area. Each of $\pm u,\pm v,\pm(u-v)$ already has sufficient separation after lifting, by the definition of $q$. Every other nonzero planar combination has squared length at least two:

* Multiples along an axis of absolute coefficient at least two give at least $4m>2$. Nonzero coefficients with the same sign give at least $|u+v|^2=2a+2b-c$.
* For opposite signs, up to reversal write the combination as $i u-jv$ with $i,j\ge1$. When $i\ge j$ it equals $(i-j)u+j(u-v)$, a sum with nonnegative inner product. When $j\ge i$ use $(j-i)(-v)+i(u-v)$ instead. If both coefficients are at least two this gives at least $4c$. When exactly one equals one, the minimum is bounded below by the smaller of $|2u-v|^2=2a-b+2c$ and $|u-2v|^2=2b-a+2c$. Both dominate $2a+2b-c$ since $c\ge b\ge a$.

Thus $2VK\ge D(\Lambda)$. For $m\ge1$ no clipping is needed and (1) follows from $a,b\ge1$ and $c\le2$. Completing a minimizing triangle gives the asserted equality, including attainment.

For $1/2<m<1$, consider the remaining cases. Either some edge was clipped and $c=2m$, or (1) fails so $c>2a+2b-2\ge4m-2$. In either case $4m-2\le c\le2m$. Heron's polynomial $16K^2=2(ab+bc+ca)-a^2-b^2-c^2$ is nondecreasing in $a,b$ as these range down to $m$ with $c$ fixed, since $c\le2m$. Hence
$$
 16K^2\ge4mc-c^2\ge4(2m-1).
$$
This proves the second assertion.

## Sharp instances

Here $D_j$ consists of integer vectors of even coordinate sum. Its covolume is two and its covering radius squared is $\max(1,j/4)$ for $j\ge2$. Indeed round coordinates to nearest integers. If a parity change is needed, writing $z\in[0,1/2]$ for the largest rounding error in absolute value, the squared cost is at most $1-2z+jz^2$, bounded by its endpoint maximum. An odd integral point and the all-halves point attain the two candidate distances.

The [classical lattice packing bounds](https://mathworld.wolfram.com/HermiteConstants.html) give $(\Delta_n^{\rm lat})^2=2^n/\gamma_n^n=4,3,2$ respectively. For $D_3,D_4$ apply part 1. For $D_5$ we have $m=3/4$ and $V^2(2m-1)=2$, exactly the required threshold in part 2. Here are explicit attaining extensions, writing $h=(1,0,\ldots,0)$ and $w=(1/2,\ldots,1/2)$.

| $n$ | Two new labels relative to zero | $a,b,c$ | $2VK$ |
|---:|---|---|---|
|5|$h,h$|$1,1,2$|$2$|
|6|$h,w$|$1,1,1$|$\sqrt3$|
|7|$w,-w$|$3/4,3/4,1$|$\sqrt2$|

All rows are uncut and obey (1), so the construction above verifies their separations for every combination.

For an example beyond the root lattices take the period lattice $\Lambda=\operatorname{diag}(1,1,t)D_3$, $1\le t\le\sqrt3$. Its covolume is $2t$. To see that $R^2\le1+(t^2-1)^2/(4t^2)$, use horizontal square $D_2$ layers at spacing $t$, with successive layers translated by a square hole. In a square of side $\sqrt2$ centred at the origin the squared distances to the two consecutive layer projections are $A=x^2+y^2$ and $B=(1/\sqrt2-|x|)^2+(1/\sqrt2-|y|)^2$. In particular $0\le A,B\le1$ and $A+B\le1$ by convexity. At height $z\in[0,t]$ take the smaller of $A+z^2$ and $B+(t-z)^2$. Its maximum is at their crossing and equals $t^2/4+(A+B)/2+(A-B)^2/(4t^2)$, giving the stated bound. Thus
$V^2(3-2R^2)\ge4(t^2-(t^2-1)^2/2)\ge4$.
Every packing invariant under one of these stretched period lattices satisfies the $D_5$ upper bound.
