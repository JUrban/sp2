# Sharp five-dimensional bound for arbitrary translates of parallel D3 layers

Normalize the minimum center separation to $\sqrt2$, so the packing radius is $1/\sqrt2$. Write

$$D_3=\{z\in\mathbb Z^3:z_1+z_2+z_3\in 2\mathbb Z\}.$$

**Theorem.** Suppose a packing in $\mathbb R^2\times\mathbb R^3$ has center set

$$X=\bigcup_{p\in C}\{p\}\times(D_3+t_p),\qquad t_p\in\mathbb R^3/D_3.$$

Its upper density is at most $\pi^2\sqrt2/30$, the density of $D_5$. Every planar $W$ by $H$ rectangle contains at most $(W+\sqrt2)(H+\sqrt2)$ points of $C$. The bound is attained. If the five-dimensional packing is periodic and attains that density, a common translation in the fiber direction puts every shift in $D_3^*/D_3$. The planar pattern then admits a periodic Delaunay triangulation by the two colored triangles of Cohn–Rajagopal.

This also applies to every packing invariant under a fixed rank-three copy of $D_3$. Two distinct cosets above the same planar point would have separation at most one, as the proof below shows.

Cohn and Rajagopal posed the density question for the four shifts in $D_3^*/D_3$. Iuzhakov and Vetrov proved that four-color bound, and Nowicki's separate proof uses a reference-triangle inequality summed over a planar Delaunay triangulation. We use that summation and prove a reference-triangle bound for the full three-dimensional torus of shifts. [Cohn–Rajagopal, §4.1](https://arxiv.org/abs/2412.00937), [Iuzhakov–Vetrov](https://github.com/ppadfoot/four-color-density), [Nowicki, §§2–4](https://huggingface.co/datasets/PureOne/Cohn-Rajagopal-Density-Conjecture/blob/main/paper/main.tex).

## Reference triangles for the full torus

For a class $t\pmod {D_3}$ write $d(t)=\min_{z\in D_3}|t-z|$. Denote the class of $(1,0,0)$ by $h$. Choose a nearest coordinatewise integer $k$ to a lift of $t$, and put $r=t-k$, $m=\max_i|r_i|$, and $s=|r|^2$. Then $m\le1/2$ and $0\le s\le3m^2$. If $k$ has even coordinate sum, $d(t)^2=s$. If $k$ has odd sum, $d(t)^2=1-2m+s$. Indeed, switching an integer coordinate to the other nearest choice switches parity and costs at least $1-2m$, and changing a coordinate with residual magnitude $m$ attains this cost. The formulas also apply to ties.

It follows that $d(t)^2\le1$, with equality exactly at $h$. When $d(t)^2>3/4$, $k$ must have odd sum and $1-2m+3m^2>3/4$. On $[0,1/2]$ the latter implies $m<1/6$, since

$$1-2m+3m^2-3/4=3(m-1/6)(m-1/2).$$

Thus any torus class with $d(t)^2>3/4$ has a representative $h+r$ with $\max_i|r_i|<1/6$, and for that representative $d(t)^2=1-2m+s$.

For three shifts $t_1,t_2,t_3$, define reference squared sides $q_{ij}=2-d(t_i-t_j)^2$. All lie in $[1,2]$, so the square roots form a nondegenerate triangle. Its area $K$ obeys

$$16K^2=H(a,b,c)=2(ab+bc+ca)-(a^2+b^2+c^2),$$

where $a,b,c$ are the three $q_{ij}$. The polynomial is nondecreasing in each coordinate on $[1,2]^3$, as $\partial_a H=2(b+c-a)\ge0$ and likewise for the other coordinates. We show $H\ge4$.

If at most one of the three squared torus distances exceeds $3/4$, the reference squared sides dominate $(1,5/4,5/4)$ after permutation. This triple has $H=4$. Equality requires the reference squares to be exactly $(1,5/4,5/4)$. To see strictness for any larger triple, increase each coordinate along the line segment from that triple of minima to the given triple. All three partial derivatives at the triple of minima are positive and stay nonnegative along the segment.

Otherwise, take two of the large differences, with signs chosen so that they have the same starting shift. Represent them as $h+r$ and $h+u$, with $m=\max_i|r_i|<1/6$ and $n=\max_i|u_i|<1/6$. The third squared torus distance $b_0$ is at most $|r-u|^2\le3(m+n)^2\le1/3$. The reference squared sides can be written as

$$a=1+2m-|r|^2,\qquad b=1+2n-|u|^2,\qquad c=2-b_0.$$

Here $a,b\in[1,5/4)$ and $c\ge5/3$. Starting from $(1,1,c)$ and increasing the first two coordinates to $(a,b)$ gains at least $2[(a-1)+(b-1)]$ in $H$, since both relevant partial derivatives are at least $2(1+5/3-5/4)>2$ on the whole rectangle. Also $a-1\ge3m/2$ and $b-1\ge3n/2$. Therefore

$$H(a,b,c)\ge H(1,1,2-b_0)+3(m+n)=4-b_0^2+3(m+n)\ge4.$$

The last step uses $b_0^2\le9(m+n)^4\le(m+n)/3$. This is strict if $m+n>0$. If $m+n=0$, the reference squares are $(1,1,2)$, with $H=4$.

## Planar density from Delaunay triangles

For distinct $p,p'\in C$ the separation condition implies

$$|p-p'|^2\ge q_{pp'}=2-d(t_p-t_{p'})^2.$$

First take a nonempty periodic planar configuration whose reference lengths are preserved by its periods. This includes periodic shifts and shifts that change by a common torus class under each period. The planar Delaunay decomposition consists of convex cyclic polygons, with circumradii bounded by the covering radius of the planar configuration. Triangulate each polygon by a fan from its lexicographically least vertex, a rule invariant under translations. Pass to a sufficiently large sublattice of the period lattice so that the triangulation quotients to a finite triangulation of a flat torus. If its area is $A$ and it has $V$ vertices, Euler's formula and counting incidences give $2V$ triangular faces.

For a physical triangle of area $K_T$, write $e_\theta$ for its edge vector opposite angle $\theta$. The elementary cotangent identity is

$$\sum_\theta \cot\theta\,e_\theta e_\theta^{\mathsf T}=2K_T I_2.$$

For example, for vertices $(0,0),(x,0),(y,z)$ with $x,z>0$, the cotangents are $y/z$, $(x-y)/z$, and $(y^2+z^2-xy)/(xz)$. Substituting these with their opposite edge vectors gives $xz I_2$. Taking the trace gives $4K_T=\sum_{e\subset T}|e|^2\cot\theta_{T,e}$.

Map the physical triangle affinely onto its reference triangle with edge squares $q_e$. If $M$ is the linear part, its singular values $\sigma_1,\sigma_2$ satisfy

$$\sum_{e\subset T} q_e \cot\theta_{T,e}
=2K_T(\sigma_1^2+\sigma_2^2)
\ge4K_T\sigma_1\sigma_2=4K_T^{\rm ref}\ge2.$$

Across every Delaunay edge the opposite angles $\alpha,\beta$ have sum at most $\pi$, including the cocircular diagonals introduced in the fans. Thus $w_e=\cot\alpha+\cot\beta\ge0$. Summing and pairing terms gives

$$4A=\sum_e |e|^2w_e\ge\sum_e q_e w_e=\sum_T\sum_{e\subset T}q_e\cot\theta_{T,e}\ge2(2V).$$

Consequently $V\le A$. For a finite motif in a planar $W$ by $H$ rectangle, repeat the points and their shifts with periods $W+\sqrt2$ and $H+\sqrt2$ in its coordinate directions. Between copies at least one coordinate differs by at least $\sqrt2$, so every cross-copy separation holds. Applying $V\le A$ proves the rectangle bound for arbitrary configurations.

## Transfer to five dimensions and equality

A translate of $D_3$ contains at most $(L+2)^3/2$ points in any axis-parallel cube of side $L$. For example, the half-open fundamental set $[0,1)^3\cup(e_1+[0,1)^3)$, where $e_1=(1,0,0)$, has volume two and fits in $[0,2)^3$. Translate it by the counted fiber points. The resulting disjoint sets lie in the enclosing cube of side $L+2$. The rectangle estimate therefore bounds the number of five-dimensional centers in any axis-parallel cube of side $L$ by $(L+\sqrt2)^2(L+2)^3/2$. Cover a ball of radius $R$ by the cubes meeting it in a grid of side $L$. Their union lies in the ball of radius $R+\sqrt5 L$, so taking $R\to\infty$ and then $L\to\infty$ bounds the upper center density by $1/2$. For the sphere-packing density, one can count all contributing centers in the ball of radius $R+1/\sqrt2$ and multiply by the volume of a radius-$1/\sqrt2$ ball. This yields $\pi^2\sqrt2/30$.

For sharpness take $C=\mathbb Z^2$ with shift zero at points of even coordinate sum and $h$ at the other points. The resulting configuration in $\mathbb Z^5$ consists of the vectors with even coordinate sum, namely $D_5$.

For a five-dimensional periodic packing of this type, project its full period group onto the plane. The image is discrete. Otherwise there would be a sequence of distinct projected periods tending to zero. Subtracting vertical periods in $D_3$ from their lifts gives a bounded sequence of distinct periods, contrary to discreteness of the full period group, which follows from separation of the packing centers. The projected group spans the plane and is therefore a planar lattice. Each projected period $a$ lifts to a period $(a,b)$ of the packing, so $t_{p+a}=t_p+b$ modulo $D_3$ for every $p$. Hence it preserves the reference lengths. A basis of a planar period lattice can be lifted this way and combined with a basis of $D_3$ to obtain a period lattice of the packing. This lattice has covolume $2A$ and one center orbit per planar vertex orbit. Attaining the stated density is equivalent to $A=V$.

If $A=V$ in the periodic argument, every reference area is $1/2$ and every physical triangle is similar to its reference triangle. Across common edges the positive similarity factors coincide, since the reference edge lengths agree. The dual graph is connected, so the common factor is one by $A=V$. The only reference squares of area $1/2$ are $(1,1,2)$ and $(1,5/4,5/4)$ from the two cases above. In the first type all shift differences are in $\{0,h\}$. In the second type the edge of reference square one joins two shifts differing by $h$. The third shift is at squared torus distance $3/4$ from both of the first two. For a lift of its difference from the first shift, one of the two squared distances to $0$ and $h$ is the squared coordinatewise rounding residual, since subtracting $e_1$ reverses the parity of the rounded integer. For that residual to have square $3/4$, all three coordinate magnitudes must equal $1/2$. Thus the third shift differs by a half-integer in every coordinate. Together with the integer shifts these are the classes of

$$D_3^*=\mathbb Z^3\cup\bigl((1/2,1/2,1/2)+\mathbb Z^3\bigr).$$

Every edge difference is therefore in $D_3^*/D_3$. Connectedness implies that all the shifts lie in the same coset of that finite subgroup, as claimed.

The shift change induced by each planar period now belongs to the group $D_3^*/D_3$ of order four. The periods inducing the zero shift form a sublattice of index at most four, so the colored triangular tiling is periodic as well.

## An interval of expanded fiber lattices

There is also a bound for packings invariant under $\lambda D_3$ in the fiber direction for $1\le\lambda<\sqrt2$. In this interval each projected point still has just one fiber coset. Write its shift as $\lambda t_p$ with $t_p\in\mathbb R^3/D_3$. For $d=d(t_p-t_{p'})$ the separation condition yields

$$|p-p'|^2\ge2-\lambda^2 d^2\ge(2-\lambda^2)(2-d^2),$$

since the difference between the two terms on the right is $2(\lambda^2-1)(1-d^2)\ge0$. Dilating the base by $(2-\lambda^2)^{-1/2}$ thus gives an admissible base for the original reference-triangle bound. The upper planar center density is at most $1/(2-\lambda^2)$. The fiber covolume is $2\lambda^3$, so the five-dimensional upper center density is at most

$$\frac{1}{2\lambda^3(2-\lambda^2)}.$$

In particular the density cannot exceed $D_5$ for $1\le\lambda\le2/\sqrt3$, and the bound is strict when $1<\lambda\le2/\sqrt3$. On $1\le s\le4/3$ the function $s^{3/2}(2-s)$ increases up to $s=6/5$ and decreases afterwards. At the left endpoint it equals one, and at the right endpoint it is $16/(9\sqrt3)>1$.
