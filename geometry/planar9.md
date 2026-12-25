# A sharp two-neighbor criterion for D7 layers over a plane

Take separation $\sqrt2$, and a packing in $\mathbb R^2\times\mathbb R^7$ consisting of disjoint complete $D_7$ layers over the plane with arbitrary, independent rotations and shifts. At each projected point order the distances to the other projected points, counting missing points as infinitely far away. Let $h,t$ be the first two distances.

**Theorem.** If at every projected point
$$
 h^2+t^2\ge1, \tag{1}
$$
the upper number density in nine dimensions is at most one. This is sharp, matching the [laminated lattice density](https://cohn.mit.edu/sphere-packing/). More generally, at each point one may replace (1) by
$$
 C(h)+3C(t)\le 4C(1/\sqrt2),\qquad
 C(x)=\frac14\left(\arccos x-x\sqrt{1-x^2}\right)
$$
where $C(x)=0$ for $x\ge1$. The conditions only involve the projected geometry. Individual projected gaps as small as $1/2$ are allowed. The unrestricted $D_7$ layer problem remains open.

For sharpness superpose two square grids $\mathbb Z^2$ and $(1/2,1/2)+\mathbb Z^2$. The first has alternating shifts $0,e_1$ in checkerboard order, the second has these same shifts plus the all-halves vector. Each cross-grid pair has internal squared distance $7/4$ and projected squared distance at least $1/2$. Within each grid, alternating pairs have internal squared distance one, and equal labels have projected squared distance at least two. The planar number density is two. All first and second gaps are $1/\sqrt2$.

## Truncated Voronoi area

Every gap is at least $1/2$ by the covering radius $\sqrt{7/4}$, applied to either layer. Write $r=1/\sqrt2$ and $c=C(r)=\pi/16-1/8$. The second condition implies $t\ge r$ by monotonicity. To see it follows from (1), we need only consider $1/2\le h\le r$. The function $C(h)+3C(\sqrt{1-h^2})$ increases on this interval, since its derivative is $(4h^2-1)/(2\sqrt{1-h^2})$.

Center a disk of radius $1/2$ at the projected point. Each of the $k$ neighbors of radius $x<1$ removes at most $C(x)$ from that disk by the Voronoi comparison. We show the total charge is at most $4c$, leaving at least $1/2$ in the cell. This is immediate from the hypothesis if $k\le4$.

For $k\ge5$ let $h$ denote the radius of a chosen nearest neighbor, and write $x_1,\dots,x_{k-1}$ for the others in angular order starting there. By the [three-layer lemma](weak-triples.md), for radii $x,y$ the angular gap is at least
$$
 G(x,y)=\arccos\left(\frac{x^2+y^2-\min(1,5/2-x^2-y^2)}{2xy}\right),
$$
since the pair distance either is at least one or has square at least $5/2-x^2-y^2$. The function $G$ is decreasing in each coordinate on $[1/2,1]^2$ by differentiation. We prove below that
$$
 \begin{aligned}
 G(x,y)&\ge\pi/2-6(2c-C(x)-C(y)) && (r\le x,y\le1),\\
 G(h,y)&\ge\pi/2-6(c-C(y))+b &&(h\le r,\ y\ge r)
 \end{aligned} \tag{2}
$$
where $b=0.136$ for $h\le0.56$ and zero otherwise.

If $h\ge r$ just sum the first inequality over the cycle. This gives
$\sum C\le kc-(k-4)\pi/24<4c$.
Otherwise the two comparisons involving $h$ use the second line. Thus
$$
 \sum C\le C(h)+(k-1)c-(k-4)\pi/24-b/6<4c .
$$
Indeed $c<\pi/24$, $C(0.56)<\pi/24$ and $C(1/2)<\pi/24+0.136/6$.

The truncated cells are disjoint up to boundaries. Counting in enlarged squares gives at most two layers per unit area asymptotically. Each layer has covolume two and a uniformly bounded fundamental tile, giving the result by counts in aligned cubes, then large balls.

## Proof of (2)

For fixed $y\ge r$ the function $G(x,y)-6C(x)$ is concave in $r\le x\le1$. To check this write $z=\cos G$ and use
$$
 G_{xx}=-z_{xx}/\sin G-z z_x^2/\sin^3G,\qquad 6C''(x)=3x/\sqrt{1-x^2}.
$$
Here $z\ge0$. At the branch change the derivative of $z$ jumps upwards, so that of $G$ jumps downwards.

* For $x^2+y^2\le3/2$, $-z_{xx}=(1-y^2)/(x^3 y)\le2$ and $z\le1/2$. Thus $G_{xx}\le4/\sqrt3<3$.
* Otherwise $z\le3/4$ and
$$
 -z_{xx}=\frac{2(5/4-y^2)}{x^3 y}
 \le\frac{2(x^2-1/4)}{x^3\sqrt{3/2-x^2}} .
$$
The last expression increases with $x$ on $[r,1]$ by differentiation. It is below $1.7$ for $x\le0.8$ and below $2.13$ throughout. Since $\sin G\ge\sqrt7/4$, these bounds give $G_{xx}<3$ for $x\le0.8$ and $G_{xx}<4$ elsewhere, as needed.

Separate concavity reduces the first line of (2) to the corners. The $(r,r)$ value gives equality. At the other corners use
$$
 \arccos(3/4)+12c>\pi/2,\qquad
 \arccos(1/(2\sqrt2))+6c>\pi/2+0.22(1-r).
$$
In particular concavity along $x=r$ gives $G(r,y)+6(c-C(y))\ge\pi/2+0.22(y-r)$. For $1/2\le h\le0.56$ the first branch applies from $h$ to $r$. There
$$
 -G_x(x,y)\ge\frac{1+(1-y^2)/x^2}{2y}\ge1/2+1-y^2.
$$
The gain over $\pi/2$ after including the $y$ charge is therefore at least
$$
 0.22(y-r)+(r-0.56)(1/2+1-y^2)>0.136
$$
by concavity and checking $y=r,1$. For the other $h\le r$ just use monotonicity. The few scalar comparisons are enclosed in [check_planar9.py](check_planar9.py).
