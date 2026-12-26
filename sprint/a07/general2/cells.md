# The two angular sectors in the close-pair case

Continue with [the near opposite shifts](near.md). Use lengths in units of $1/K$, $K=8192$. Split the disk about $p$ into two sectors bounded by the rays to $q,r$. Independently use a radius $D$ chosen from
$$
 2KD\in\{8684,8520,8274,8847\}.
$$
In a sector of angle $w$ the area remaining after the two anchor comparisons is
$$
 D^2w/2-(C_D(g)+C_D(t))/2,
 \qquad C_D(x)=D^2\arccos(x/(2D))-x\sqrt{4D^2-x^2}/4 .
$$
Here $C_D$ is the cap of a neighbor at distance $x$, zero when $x\ge2D$. Indeed the two anchor masks are disjoint in the sector as $w>2.27$ and $2\arccos(0.5/(2D))<2.19$. In particular no projection of another anchor cap from the opposite side interferes.

A further site with its bearing outside the sector cannot cut what remains. Otherwise lift its bearing to within $\pi/2$ of the cut point's direction. If the bearing is negative in coordinates with the left anchor $a$ on the positive horizontal ray and $p=0$, then for the site $v$ and cut point $z$ one has $|v|^2<2v\cdot z\le v\cdot a$. This uses the opposite signs of the vertical coordinates and $z_1\le |a|/2$. Consequently $v$ is inside the disk of diameter $pa$ and one squared distance to its endpoints is less than $0.6^2/2<1/4$. The other side is symmetric.

## Clipping a cap

For each remaining neighbor of radius $x$ and angle $\theta$ subtract an upper bound on the loss from its cap, after clipping away the two anchor caps. For the anchor at the left boundary set
$$
 f_x=\arccos(x/(2D)),\qquad f_g=\arccos(g/(2D)).
$$
With $x\ge0.75>g$ its cap overlap with the anchor has area
$$
 J(x,g,\theta)=
 \begin{cases}
 C_D(x),&\theta\le f_g-f_x,\\
 \dfrac{C_D(x)+C_D(g)}2-\dfrac{D^2\theta}2+
 \dfrac{2xg-(x^2+g^2)\cos\theta}{8\sin\theta},
     & f_g-f_x<\theta<f_g+f_x,\\
 0,& \theta\ge f_g+f_x .
 \end{cases}
$$
This treats the unwrapped angular intervals. The first and last cases follow by containment or separation. In the middle the two bisectors intersect inside the disk. Decompose the intersection of the disk with the two allowed half-planes, splitting bisector pieces at their perpendicular feet with signed areas as in [the wedge calculation](../mixed.md). The gap facing the intersection contributes the fraction with denominator $8\sin\theta$. The other gap contributes $D^2(2\pi-\theta)/2-(C_D(x)+C_D(g))/2$. Comparing with the area after subtracting the individual caps yields the stated formula. Equivalently one can integrate overlap lengths of two angular intervals on concentric circles. This shows $J$ is nonincreasing with $\theta$.

An upper bound on the extra loss is
$$
 C_D(x)-J(x,g,\theta)-J(x,t,w-\theta).
$$
The anchor overlaps used here are disjoint even before restriction to the sector, since their lifted intervals lie around $0$ and $w$. The bound increases when decreasing $x$, increasing $g,t$, or increasing the two angular arguments separately. For the radial comparisons this follows directly by inclusion of sets.

## Angular path calculation

The [checker](near.cpp) divides the turn into 1024 units. Within a sector divide the possible bearing into unit bins numbered from zero. For each bin use the largest two angular arguments possible under the box bounds for clipping, and separately the lower cosines on the two allowed intervals when applying the radial tests.

For $H$ split radii from one to $2D$ into classes of width at most $1/128$. For $O$ use the bounds in [the near calculation](near.md). Start with $x\in[1/2,2D]$, raising the lower endpoint to one if a radius below one could not meet the minimum angular distance to either anchor. Apply the envelope up to four times, raising the lower radius. Apply the second radial exclusion by bisection. Repeat the envelope with bisection on the radius upper endpoint for up to eight steps, and repeat the second exclusion through radius one for short sites. A rejection at a given upper radius excludes all smaller radii as well, since these are bounds valid for the entire interval up to that radius. The checker declines to certify the sector at this $D$ if a radius below $0.75$ remains possible.

Split $O$ into the radius ranges with endpoints
$$
 48/64,54/64,55/64,\ldots,63/64,1,257/256,258/256,65/64,66/64,67/64,2D.
$$
Cut these ranges off at $2D$. Assign radius one to the long classes. For each range present, use the larger of its lower endpoint and the proved lower bound in the area charge. The squared distance bound $J$ to the odd coset from the near calculation is rounded upward in norm to one of seven values given by rounding $\sqrt{1+i/8}$ upward in length units, $0\le i\le6$. These values and the radius ranges give the classes of $O$.

For a pair of classes with at least one $H$, the planar squared gap is at least $2-(u+v)^2$ from their upper bounds $u,v$ on odd-coset norms, since the $H$ layer has the translation lattice at $p$. For two $O$ radii with upper endpoints $X,Y$ use $\min(C,(E(X)+E(Y)-3)/2)$ by [the rounding argument](sums.md), with $C=1$ for two short radii and $C=1/2$ otherwise. Use also both strengthened lower bounds at the end of that argument. Always use at least $1/4$. For each class pair lower-bound angular distance by applying the cosine law at the four corners of the radius box with the resulting fixed lower gap bound. This suffices because the cosine in either positive radius has the form $ar+b/r$ with $a>0$, having no interior maximum. Round the angular distance down to obtain a positive lower bound $d_{ij}$ on the difference of the bin indices.

For each class $j$, let $F_j(k)$ be the maximum possible sum of charges ending in class $j$ through the first $k$ bins under just these consecutive spacing constraints. Start with zero, allowing empty paths. Carry over the old maximum and, if a positive charge $b_j(k)$ for class $j$ occurs in bin $k-1$, also allow
$$
 b_j(k)+\max_i F_i(\max(0,k-d_{ij})).
$$
The recurrence bounds all actual lists by induction, even when skipping zero-charge entries since all pairwise spacing constraints are available. The final maximum bounds the entire extra loss. The code only tries preceding classes seen with a positive charge. It also skips initial and final bins where the angular test excludes all short radii and the containment test for $x=1$ already puts every remaining cap inside the corresponding anchor cap.

## Directed arithmetic and replay

Run `../../../venv/bin/python -B run.py 49400000 9011 200000 4096 4506` from this directory. The [driver](run.py) uses the [Arb tables](near.py), NumPy and a C++17 compiler. The [log](near.log) records the subdivision result.

* The starting radii cover $4096\le Kg\le4506$, $g\le t$, $K(g+t)\le9011$. Start the smaller angle between 341 and 512 units. Tighten the radii using the largest possible angle and squared gap at least one, rounding lower endpoints down. Tighten the angular lower bound using both the upper radii and the maximum allowed radius sum with the smallest allowed $g$. If the two radii are $g,t$ then the latter is valid because the cosine upper bound $( (g+t)^2-1)/(2gt)-1$ is maximized at the smallest $g$ for a fixed sum with $g\le t$, and then increases with the sum.
* The two sector angle lower bounds sum to one turn minus the width of the angular box. Add the latter width times the smaller $D^2/2$ to the two sector bounds. Try all choices of the two truncation radii until one certifies the box. Otherwise bisect an interval, using a factor of 14 for the angular width against the radial widths. Termination by an unresolved grid cell or the subdivision cap counts as failure.
* The length denominator is $K$ and squared bounds use $K^2$. The envelope rounds $U,V$ up to denominator 512, then uses denominator 1024 to evaluate vertices and rational crossing points, rounding the final minimum down. The pair of integer table indices is encoded as $8192i+j$, injective since both are in $[-2048,2048]$. The geometric bounds use integer comparisons and divisions directed outward, with integer square roots verified by squaring. For the clip comparisons compare $4D^2\cos\theta-xg$ against $\pm\sqrt{(4D^2-x^2)(4D^2-g^2)}$. At a branch ambiguity the lower bound zero is always safe. The sector and cap tables are rounded up and the cosine table down at scale $10^8$. Subtract or add one unit to get opposite endpoints, as [checked when building the tables](directed.py). Sines come from quarter-turn shifts. The signed wedge numerator uses an upper cosine and the denominator uses an upper sine if the resulting numerator is positive, lower sine otherwise.
* Products in the envelope fit signed 64 bits. In its notation $F=1024$, all vertex entries are at most 512, affine values have magnitude below 8192, crossing weights have magnitude below 16384, and the scaled products are below $10^{17}$. For the clip squaring and scaled signed division use 128-bit intermediates. Other scalar products are below $10^{18}$. Path sums fit signed 32 bits since the spacing and cap size permit fewer than 20 positive entries each of area below one.
