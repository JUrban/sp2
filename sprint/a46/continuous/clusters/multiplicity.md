# Multiplicity with one cluster per site

Use [the notation](README.md) and put $d=D^2$, $V=9/16$. A violating triple of retained sites $p,q,r$ above a point $z$ must belong to three distinct clusters. Call any such triple negative. All three of its $h$ values are between $1/2$ and one, with each pair summing to at least $3/2$. At least one of the distances to $z$ exceeds $D$ by the rule for the farthest site.

### Companions

For every member $p$ beyond $D$ use the site $s$ of its supporting short side. Write $x=|p-z|^2$, $v=|s-z|^2$, $X=|p-s|^2$. As in [the original projection estimate](../../hybrid/binary/multiplicity.md#sites-retained-above-radius-d), the projection of $s-p$ onto the ray towards $z$ is at least $X/\sqrt2$. Thus the angle $\angle pzs$ is at least $\pi/2$ and
$$
 d<x\le1/2,\qquad x\le v\le x+X(1-\sqrt{2x})\le d+T(1-\sqrt{2d})<V .
$$
The companions lie in the same clusters as the members they accompany, so all points are distinct.

Upper bounds on radii may be used for angular lower bounds. To see the only delicate case, suppose $q$ is an original site within $D$, compared to an original member or companion with gap bound $a$. The gap from $q$ to the original site in the third cluster has square at least $3/2-a$ by their negative triple. Thus $|q-z|\ge\sqrt{3/2-a}-R$, and
$$
 V-(\sqrt{3/2-a}-R)^2\le a\qquad (1/2\le a\le1).
$$
Check at $1/2$ and use monotonicity of the difference. All companion radii exceed $D$. For two original sites within $D$ the squared upper radius $d$ is already below the minimum squared gap.

### Two or three companions

In [the check](check.py) the lists of squared radius bounds are $(1/2,V,1/2,V,d)$ and $(1/2,V,1/2,V,1/2,V)$. A consecutive pair of indices $2i,2i+1$ belongs to a single cluster. Enumerate cyclic orders up to reversal and rotation. An adjacent same-cluster pair contributes at least $\pi/2$. A pair in distinct clusters contributes at least $G$ with its actual gap bound $h$. If two successive comparisons traverse three distinct clusters, their two $h$ values sum to at least $3/2$. These comparisons alone suffice to make the sum strictly larger than $2\pi$.

Here are details of the dynamic program in `multiple`. Cut the cyclic list at a vertex where the three clusters are not distinct, if one exists. Give each cross-cluster edge the index $j=0,\dots,n-1$ of a closed subinterval of $[1/2,1]$ of width $1/(2n)$, taking $n=128$. Use the lower endpoint in $G$. On successive comparisons through distinct clusters the two indices must sum to at least $n-2$. The code takes $\max(0,n-2-j)$ as the smallest previous index for current $j$, using a reversed array of suffix minima. This includes all boundary cases. Otherwise use the minimum over all indices. Same-cluster edges have the same cost for every dummy index. Omit the final relation back to the first comparison. The last row of minima is checked strictly above $2\pi$ in every entry.

### One companion

If $p,s$ are separated in cyclic order one other bearing lies on a shorter arc between them. The test `split` excludes this via
$$
 G(x,d,1/2)+G(v,d,1/2)>G(x,v,T).
$$
The right side is an upper bound on the shorter arc by $X<T$. Subdivide $d\le x\le1/2$ and $d\le v\le V$ with $v\ge x$, as in the original binary proof.

Otherwise name the order $p,s,q,r$ and put $a=h_{sq}$, $b=h_{pr}$, $c=h_{qr}$. Both $p,q,r$ and $s,q,r$ are negative. Thus
$$
 c\ge\max(3/2-a,\,3/2-b,\,5/2-a-b-S_{ps}/2).
$$
A short pair has odd rounding parity. Indeed if the nearest integer vector has even sum the internal square is at most $1/4$, so $X\ge7/4$. For odd rounding with maximum error $m$, the squared internal distance is at most $1-(2-S_{ps})m$, so $7(X-1)\ge S_{ps}(2-S_{ps})$. Hence $S_{ps}\le1/2$ can be improved to $1-\sqrt{1-7(X-1)}$ when $X\le1+3/28$.

The test `adjacent` subdivides the four ranges $x\in[d,1/2]$, $X\in[1,T]$, $a,b\in[1/2,1]$. It bounds $v$ above by the lower endpoint for $x$ and upper endpoint for $X$ in the companion estimate. Use upper endpoints of $a,b,X$ to lower-bound $c$, discarding impossible boxes. Check
$$
 \max(\pi/2,G(x,v,X))+G(v,d,a)+G(x,d,b)+G(d,d,c)>2\pi
$$
with upper radii and lower gap bounds throughout. This gives the remaining contradiction.
