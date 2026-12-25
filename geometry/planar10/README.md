# A strict exclusion for D8 layers over a plane in dimension ten

**Theorem.** Take separation $\sqrt2$ and an orthogonal splitting into dimensions two and eight. Consider disjoint layers, each a full isometric copy of $D_8$ in a slice over one point of the plane. Allow any rotations and translations within the slices, and multiple layers in a slice. The upper number density in ten dimensions is at most
$$
 \frac{5000}{4003}=1.249063\ldots<\frac54.
$$
This includes every packing with fixed $D_8$ periods. Even with arbitrary orientations this family cannot attain the [known unrestricted construction](https://cohn.mit.edu/sphere-packing/) of center density $5/128$, or number density $5/4$. We do not know the sharp bound for the family.

We prove an area allocation of at least $0.4003$ per layer in the projected plane. The proof uses the [three-layer lemma](../weak-triples.md). Whenever all three distances in a projected triple of occurrences are less than one, their squares sum to at least two. This implies local finiteness by covering bounded regions with small disks. In particular a site can occur at most twice. For radius $s/2$ the area cut out of a disk by a half-plane at distance $x/2$ from the center, $0\le x\le s$, is
$$
 C_s(x)=\frac{s^2}{4}\big(\arccos(x/s)-(x/s)\sqrt{1-(x/s)^2}\big).
$$

## 1. Treat close pairs jointly

Pair all occurrences whose projected distance $g$ is at most $H=1/20$. These pairs are disjoint by the triple condition. For each pair $p,q$, center a disk of radius $s/2$ with $s=1.033$ at the midpoint, taken as the origin. Keep the part belonging to either planar Voronoi cell. This convention covers $g=0$ as well.

For another occurrence $z$, let $D=|z|$ and $a\le b$ be its two distances to $p,q$. Then $D^2=(a^2+b^2)/2-g^2/4$. If $b\ge1$ then $D\ge1-g/2$. Otherwise $a^2+b^2\ge2-g^2$ so $D^2\ge1-3g^2/4$. Thus $D\ge0.975$ in both cases. To remove an interior point $x$ from the disk on account of $z$, the point must be closer to $z$ than to both $p,q$. Averaging these two comparisons gives $2x\cdot z>D^2-g^2/4$. Hence $D-g^2/(4D)<s$ and $D<1.034$.

There are at most twelve occurrences in this annulus. Otherwise three lie in a sector of angle $4\pi/13$ by averaging the spans of two successive angular gaps. A squared distance at angle $t$ in the annulus $[A,B]=[0.975,1.034]$ is bounded above by $(B-A)^2+4B^2\sin^2(t/2)$, below one for the entire sector. For successive angles $t,u$ the addition formula gives $\sin^2(t/2)+\sin^2(u/2)\le\sin^2((t+u)/2)$ since $t+u<\pi$. Thus the three squares sum to at most
$$
 3(B-A)^2+8B^2\sin^2(2\pi/13)<2,
$$
a contradiction.

The bisector with the nearer member of the pair is at distance
$$
 \frac{D^2-g^2/4}{2a}=\frac{a^2+b^2-g^2}{4a}
$$
from the origin. For $b\ge1$ this is at least $\sqrt{1-g^2}/2$. For $b<1$ use $a^2+b^2\ge\max(2a^2,2-g^2)$. The resulting bound is minimized when $a=\sqrt{1-g^2/2}$ and gives $(1-g^2)/(2\sqrt{1-g^2/2})$. Both bounds are at least $v/2$ with $v=0.99812$. Consequently the pair's retained area is at least $\pi s^2/4-12C_s(v)\ge0.800826728$.

## 2. A stronger condition on some neighbors of an unpaired occurrence

Write $p$ for an unpaired occurrence and $q$ for its nearest neighbor at projected distance $g$. Consider here $g\in[h,u]\subset[0.05,0.2]$. By the [common orientation criterion](../rotated-d8.md), these two layers are translates of the same lattice. Use its coordinates, taking their shifts to be $0,w+\delta$, where $w$ is coordinatewise half-integral (each entry in $\mathbb Z+1/2$) chosen nearest to the second shift. Set $L=\|\delta\|_1$. With $d$ denoting distance to $D_8$, the [rounding inequality](../weak-triples.md) gives
$$
 2-g^2\le d(w+\delta)^2\le (4-L)/2 .
$$
Thus $L\le2u^2$. Rounding and possibly changing parity in the coordinate with smallest absolute $\delta_i$ also gives
$$
 2-u^2\le2-L+\|\delta\|^2+2\min_i|\delta_i|\le2-3L/4+L^2 .
$$
Since $L\le0.08$ this implies $\|\delta\|\le L\le\eta=(3/4-\sqrt{9/16-4u^2})/2$.

Let $z$ be another occurrence, at projected distances $x<1$ from $p$ and $y$ from $q$. We may **mark** it if, for some $\epsilon$,
$$
 \max(0,y^2-1)\le\epsilon<1/8,\qquad
 (\sqrt{2-x^2}-\eta)^2>2-4r-\epsilon,\qquad
 r=\frac{1+\sqrt{1-8\epsilon}}8. \tag{1}
$$
Any two marked occurrences have projected squared distance at least $3/2$.

To prove this take an arbitrary internal point of the layer at $z$ and subtract the shift of $q$, obtaining $t$. Both near layers contain full cosets, so
$$
 d(t)^2\ge1-\epsilon,\qquad d(t+w)^2\ge(\sqrt{2-x^2}-\eta)^2.
$$
Let $a_i$ be the absolute rounding errors of $t$, and put $l=\min a_i$, $m=\max a_i$, $Q=\sum a_i^2$, $S=\sum a_i$. Rounding the two vectors gives
$$
 d(t)^2\le Q+1-2m,\qquad d(t+w)^2\le2-S+Q+2l.
$$
In particular $8m^2\ge Q\ge2m-\epsilon$, so either $m<1/8$ or $m\ge r$.

Suppose $m\ge r$. Since $a_i^2\le(m+l)a_i-ml$, we have
$$
 d(t+w)^2\le 2+Q+2l-\frac{Q+8ml}{m+l}.
$$
The right side is convex in $l$ because $Q\le8m^2$. At the endpoints of $[0,\sqrt{Q/8}]$ we get the following bounds.

* At zero the expression is $2-(1/m-1)Q\le2m+(1/m-1)\epsilon$. The latter is convex in $m\in[r,1/2]$. Its endpoint values are $2-6r-\epsilon$ and $1+\epsilon$, both at most $2-4r-\epsilon$ since $\epsilon=2r-8r^2$.
* At $\sqrt{Q/8}$ the expression is $2-6\sqrt{Q/8}+Q$, convex in $Q\in[8r^2,2]$. Its endpoint values are $2-4r-\epsilon$ and $1$.

This contradicts (1). Hence $m<1/8$ and $Q<1/8$. The nearest integer vector is odd, since an even sum would give $d(t)^2\le Q$.

The conclusion holds for **every** internal point at $z$. Its coordinate residues relative to the shift at $q$ are confined to arcs of length $1/4$. A translate of a nontrivial circle subgroup cannot fit in such an arc, so every coordinate projection of the translation lattice is integral. By the dual argument in the [orientation criterion](../rotated-d8.md), the layer therefore has the same lattice as $p,q$. Any two marked layers differ modulo that lattice by a vector of length at most $2\sqrt{1/8}$, since odd integer vectors are all congruent modulo $D_8$. This proves their projected squared separation $3/2$ and hence angular separation at $p$ at least $\arccos(1/4)$, by the cosine rule with both radii at most one.

## 3. Bound the total area cut from an unpaired cell

If there is no other position or the nearest is at distance at least $3/4$, use the inscribed disk of radius $3/8$, of area above $0.4003$. Otherwise put the nearest distance in a closed interval $[h,u]$ of the table below, and use the indicated $s$ for truncation. Orient this first neighbor at angle zero. Its charge is at most $C_s(h)$. Only neighbors of distance below $s<1$ need be considered further.

For two such neighbors of radii $x,y$ and mutual distance $d$, the triple condition yields
$$
 d^2\ge\min(1,2-x^2-y^2).
$$
In particular $x+y\ge1$ and the smaller angular separation is at least
$$
 \gamma(x,y)=\arccos\left(\frac{x^2+y^2-\min(1,2-x^2-y^2)}{2xy}\right).
$$
The argument of the arccosine is increasing in each coordinate for $0<x,y<1$ on both branches. Thus upper radii give a rigorous lower bound on the angle. If their sum is at most one, impossibility or equality permits the bound $\pi$.

All remaining neighbors have radii in $[\max(h,1-u),s]$. Split this interval into $n$ equal closed classes with lower and upper endpoints $l_i,r_i$. Assign every such neighbor the cost $c_i=\lceil 10^9 C_s(l_i)\rceil$. With $N$ angular bins, assign a bearing $\phi$ to bin $\lfloor N\phi/(2\pi)\rfloor$. Write $d_{ij}$ for a rounded-down integer lower bound on $N\gamma(r_i,r_j)/(2\pi)$ and $e_i$ for the corresponding bound using $u$ in place of $r_j$. All are positive. Consecutive neighbors in increasing bearing have bin difference at least $d_{ij}$, since flooring both endpoints decreases the number of bins by less than one. Every bin $k$ used by a neighbor of class $i$ must have $e_i\le k\le N-e_i$.

For $u\le1/5$, set $K$ equal to a rounded-down bound for $N\arccos(1/4)/(2\pi)$. For class $i$ and bin $k$, use (1) with $x=r_i$ and a rounded-up value of
$$
 \max\left(0,\max_{a\in\{h,u\}}\bigl(r_i^2+a^2-2ar_i c-1\bigr)\right),
 \quad c=\cos\left(\min\left(\pi,(\min(k,N-k)+1)2\pi/N\right)\right)
$$
as $\epsilon$. This bounds the required excess for the whole box by the cosine rule, convexity in $g$, and monotonicity in the neighbor radius, which is larger than $u$. If these tests certify (1), mark that box. Successive marked neighbors must differ by at least $K$ bins. For larger gaps take $K=0$ and use no marks.

Let $F_i(k,t)$ upper bound the largest total cost of an admissible sequence ending in class $i$ at a bin at most $k$, with last marked bin at most $k-t$, for $0\le t\le K$. Empty sequences are allowed. Start at zero for $k\le0$. For $1\le k<N$ take the maximum of the following applicable terms.

* Carry $F_i(k-1,\max(0,t-1))$.
* For $e_i\le k\le N-e_i$ and an unmarked box add the candidate
$$
 c_i+\max_j F_j(k-d_{ij},\max(0,t-d_{ij})).
$$
* For the same bin range and a marked box only $t=0$ admits a last point at $k$. Use the preceding expression with $K$ in place of $t$.

Removing the last neighbor proves the bound inductively. Dropping nonconsecutive constraints is harmless. Subtract the largest terminal cost divided by $10^9$ and the first charge from $\pi s^2/4$. Overlapping caps only weaken the resulting area bound.

| Nearest gap range | Interval width | $s$ | $n$ | $N$ | Area lower bound |
|---|---|---|---:|---:|---:|
| $[0.05,0.065]$ | $1/2000$ | 0.992 | 44 | 480 | 0.400668678 |
| $[0.065,0.1]$ | $1/1000$ | 0.988 | 36 | 400 | 0.401475690 |
| $[0.1,0.2]$ | $1/500$ | 0.978 | 34 | 360 | 0.403185267 |
| $[0.2,0.75]$ | $1/200$ | 0.970 | 44 | 720 | 0.400341549 |

Run **python geometry/planar10/check.py**. The script uses Arb enclosures for rounding angular and area bounds outwards. All table entries use integer accumulation, with a checked signed 64-bit range. The [marked recurrence](marked.cpp) is compiled with a C++17 compiler in a temporary directory. See the [replay](replay.log).

Truncated cells of distinct positions are disjoint up to boundaries and lie in a fixed enlargement of a counting square. For pairs crossing the boundary of the square count both members, enlarging by at most another $1/20$. Area per occurrence is at least $0.4003$. Every layer has covolume two and uniformly bounded fundamental tile diameter, so counting in aligned cubes gives the ten-dimensional upper number density $1/(2\cdot0.4003)$. Covering growing balls by such cubes and then increasing the cube side gives the same bound in balls.
