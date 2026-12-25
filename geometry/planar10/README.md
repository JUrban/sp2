# Voronoi area for D8 periods over a plane

Take separation $\sqrt2$ and a fixed $D_8$ period lattice in an eight-dimensional subspace of a ten-dimensional packing. Each coset projects to a point of the orthogonal plane. Offsets in the torus are arbitrary and a point can occur twice.

**Theorem.** The upper number density in ten dimensions is at most $125/98=1.27551\ldots$. If distinct projected positions have separation at least $1/5$, the upper bound is $5/4$, even with a mixture of single and double positions. Thus in the latter class one cannot beat the [known ten-dimensional construction](https://cohn.mit.edu/sphere-packing/) in this normalization. No sharpness is asserted.

Only the following consequence of [the torus argument](../../local/d7-d8-arbitrary-shift-upper-bounds.md) is needed. If all three distances in a projected triple of occurrences are less than one, their squares sum to at least two. This also shows that each bounded region has finitely many occurrences, by covering it with small disks.

## Double positions

A double position excludes other positions within distance strictly below one, by the triple condition. Count surrounding positions at distance below $s=26/25$. There are at most 12. Otherwise three lie in a sector of angle $4\pi/13$ by averaging the spans of two successive angular gaps. A squared distance at angle $t$ in this annulus is bounded above by $(s-1)^2+4s^2\sin^2(t/2)$. In the sector this is below one. Moreover, if the two successive angles are $t,u$, then $\sin^2(t/2)+\sin^2(u/2)\le\sin^2((t+u)/2)$ by the addition formula, since $t+u<\pi$. Thus the three squares sum to at most
$$
 3(s-1)^2+8s^2\sin^2(2\pi/13)<2 ,
$$
a contradiction.

In a disk of radius $s/2$, the area removed by an individual Voronoi inequality at distance $x\le s$ is
$$
 C_s(x)=\frac{s^2}{4}\big(\arccos(x/s)-(x/s)\sqrt{1-(x/s)^2}\big).
$$
Hence a double position has truncated area at least $\pi s^2/4-12C_s(1)>0.8036$.

## Single positions

If the nearest other position is at distance at least $3/4$, use the inscribed disk of radius $3/8$, of area above $0.4$. Otherwise put the nearest distance in a closed interval $[h,u]$ of the table below, and use the indicated $s$ for truncation. Orient this first neighbor at angle zero. Its charge is at most $C_s(h)$. Only neighbors of distance below $s<1$ need be considered further.

For two such neighbors of radii $x,y$ and mutual distance $d$, the triple condition yields
$$
 d^2\ge\min(1,2-x^2-y^2).
$$
In particular $x+y\ge1$ and the smaller angular separation is at least
$$
 \gamma(x,y)=\arccos\left(\frac{x^2+y^2-\min(1,2-x^2-y^2)}{2xy}\right).
$$
The argument of the arccosine is increasing in each coordinate for $0<x,y<1$ on both branches. Thus upper radii give a rigorous lower bound on the angle. If their sum is at most one, impossibility or equality permits the bound $\pi$.

All remaining neighbors have radii in $[\max(h,1-u),s]$. Split this interval into $n$ equal closed classes with lower and upper endpoints $l_i,r_i$. Assign every such neighbor the cost $c_i=\lceil 10^9 C_s(l_i)\rceil$. With $N=720$ angular bins, assign a bearing $\phi$ to bin $\lfloor N\phi/(2\pi)\rfloor$. Write $d_{ij}$ for a rounded-down integer lower bound on $N\gamma(r_i,r_j)/(2\pi)$ and $e_i$ for the corresponding bound using $u$ in place of $r_j$. All are positive. Consecutive neighbors in increasing bearing have bin difference at least $d_{ij}$, since flooring both endpoints decreases the number of bins by less than one. Every bin $k$ used by a neighbor of class $i$ must have $e_i\le k\le N-e_i$.

Let $F_i(k)$ upper bound the largest total cost of an admissible sequence ending in class $i$ at a bin at most $k$, allowing an empty sequence. Start at zero for $k\le0$. For $1\le k<N$ take the maximum of $F_i(k-1)$ and, if $e_i\le k\le N-e_i$,
$$
 c_i+\max_j F_j(k-d_{ij}).
$$
The bound follows by induction after removing the last neighbor. The test only enforces consecutive constraints and the comparisons with the first neighbor, which suffices for an upper bound. Even when caps overlap, subtracting total cost gives a lower bound for area.

| Nearest gap range | Interval width | $s$ | $n$ | Certified area per position |
|---|---|---|---:|---:|
| $[0,0.04]$ | $1/1000$ | $1-u/5$ | 50 | 0.392212958 |
| $[0.04,0.2]$ | $1/250$ | $1-u/5$ | 50 | 0.392522017 |
| $[0.2,0.75]$ | $1/200$ | $97/100$ | 44 | 0.400341549 |

Run **python geometry/planar10/check.py**. The script uses Arb enclosures for rounding angular and area bounds outwards. All table entries use integer accumulation, with a checked signed 64-bit range. See the [replay](replay.log).

Truncated cells of distinct positions are disjoint up to boundaries and lie in a fixed enlargement of a counting square. The area per occurrence is at least $0.392$ in general, and $0.4$ under the extra gap assumption. Multiplying the resulting planar number bounds by $1/2$ for the fiber covolume gives the theorem by uniform cube counts.
