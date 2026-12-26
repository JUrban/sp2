# An unconditional estimate for independently rotated planar D7 layers

Take arbitrary complete $D_7$ layers over the plane in nine dimensions at separation $\sqrt2$, allowing independent rotations and shifts. We prove that **every projected ordinary Voronoi cell truncated at radius $1/2$ has area at least $0.464682$**. Hence the upper number density is at most $250000/232341<1.0761$, by the square and cube count in [the local theorem](README.md) with multiplicity one and layer covolume two. This improves the [disk bound](../../local/d7-d8-arbitrary-shift-upper-bounds.md). The sharp goal is one, and [the seven-site example](README.md) shows that the individual-cell method cannot attain it.

## Nearest pair and the remaining neighbors

Fix a point $p$ and a nearest neighbor $q$, distance $g$. If $g\ge1/\sqrt2$ or there is no other point, the [two-neighbor proof](../../geometry/planar9.md) already gives a truncated area of at least $1/2$ at this individual site. Otherwise $1/2\le g<1/\sqrt2$ by the covering radius.

Two layers at projected distance below $1/\sqrt2$ have identical translation lattice. Indeed, apply the averaging argument of [the D8 orientation test](../../geometry/rotated-d8.md) to seven coordinates. If the frames differ modulo signed permutations, at least two rows vary. Pull their two squares out of the rounding bound, with each mean at most $1/8$ as there. Correct parity among the other five coordinates, of maximum rounding error $m$, at total cost for those coordinates at most $5m^2+1-2m\le5/4$. Thus squared internal separation is at most $3/2$, a contradiction.

Work in the common frame of $p,q$. For any other neighbor $z$ with projected radius $r<1$, choose one arbitrary internal point of its layer. Take $g\le u$, $r\le x\le1$. The sum of the seven absolute rounding errors of that point relative to the shift at $q$ is at most
$$ S=\min(2,2u^2+2x^2-1). $$
In fact the corresponding sums for $p,q$ and $p,z$ are at least $4-2g^2$ and $4-2r^2$ by [the rounding estimate](../../geometry/weak-triples.md), using the full lattice at $p$. All three sums together are at most seven by the circle triangle inequality. Here $g^2<1/2$ gives the extra bound two.

Classify $z$ by rounding relative to $q$. Write $m$ for the largest absolute error and $w$ for the Euclidean norm of the error. Thus $w^2\le Sm$ and $w\le1$.

* For even rounded sum the projected squared gap to $q$ is at least $2-S/2$, by $m\le1/2$.
* For odd sum, take a bin $a\le w\le b$. Then $m\ge M=\max(0.377a,a^2/S)$ since $7(0.377)^2<1$. Drop impossible bins with $M>1/2$ or $a>S$. Parity correction at a maximum error gives projected squared gap to $q$ at least $1+2m-w^2\ge1+(2-S)M$.

For two odd neighbors with norm bin upper bounds $b,b'$ and radius upper bounds $x,y$, if $\min(x,y)<1/\sqrt2$ their squared projected distance is at least
$$ D=2-(b+b')^2. $$
Indeed one of the layers has the common translation lattice, and the difference of the rounded vectors lies in $D_7$. Translate the point in that layer by the difference to obtain internal distance at most $b+b'$. Mark odd neighbors with $x^2+b^2<1/2$. There is at most one marked neighbor, because two would require $(x+y)^2+(b+b')^2\ge2$, contradicting the triangle inequality in the plane of the two bounds.


## Finite angular check

Measure angle at $p$ from $q$. Given upper radii $x,y$ and squared separation lower bound $d$, use
$$ A(x,y,d)=\arccos((x^2+y^2-d)/(2xy)). $$
For tests against $q$ the lower bound above is at least one, so increasing either radius up to the chosen upper endpoints only decreases the angular bound. For tests between neighbors use
$$ d=\max\{D,\min(1,5/2-x^2-y^2)\}, $$
omitting $D$ when inapplicable. The second term follows from the [three-layer lemma](../../geometry/weak-triples.md). The angle is again nonincreasing with the radii. Indeed the cosine expression for that second term increases in each radius by differentiation. For fixed $D$ the same holds whenever $x^2+D\ge y^2$ and $y^2+D\ge x^2$. If $D<1$ and active, both squared radii exceed $1/2$ and $D\ge1/2$, which suffices. If $d>(x+y)^2$ the pair is impossible.

Run [verify.py](verify.py) with Python, python-flint, NumPy and a C++17 compiler. The script compiles [path.cpp](path.cpp) in temporary storage. Use bins of width $1/B$ for $g$ and all $r\in[g,1)$, with $B=320$, and norm levels as listed in the script. The nearest neighbor radius bin has index $h=\lfloor Bg\rfloor$. A class $i$ specifies a radius bin and rounding data. Divide a full turn into $N=1000$ angular bins. Round down each lower angle in bin units, writing $e_i$ for the comparison against $q$ and $d_{ij}$ for comparisons among the other neighbors. An impossible angle is encoded by $N$. Taking integer parts of bearings, each class $i$ occurs only at bins $e_i\le k\le N-e_i$, and consecutive classes $j,i$ differ by at least $d_{ij}$. All these steps are positive.

At radius bin lower endpoint $l$, charge
$$ c_i=\left\lceil10^6(\arccos l-l\sqrt{1-l^2})/4\right\rceil, $$
an upper bound in millionths on area removed by the bisector from the disk of radius $1/2$. For a sequence ending in class $i$ at bin at most $k$, store maximum cost with either zero or at most one mark permitted. Start with zero everywhere for $k\le0$, and permit empty sequences throughout. At each step carry the previous value for $k-1$, or append an allowed occurrence at $k$, adding $c_i$ to the maximum over preceding classes $j$ at bin at most $k-d_{ij}$ with the mark budget reduced accordingly. This bounds all actual costs by induction. All angular and area rounding uses Arb. The integer recurrence uses signed 32-bit arithmetic with costs bounded by $N\max c_i$ and array indices by $(N+1)$ times the number of classes.

Subtract the final maximum for one mark and the separate nearest charge from $\lfloor10^6\pi/4\rfloor$. The [replay](replay.log) gives a minimum of 464682 millionths. This finishes the bound.
