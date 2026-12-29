# Eight missing incidences

29 December, 08:31 UTC. Work following the [contact proof](plan.md). The bound of 4320 and moment identities below have short proofs. The one-missing-contact question is under investigation.

Take a star of $4320-h$ contacts in $G$. In the 4320 contacts of $L$, let $M$ be the missing set. Let $X$ be the contacts outside $L$. Join $p\in M$ to $q\in X$ for $p\cdot q=3$. The neighbors of $q$ have the form $q-v_j$ where the eight $v_j$ are orthogonal roots in one frame, summing to $2q$. For $p\in M$ put
$$
 d_p=8-k_p,\qquad e_p=6p-\sum_{q\sim p} q.
$$
Here $k_p$ counts its neighbors. The [first proof](plan.md) gives $\sum d_p=8h$. We have
$$
 e_p\cdot p=3d_p,\quad
 \left|e_p-\tfrac34d_pp\right|^2\le d_p(8-d_p)/4,\quad
 |e_p|\le\sqrt{2d_p(d_p+1)}\le2d_p .
$$
In particular $e_p=0$ at $d_p=0$. At $d_p=1$ the seven displacements $v=q-p$ are orthogonal and $-2p-\sum v$ is an eighth orthogonal root. Indeed it is in $G$, has product $-1$ with $p$ and squared norm at most two by nonpositivity, so equality and orthogonality hold. In that case $e_p$ itself is an external contact candidate.

Put $S=\sum_M p-\sum_X q$ and $\Delta=\sum_M pp^t-\sum_X qq^t$. Summing the equations at $p$ and at $q$ gives
$$
 14S=\sum_{p\in M}(d_pp+e_p),\qquad 6\Delta=\sum_{p\in M}p e_p^t.
$$
Here $\sum_{p\sim q}p=6q$. At $h=0$ this proves the star has zero sum and covariance sum $1080 I$. At $h=1$, $S\in G$, $|S|\le16/7$, $\Tr\Delta=4$, $\Delta z\in G$ and $z^t\Delta z\equiv S\cdot z\bmod 2$ for all $z\in L$.

## Parity on labels

Label $p$ by $\bar p\in L/2G$. For each $q$ its eight neighbors have labels forming a three-dimensional affine space avoiding zero. To see this, orient the singular label of $q$ as the frame of signed coordinate vectors scaled by $\sqrt2$. Then $\sqrt2 G$ becomes the usual $L$ and $\sqrt2 L$ becomes $2G$. Since $2q$ belongs to the original $L$ the scaled $q$ has affine parity. More explicitly, its label in the scaled coordinates is represented by $2e_i$ modulo $2G$, so it has integer coordinates with affine parity and sum two modulo four. Its squared norm is eight. It cannot have just two entries of magnitude two. It has eight signs on an affine hyperplane. Each neighbor changes one sign. In $2G/2L$, changing two signs is determined by the binary sum of their positions. The eight labels therefore form a flat.

For $h=1$ the eight labels repeated with multiplicities $d_p$ have the property that every binary linear functional is nonzero a multiple of four times. This follows by subtraction of the eight-label neighborhoods. Also the labels are nonzero. The evaluations form a doubly even binary code of length eight. Thus the labels are a whole affine flat of dimension $r\in\{0,1,2,3\}$, repeated $8/2^r$ times. Indeed averaging the number of ones over all functionals gives four, so there is an all-ones word. The only other possible weights are zero and four, and Fourier inversion gives uniformity on the affine span. The all-ones word ensures this span misses zero.

For every binary polynomial $f$ of degree at most two on labels we also have
$$
             \sum e_p f(\bar p)\in 2G .
$$
Use representatives zero and one. The term $6p$ vanishes modulo $2G$ and the coefficient on each selected $q$ is even by the three-flat property.
## Eight labels

Now all eight values $d_p$ equal one on their support. The quadratic polynomials on a binary affine three-space include indicators of arbitrary pairs, since each pair is a line. Thus all eight $e_p$ are congruent modulo $2G$. Two such vectors of norm two must be equal, opposite or orthogonal since the sum and difference, if nonzero, have squared norm at least eight.

Take a representative $q$ of a direction among them. By $6\Delta q\in 3G$ and $e_p\cdot q\in\{0,4,-4\}$ we have
$$
          \sum_{e_p=\pm q}\pm p\in3G\cap L=3L
$$
using matching signs. This sum is nonzero by its product with $q$. If $k$ terms occur its squared norm is at most $2k(k+1)$ since distinct terms have product at most two. Hence $k\ge4$. For $k=4$ the third of the sum would be of squared norm four in $L$, with product four with $q$, impossible since $q\notin L$. Therefore there is only one direction.

The eight $p$ are then all the neighbors $p_j=q-v_j$ of $q$ in $L$ with some signs $\epsilon_j$. Distinct labels force one choice from each opposite pair. Thus
$$
 196 |S|^2=\left|\sum_j\epsilon_j(2q-v_j)\right|^2=12\left(\sum_j\epsilon_j\right)^2+16.
$$
Only eight identical signs give divisibility by 196. So $S$ is an external candidate and $\Delta=SS^t$. The eight missing slots are precisely those of $S$. To add $S$ to the packing one must still check its distances to all chosen contacts. The incidence condition alone does not immediately exclude a pair of squared distance three with no shared neighbor.

## One label

All deficit positions are on one set of orthogonal axes with both signs. Combine each opposite pair, writing $d=d_p+d_{-p}$ and $E=e_p-e_{-p}$ with missing terms set to zero. Then $6\Delta p=4E$ and $E/3\in G$. Put $z=E/3$. The norm and projection estimates above give
$$
        z\cdot p=d,\quad d^2/4\le |z|^2\le(2d^2+4d)/9 .
$$
For $d=1,2$ this contradicts the minimum of $G$. For $d=3$ we need $|z|^2=3$ and $|z-p|^2=1$, again impossible. Thus either one axis has $d=8$ or two have $d=4$. For $d=8$ we must have $z=2p$, and for $d=4$ we need $z=p$, since otherwise the corresponding squared difference would be one.

Two axes $p,r$ give $\Delta=(pp^t+rr^t)/2$. For $l\in L$, its quadratic value is congruent to $p\cdot l$ modulo two since $(p\pm r)/2\in G$. Hence $S\equiv p\bmod 2G$ and $|S|\ge 2$. But the vector formula bounds
$$
       |S|\le\frac{\sqrt{128}}8+\frac{4\sqrt3}{14}<2
$$
using the triangle inequality for the four errors and concavity of $\sqrt{d(8-d)}$. Contradiction.

For one axis with $d=8$, $\Delta=pp^t$ and $S\equiv p\bmod 2G$. Its projection satisfies $S\cdot p=d_p-4$, and its squared component off that axis is at most $d_p(8-d_p)/196$. Integrality of $|S|^2$ implies the projection product is even and the orthogonal component zero. Thus $S=\pm p$ and both cannot occur as deficit sites. This missing contact of $L$ can be inserted since $k_S=0$.

## Remaining

Need the cases of two and four labels. A useful further congruence is to regard $6\Delta=\sum p e_p^t$ modulo three, using the duality of $L$ and $G$. In the four-label case the multiplicity two at a label cannot be concentrated at one $p$. That would give $e_p\in2G$ but $0<|p-e_p/2|^2\le1$. Thus each such label has two distinct positions. If orthogonal, their associated $e$ vectors are orthogonal too. If opposite, their $e$ vectors are opposite. Use reduction of small ternary relations between the $p$'s and $e$'s.
## A shorter route through the determinant

08:34 UTC. A new argument should handle **all** label cases at once, with no codes on labels.

By the two identities, $\mathrm{tr}\Delta=4$, the nuclear norm is at most $16/3$ and the negative trace at most $2/3$. Its image has dimension at most eight. In a basis matrix $B$ of the lattice $G$ on that image, $\Delta=B K B^t$ with $K$ symmetric integral. Indeed extend the primitive basis to $G$ and use the dual basis in $L$. Thus the absolute product of nonzero eigenvalues is at least the determinant $D$ of the Gram matrix $B^t B$.

* Rank three gives $D\ge4$. For minimum squared length at least three, the ball volume argument suffices. For a root, project orthogonally to it and reduce the coefficient into $[-1/2,1/2]$. The minimum square in the projection is at least $3/2$ and if larger it is at least $15/8$ by half-integrality. Use the elementary planar bound in the latter case. Otherwise a pair of roots generates a triangular plane lattice of determinant three, whose covering radius squared is $2/3$, giving the result. Three positive eigenvalues have product at most $(4/3)^3$. With one negative take $(2/3)(7/3)^2<4$, with two take $(1/3)^2(14/3)$.
* For ranks four to eight use the elementary packing estimate $D\ge(\pi^{r/2}/\Gamma(2+r/2))^2$ by summing $(1-|x|^2)_+$ on the lattice. For rank four the right side is about 2.71, exceeding $(2/3)(14/9)^3$ even with a negative eigenvalue. Check ranks four to eight with the separate trace budgets.
* In rank two the determinant is at least three. In the positive case $K$ is positive unimodular, hence congruent to the identity by elementary reduction. Thus $\Delta=aa^t+bb^t$ with $a,b$ roots. In the indefinite case the determinant is at most $(2/3)(14/3)$, so exactly three by quarter integrality. The plane basis can be a pair of roots with product one. $K$ has determinant $-1$ and its three entries sum to two. The six triples $(r,s,t)$ with $rt-s^2=-1$ and $r+s+t=2$ are $(0,-1,3),(0,1,1),(1,-2,3)$ and their reversals.
* The vector formula gives $S\in G$, $|S|\le16/7$. If $|S|^2=5$ the product with the right side is too small using $p\cdot S\le3$ and $|e_p|\le2d_p$. For $|S|^2=3$ we have $p\cdot S\le2$. At $d_p=1$ the $e_p$ are norm-four candidates with $e_p\cdot S\le5/2$. For larger $d_p$ use $|e_p|\le\sqrt3 d_p$. Again too small. When $|S|^2=4$ either $S\in L$, forcing one missing position $p=S$, or every $p\cdot S=3$ and $e_p=d_p S$. This gives exactly the eight slots for $S$. Only $|S|^2=0,2$ need exclusion.
* For any root $z$, $|p\cdot z|\le2$ and $|e_p\cdot z|\le 9d_p/4$ by $2\sqrt{d_p(d_p+1)}<2d_p+1$ and half-integrality, with the direct bound two at $d_p=1$. So $z^t\Delta z\le6$. For $z=S$ a root, equality would need all nonzero $d_p=2$, $p\cdot S=\pm2$ and $e_p\cdot S=\pm4.5$ with matching signs. Four terms of $\pm8.5$ cannot sum to $28$.
* In rank one write $\Delta=k aa^t$. Either $k=2$ contradicting the root bound or $k=1$ and $S\equiv a\bmod 2G$ has squared norm at least four. In positive rank two, $S\equiv a+b\bmod 2G$. For shorter $S$ the smaller of $a\pm b$ must be $\pm S$ by the parallelogram identity. Then $S$ is a root and $\Delta[S]=6$, already excluded. In indefinite rank two, $S\equiv ra+tb\bmod 2G$ with $a\cdot b=1$. In each of the six cases this is the class of a root on which $\Delta$ takes value eight. Check the calculation.
* The remaining issue is actual separation of the one reconstructed external contact from the others. At distance squared three it may have no shared neighbor in $L$. Do not assert this part before further work.
