# More missing sites in the sharp layer bounds

The [vacancy theorem](../a17/vacancies.md) for arbitrary orientations still holds with the following smaller constants. The retained fraction in each layer must have lower limit strictly greater than $K/(K+1)$ in common internal cubes. The same density and attainment results then hold, with the same external input in 20D. These are sufficient occupancy thresholds. All hypotheses on undeleted templates are unchanged, including the common frame restriction within each four-copy layer in dimension 13.

| Template | Squared covering bound | Earlier $K$ | New $K$ |
|---|---:|---:|---:|
| $E_8$ | 1 |16|9|
| $B_{12}$ | $3/2$ |257|161|
| Four $D_{13}$ copies | $7/4$ |993|336|
| Eight $D_{14}$ copies | $7/4$ |1397|736|
| $B_{15}$ | $7/4$ |1950|1696|
| $B_{16}$ | $3/2$ |752|676|
| $B_{20}$ | $7/4$ |10419|8265|

The count needed is the maximum population in an **open** ball of the indicated squared radius $R^2$, with centers from the particular second template. Indeed suppose projected positions are closer than $\sqrt{2-R^2}$. Every cross distance between retained sites in internal coordinates exceeds $R$ by a uniform positive margin. Translate the second template by a smaller amount to avoid all internal distances exactly $R$ between full templates. This excludes only countably many spheres in translation space and preserves the strict inequality on retained pairs. Every retained site of the translated second template now lies in the open radius-$R$ ball of some deleted site of the first by covering. One deleted site accounts for at most $K$ such sites. Both full templates have the same uniform density, with surface-order boundary counts. Enlarging internal cubes by a fixed strip and counting gives the contradiction in the original vacancy proof.

## Small balls

Assume separation $\sqrt2$ throughout. For an open ball of squared radius $t\le1$ in dimension $n$, at most $n+1$ points fit. With the center as origin, distinct points have strictly negative mutual inner products. Affine dependence would give the same convex combination on disjoint supports, whose mutual inner product is nonnegative. For $t<1$ we also have $m<1/(1-t)$ for a positive population $m$, since
$$
 m(m-1)\le\sum_{a<b}|x_a-x_b|^2
 =m\sum_a|x_a|^2-\left|\sum_a x_a\right|^2<m^2t.
$$
This proves the $E_8$ row. At $t=i/q<1$ the integer bound from the second inequality is $\lfloor(q-1)/(q-i)\rfloor$.

## Box computation

Run `bash sprint/a47/replay_layers.sh` from the repository root with C++17 and the project Python. See [the log](layers.log). These computations use integer or rational arithmetic.

For a box $\prod [k_i,k_i+w]/M$, bound the cost of a candidate site $p$ below by
$$
 c/M^2=\sum_i\max(0,k_i-Mp_i,Mp_i-k_i-w)^2/M^2 .
$$
Costs add by coordinates and words reaching the strict cutoff can be discarded. For a checkerboard $D_n$, integer translation, reflections and permutation take a target to sorted coordinates in $[0,1/2]$. The site constraint is now either parity of coordinate sum, so take the larger bound. It suffices to visit boxes with sorted lower endpoints, since rounding to box indices can preserve order also on boundaries. On subdivision the same convention applies inside each parent.

For a projected lattice scaled by $1/\sqrt d$ and total squared radius $i/q$, each such projected site contributes at most the fiber bound for the open ball of squared radius
$$
 (i-\lfloor qc/(dM^2)\rfloor)/q.
$$
The calculation needs no compatibility between the rotations or offsets of the different fibers.

**Four-dimensional projections.** [capacity.py](capacity.py) takes $M=48,w=1,q=64$ and projection $D_4/\sqrt d$ with $d=2,4$ respectively for $B_{12},B_{20}$. Candidate coordinates from $-2$ to 3 suffice since squared costs below 7 are required before scaling and the next possible distance in one coordinate is 3. Use the small-ball bounds up to $t=1$. Above 1, use the [spherical polynomial checker](../a17/check_vacancies.py) at $s=1-1/t$ in the fiber dimension. The proposed coefficients come from moment matrices, but each accepted bound is checked separately by the exact Gegenbauer expansion and floor test, with assertions enabled. Taking maxima over boxes gives 161 and 8265.

**Checkerboards in dimensions 13–16.** [checker.cpp](checker.cpp) takes $M=64$, subdividing dyadically from $w=32$ down to 1 if necessary. Only site coordinates $-1,0,1$ are needed. At $R^2=7/4$ this gives 84, 92, 106 per copy in dimensions 13, 14, 15. Multiply by 4, 8, 16 respectively.

For the 32-copy option in dimension 16, the [opposite pair theorem](../a17/covering.md) groups the copies into 16 pairs, each a checkerboard and another shifted by an all-half-odd vector. In coordinates as above the second target becomes $1/2-x_i$ on each axis after reflection, again with either parity. For sites with no $-1$ coordinate in their respective reduced systems, the two bounds add to at most 42 by the box computation.

If a site has a $-1$, changing that entry to $+1$ preserves parity and does not increase distance. Thus two sites $b\pm e_i$ are present. All intersite squared distances are strictly below 6, so a site in the other constituent would have to differ from both by $\pm1/2$ in each coordinate, impossible. Within the first constituent, maximum squared distance to $b\pm e_i$ is at most 4. Thus relative to $b$ the points have odd squared norm at most 3. They are axial unit vectors or signed triples on distinct axes. If both axial vectors occur on $m\ge1$ axes, all triples avoid these axes, and there are at most $16+m$ axial points. Two triples must have squared distance 2, since distance 4 together with an opposite axial pair gives a regular tetrahedron of squared circumradius $3/2$, impossible in the open ball by the same variance identity. Thus triples have inner product 2. Supports are distinct and intersect pairwise in two places. On $s=16-m$ axes there are at most $s$ such supports. Indeed for any two, either the family contains their common pair throughout, or a third missing that pair forces every support inside the four-element union. The bound also holds when $s\le3$. Hence at most 32 points occur in this case, and the total over all pairs is at most $16\cdot42=672$.

## The other $B_{16}$ option

Here the fibers are $E_8$ above $E_8/\sqrt2$. [eight.cpp](eight.cpp) takes $M=q=256$. It first bounds the open-ball populations of $E_8$ for all squared radii $i/256\le3/2$, using width 8 and sharpening with the small-ball estimates. It then uses these bounds on the projected lattice with $d=2$, subdividing from width 8 down to 1 as needed. The maximum outside the two neighborhoods below is 676.

For either search translate a nearest $E_8$ point to zero in unscaled coordinates, so the target has norm at most one. Among its images by root reflections and even signed permutations, maximize the first coordinate, then sort the remaining absolute values in descending order with negative sign possible only on the last coordinate. The isometries preserve $E_8$ by integrality and form a finite group since they permute the finite spanning root set. Thus
$$
 1\ge x_1\ge x_2\ge\cdots\ge x_7\ge|x_8|,\quad
 x_1+x_2\le1,\quad x_2+\cdots+x_7-x_8\le x_1.
$$
The latter inequalities use the root $e_1+e_2$ and reflection in $(-1,1^6,-1)/2$. For the partial search the sum from coordinate 2 through any coordinate up to 6 is at most $x_1$ since $x_7-x_8\ge0$. Search the absolute coordinates. The integral coset has even parity, and for the all-halves coset the integer parts have odd parity exactly when reflecting a negative last coordinate. The code allows odd parity unless the final inequality excludes that sign. Candidates $-2$ through 2, plus the coset shift, suffice for squared costs below 3.

**Near $e_1$.** Boxes wholly within unscaled distance $1/5$ of $e_1$ admit a direct estimate. The displacement in scaled coordinates has norm $r\le1/\sqrt{50}$. Relative to $e_1/\sqrt2$ the three contributing projected shells have squared distances $b=1/2,1,3/2$ and sizes $16,128,448$. These are the odd integral axial and triple vectors and the odd parity sign choices for halves, all scaled by $1/\sqrt2$. Shells with $b\ge2$ are out by the triangle inequality.

In each opposite pair one side has available squared radius at most $3/2-b$ and the other at most $3/2-(\sqrt b-r)^2$. For $b=1/2$ this gives $9+16$ per pair (use the checked $303/256$ bound), and for $b=3/2$ at most one per pair. For $b=1$ the first side gives at most one, the other at most four. To exceed two or three on that other side requires squared radius strictly above $2/3$ or $3/4$, so the absolute dot product of displacement with the unit line must exceed $1/12$ or $1/8$ respectively. The 64 unit lines have sum of outer products $8I$ by sign symmetry, hence the sum of those squares is $8r^2\le 4/25$. Even allowing 25 and 11 such exceedances gives a total at most
$$
 8(9+16)+224+64(1+2)+25+11=652.
$$

**Near $y=(5,1^7)/8$.** Boxes with absolute coordinates wholly within unscaled distance $1/32$ of $y$ force the last coordinate to be nonnegative. A negative sign would violate the final chamber inequality by $1/4$ at the reference vector, with variation at most $\sqrt8/32$. The scaled displacement has norm below $0.023$.

[corner.py](corner.py) enumerates $z=8(p-y)$ for $p\in E_8$ with $b=|z|^2/128<7/4$. Larger shells stay out. For these six shells use the triangle inequality and the checked bounds at $328/256$, $303/256$ and $t\le1$. When displacement has nonpositive dot product with $z$, use squared radius at most $3/2-b$ directly.

| $b$ | Size | General bound per fiber | Bound for nonpositive dot product |
|---|---:|---:|---:|
| $1/4$ | 1 |32|32|
| $1/2$ | 8 |16|9|
| $3/4$ |28|4|3|
| 1 |64|2|1|
| $5/4$ |126|1|1|
| $3/2$ |224|1|0|

The general total is 750. Group by $(|z|^2,z\cdot(8y)/16)$ and use classes
$$
 A=(64,1),\quad B=(96,0),\quad C=(128,-1),\quad E=(192,1),\quad F=(192,-3).
$$
Their sizes are $8,28,56,168,56$. Each is transitive under permutations of the last seven coordinates and the above root reflection fixing $y$, as checked by finite orbit enumeration. The same code finds zero-sum quadruples of types $AACC, BBBB, EEEF$ by pair sums. For fractions $a,b',c,e,f$ with nonpositive dot product in the respective classes, averaging each quadruple over that finite group gives
$$
 2a+2c\ge1,\qquad4b'\ge1,\qquad3e+f\ge1 .
$$
Hence savings are at least $56a+28b'+56c+168e+56f\ge91$. This gives 659 and finishes the open-ball estimate.
