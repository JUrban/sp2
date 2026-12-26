# Arbitrarily oriented full layers on a common half-grid

**Theorem.** In $\mathbb R^2\times\mathbb R^7$ take a packing of separation $\sqrt2$ formed by layers
$$
 \{p\}\times(x_p+U_pD_7)
$$
where each $U_p$ is orthogonal. Suppose the internal coordinates of **all centers** belong to one translate of $\tfrac12\mathbb Z^7$ in a fixed orthonormal basis. The upper number density is at most one, sharply. The orientations may vary with the site.

This includes rotations by a normalized four-by-four Hadamard matrix on an arbitrary coordinate four-set as well as all other frames fitting the grid. It allows quarter coordinates for one layer's shifts as seen in the frame of another. The extremal example already exists in the common-frame case, by [the four-class construction](../../../local/d7-four-shift-fibers.md).

## 1. A four-label principle

The planar [binary theorem](../../a46/hybrid/binary/README.md) applies unchanged to the following data. Each site has a class $A$ and one of two parities within that class. Classes need only carry symmetric integers $K(A,B)$ in $[0,7]$, zero exactly on equal classes, such that **every set of at most four classes** has a representation by seven-bit words with Hamming distances $K$. Use squared planar separation at least $2-K/4$ between different classes, and at least one or two for equal classes according as parities differ or agree. In particular selection $K\le3$ is consistent throughout.

To see sufficiency, check where the binary labels enter that proof.

* The [initial estimates](../../a46/hybrid/binary/README.md) use the signature of a triple or its individual edges. In [regrouping mixed corners](../../a07/mixed.md#regrouping-the-mixed-triangle), the original triangle has two equal classes. A fourth competitor gives at most three classes. The binary representation and the prescribed parities on these sites give all metric inequalities of the lemma.
* In [multiplicity](../../a46/hybrid/binary/multiplicity.md), the first-kind companions have their original site's class. The second-kind test adds only one class to a negative triple, since the two companions have the same class. The angular sums depend only on distances and these data.
* In [the area argument](../../a46/hybrid/binary/area.md), the empty-block test involves a negative triple and a single further class. Two potential endpoints are compared via their classes relative to the center. Two exceptional bearings have the center's class and both parities opposite the center. All remaining accounting works with individual pairs, triples and the cyclic ordering of actual planar directions.

Thus each use of a binary labeling can be made separately. The assigned regions themselves use no arbitrary representation. The same proof gives $|F|\le2\,\mathrm{area}(\bigcup_{p\in F}B(p,1/\sqrt2))$ for every finite family $F$ of projected sites.

A sufficient criterion for the four-label hypothesis is that each triangle of $K$ has even perimeter at most 14 and satisfies the triangle inequalities. Indeed fix a first word to be zero, prescribe the three remaining set sizes $a,b,c$, and calculate intersections $d,e,f$ for the pairs $ab,ac,bc$ by the rule $d=(a+b-K_{ab})/2$. These are integers. The possible triple intersection runs from
$$
 \max(0,d+e-a,d+f-b,e+f-c)
 \quad\text{to}\quad
 \min(d,e,f,7-a-b-c+d+e+f).
$$
All lower terms are at most all upper terms. For example $d+e-a\le d,e$ uses $e,d\le a$, $d+e-a\le f$ is the triangle inequality for the three nonzero words, and the last comparison uses $b+c-f\le7$. The term $0$ works by the triangle and perimeter bounds. Any integer in this interval gives nonnegative integer sizes for all eight Venn regions, summing to seven. Labels may be repeated to reach four.

## 2. Cube classes and their opposites

Translate the internal grid to $\tfrac12\mathbb Z^7$. All matrices $U=U_p$ have entries in $\tfrac12\mathbb Z$. In fact twice each row belongs to $D_7^*=\mathbb Z^7\cup(\tfrac12\mathbf1+\mathbb Z^7)$ and has squared norm four. The second coset has nonintegral squared norms. Each row, and likewise each column, is therefore a signed unit vector or has four nonzero entries $\pm1/2$.

Associate to a layer the point set $A=x+U\mathbb Z^7$, its **cube class**. This lies on the grid, and it has two parities, its two cosets of $UD_7$. The unit directions in its differences recover the frame up to signed permutation. Define
$$
 A^*=x+s_U+U\mathbb Z^7,\qquad s_U=U\mathbf1/2 .
$$
This operation is well defined, involutive and stays on the grid by the row types. Include all these opposite classes in the system even if the packing does not use them. Write
$$
 k(A,B)=4\min_{x\in A,\, y\in B}|x-y|^2.
$$
This is an integer between zero and seven by coordinate rounding. In fact every such squared difference times four has the same parity $\chi(A)+\chi(B)$, where $\chi(A)=\sum_j 2x_j\bmod 2$ for any member. This follows by reduction modulo two, since twice a unit column has even sum. Passing to $A^*$ reverses $\chi$ as $4|s_U|^2=7$.

We have $k(A^*,B^*)=k(A,B)$. For frames $U,V$, the vector $s_U-s_V$ belongs to $U\mathbb Z^7+V\mathbb Z^7$. Indeed the sum is a full lattice contained in the grid, and its dual is $U\mathbb Z^7\cap V\mathbb Z^7$. For any member $w$ of the intersection, the two dot products $2w\cdot s_U,2w\cdot s_V$ are integers of parity $|w|^2$ by writing $w$ in either frame. Their difference is even, giving the inclusion by double duality.

## 3. Large internal distances

For specified parities in $A,B$ let $h$ be four times the minimum squared distance of these two actual layers in the internal coordinates. We claim that $h>4$ implies $h=k(A,B)$. If $k(A,B)\ge5$, in frame $A$ all points of $B$ have half-integral displacements from $A$, with exactly $k(A,B)$ half-odd coordinates. A value at least six requires identical frames.

Here are the details. Fix the two parities. The coordinates $U^\top(y-x)$ for $x,y$ in the two layers are quarter integers. There are zero or four odd-quarter entries since the squared norm times four is integral. With four, rounding to a prescribed integer parity costs squared norm at most one. Indeed four quarters and at most three halves cost at most one, with a choice of parity at any half. Without halves the cost is at most $1/4+1/2$ even after changing one quarter rounding. With zero odd quarters, an all-integral vector likewise costs at most one, and any nonzero number of halves permits the desired parity for free.

Thus if $h>4$, every displacement from the actual second layer in this frame has only integers and halves, with at least five halves. In particular $W=U^\top V$ sends $D_7$ into $\tfrac12\mathbb Z^7$. The row argument in §2 shows $W$ is half-integral and $W\mathbf1$ is integral. Since $\mathbf1$ has odd sum, extending the second layer to its full cube class gives exactly the same fractional patterns. Rounding the first layer without parity constraint cannot lower the cost either. This proves $h=k(A,B)$. If the frames differ, some unit column of $W$ toggles four bits. Two words each of weight at least five differing in four bits must both have weight five. Applying this translation to each point proves the assertions in the different-frame case. When the frames agree, all words coincide, proving the rest since $h\ge k$.

In particular $k=7$ holds exactly for opposite classes. If $k(A^*,B)=l\ge5$, in frame $A$ every displacement of $B$ relative to $A$ has precisely $7-l$ halves. For $l<7$ this gives $h=7-l$ for every parity choice.

## 4. Completing the distances

Set $K(A,A)=0$. For distinct classes choose
$$
 K(A,B)=
 \begin{cases}
 k(A,B)& k(A,B)\ge5,\\
 7-k(A^*,B)& k(A^*,B)\ge5,\\
 3&\text{otherwise if }\chi(A)\ne\chi(B),\\
 4&\text{otherwise}.
 \end{cases}
$$
The first two cases are disjoint by §3. These are symmetric distances, of parity $\chi(A)+\chi(B)$, with $K(A^*,B)=7-K(A,B)$ including equal or opposite pairs. By §3 and the parity of $h$, $h\le K$ for distinct classes. Equal classes give $h=4$ or zero for opposite or identical parities, respectively. All needed planar gaps follow from separation of the packing.

We check the triangle criterion of §1. Perimeters are even. A side seven gives perimeter 14 by complementation. Two sides six occur in one frame, each of Hamming distance six relative to the common class. The third distance is zero or two, since words of weight six agree or differ in two bits, and two is recognized by the opposite-class test. The only other possible excess is $(6,5,5)$. Use the common frame of the side six, taking its classes as words of weights zero and six. By §3 a point of the third class has a word of distance five to both, impossible since the three Hamming distances sum to at most 14. This proves the perimeter bound. Applying it with one class replaced by its opposite gives each triangle inequality. This completes the verification.

The four-label principle now gives the finite planar count. For large squares the upper projected density is at most two. The internally rotated layers all have covolume two and uniformly bounded fundamental tiles, so the [window argument](../../a01/README.md) gives upper number density at most one. $\square$

