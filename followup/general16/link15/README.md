# Projected lines and excluding their extensions

[One-sided patterns and the 11.40 rule](patterns.pdf) · [LaTeX](patterns.tex) · [A shorter argument for full sign blocks at 11.58](covering.pdf) · [LaTeX](covering.tex)

**Local exclusion.** Consider any contact $v$ and project the contacts with $v\cdot x=2$ perpendicular to $v$. In some orthonormal coordinates on that 15-dimensional space, take a family of six-element supports covering every coordinate. Require on each support the 22 sign words of weights 0, 2 and 5, or all 32 words of even weight, each scaled by $1/\sqrt2$. Arbitrary sign flips may be made independently on each support. Only a subset of the projections needs to have these coordinates.

If squared distances below 11.40 among the contacts belong to $\{4,6,8,10\}$, the whole contact set has size **at most 3884**. In the example at the end of the paper it suffices to recognize 88 projected points without any projected opposite pair. This puts the example below the threshold of 3900 where the [weighted criterion](../../solo16/annulus/weighted/README.md) already handles a site. No general density or kissing claim follows.

[Polynomial arithmetic](layers.py) · [Run](layers.log) · [Integer polyhedral test](cells.py) · [Run](cells.log) · [Other implementation](cells_cross.py) · [Run](cells_cross.log). From this directory use

~~~sh
python -B cube.py
python -B layers.py
python -B cells.py
python -B cells_cross.py
~~~

The first three programs use just the Python standard library. The last uses pplpy 0.9.0 and python-flint 0.9.0. The coefficient rows and cell counts agree between implementations. The full sign block proof needs just the polynomial check and elementary geometry. Independent human review is still needed.

## A 220-line counterexample in a contact projection

[Standard library check](cube.py) · [Output](cube.log) · [Status of the old argument](../../solo16/annulus/marked/README.md)

For a set of contacts around the origin in dimension 16 with squared distances between them in $\{4,6,8,10,12\}$, fix one contact $v$. Project every contact $x$ with $v\cdot x=2$ to $x-v/2$. Let $m$ count projected points and $\ell$ count their lines through the origin. A proposed shortcut was $\ell\le204$. **It is false even with no opposite pair among these points.** The [density proof at 11.75](../directed/README.md) does not use this shortcut.

### Construction

Identify fifteen coordinates with the nonzero binary vectors of length four. In the full space of sixteen binary vectors, take the six-element set $B$ defined by $x_1x_2+x_3x_4=1$ over the binary field. Take its ten translates avoiding zero. Distinct translates meet in two coordinates, directly verified in the script. Equivalently a nonzero translation changes the quadratic form by a nonconstant affine linear form, so the symmetric difference has size eight.

On each of the ten supports take entries $\pm1/\sqrt2$ and zeros elsewhere. Use all sign patterns with 0, 2 or 5 negative entries. There are $1+15+6=22$ of them. Two patterns on a common support have Hamming distance from 2 to 5, so the product is $3-d$ in $\{-2,-1,0,1\}$. Patterns on different supports have product $-1,0$ or $1$.

These give 220 points of squared norm three on **220 distinct lines**. Append a leading coordinate one and take $v=(2,0,\ldots,0)$. This realizes all the required contacts at the origin. All 220 projections survive the deletion rule for products strictly between $-3$ and $-2$. In fact none lie in that interval.

### A sharp trade in this family

Allow arbitrary sign selections with minimum Hamming distance two on each of the ten supports. Then

$$
 \ell\le220,\qquad 3m+5\ell\le1760.
$$

On any $j$ supports replace the above selections by all 32 words of even weight. This gives $m=220+10j$ and $\ell=220-6j$, attaining the second inequality for every $j$ from zero through ten. In particular at $m=280$ one can have 184 lines. These are local examples. They make no assertion about extensions to a full contact set or the density of a packing.

Here is a proof. For a single support choose one sign word per line. They form an independent set in the graph on the binary six-cube joining words at distance one or six. Characters of weight $j$ are eigenvectors of the adjacency matrix with eigenvalue $6-2j+(-1)^j$. The positive eigenspace has dimension $1+6+15=22$ and all other eigenvalues are strictly negative. The coordinate subspace on the chosen words has zero quadratic form, so its projection to the positive eigenspace is injective.

For the other inequality take all selected words on one support. Let $k\le16$ be the smaller parity class size. Identify each parity class with the five-cube by deleting the final bit. Adjacency at distance one in the six-cube is distance zero or one in those coordinates. Thus the opposite parity class omits the closed neighborhood of the smaller class. Let $b(k)$ be the minimum size of this neighborhood.

A minimizing class may be taken to be a downset for the coordinatewise order. To compress in one coordinate, replace its two sections $A,B$ by $A\cup B,A\cap B$. Write $N$ for closed neighborhood in the remaining four coordinates. The two old neighborhood sections are $NA\cup B,NB\cup A$. The first new one is their union, the second is a subset of their intersection. Size cannot increase. Repeat until stable, since any change decreases the total Hamming weight.

The script enumerates all 4101 downsets of sizes zero through sixteen by adding words in increasing integer order with all immediate predecessors present. The list of $b(k)$ starting at zero is

    0  6  10  13  15  16  16  19  21  22  22  24  25  25  26  26  26

Thus a single support has at most $q=32+k-b(k)$ points and at most $\min(q,22,16+k)$ lines, as the larger parity class uses at most sixteen lines. Three times the first bound plus five times the second is at most 176. Sum over the ten supports.

Run `python -B cube.py` here. It checks all pairs for the eleven examples and all seventeen downset bounds. The endpoint with 320 points is related to the construction [discussed earlier](../../solo16/four/README.md). No priority claim is intended.
