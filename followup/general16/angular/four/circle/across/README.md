# A second four-point law and a test it fails

[Continuous four-point laws and a binary separation](beyond.pdf) · [Source](beyond.tex) · [Table](fitted.json) · [All degrees](verification.log) · [Five slots](extension.log) · [Walsh test](rowcheck.log)

**Five thousand formal directions still pass.** Starting from [the first obstruction](../infinite.pdf), exclude both impossible patterns below and require the projected cap bounds conditional on three directions for every axis in their span. A new law passes all the earlier tests and these additions. It can also be modified to have smooth joint densities, strict separation and no opposite pairs. Each of the 799 patterns in the discrete law occurs somewhere in a genuine packing satisfying the contact assumptions below.

**How to detect the global inconsistency.** Despite those local realizations, the four-slot probabilities violate a Walsh and row-coincidence inequality for real codes. The contradiction survives thinning to 1636 lines for this table or 1661 for the original one, and has a version that tolerates small perturbations. [Partial checks after reoptimization](partial.log) show why this is still a separation of specific laws. A proof of sharpness for a stronger relaxation would require more.

### Replay

Use the [same environment](../README.md) as the first check. From this directory run

~~~sh
bash verify.sh 8
python3 -ISB ../extend/audit.py fitted.json extension.json.xz
python3 -ISB rowcheck.py ../both2500.json fitted.json
python3 -ISB partial.py
~~~

The all-degree command uses up to eight workers in the example and takes the longest. The other three commands use Python's standard library. The paper explains which assertions use which computation. No numerical optimization is needed for verification.

## Two obstructions that use neighboring centers

[Integer check](realize.py) · [Output](realize.log) · [Reflection search](closure.py) · [Four-point law](../both2500.json) · [Four-point proof](../infinite.pdf)

Use unit separation throughout this note. A contact is a pair at distance one. A packing has **antipodal contacts** if $x,y$ in contact always imply that $2x-y$ is also a center. This is weaker than symmetry about every center. Each contact star then consists of lines, with both directions on each line. A four-line type is the Gram matrix of an ordered choice of unit directions on four distinct lines, up to permutations and independent sign changes. Write its six strict lower triangle entries in row order as integers in units of $1/8$.

**Theorem.** Consider packings in $\mathbb R^{16}$ with antipodal contacts and absolute products between distinct contact lines in $\{0,1/8,1/4,1/2\}$ at every center. Of the 801 types with positive mass in the four-point law, exactly 799 occur at some center of some such packing. All 799 have examples in which every choice of up to four lines at every center is a restriction of a surviving type. The same examples work in every dimension at least four.

These are individual realizations. They do not realize the entire distribution. In particular, they have very few contact lines at each center.

## Necessity and a test without symmetry

Write $a,b,c,d$ for the four unit contact vectors at zero. The excluded types are

$$
 (-1,-1,4,-4,-4,2) \qquad\text{and}\qquad
 (-1,-1,4,-4,-2,4).
$$

In the first, the contacts between $b,c$ and between $-d,a$ force centers $2b-c$ and $-2d-a$. Their squared separation is $6/8$. Thus even in a packing where some contacts have no opposites, these two indicated extensions cannot both occur. In particular, an ordered occurrence of the four directions $b,c,-d,a$ with these products forces a missing opposite at $b$ or $-d$.

In the second, the contact $b,c$ forces $p=2c-b$. The contact from the origin to $c$ forces $2c$, which touches $p$. Reflection about $p$ gives $q=2c-2b$. Finally $-a$ touches $d$, forcing $r=2d+a$. Now $p,r$ are both at distance one from $q$ and $(p-q)\cdot(r-q)=3/8$. This proves the exclusion. Without the product condition the same argument forces a new angle or a missing extension.

The [integer check](realize.py) verifies the distances directly. These contradictions do not need the marked spherical inequalities. They apply even after passing to any smaller formal size with the same four-slot probabilities.

## Sufficiency

For each remaining type take a basis $e_1,\ldots,e_4$ of the indicated Gram matrix. All 801 matrices are positive definite. Use integer coordinates in this basis. For 797 of the types take the union of parity classes

$$
  P=\{z\in\mathbb Z^4:\ \text{at most one coordinate of } z\text{ is odd}\}.
$$

This set contains zero and the four basis vectors. It is closed under $2x-y$ for all pairs. We check that the length of every nonzero difference is at least one, and that every star uses only restrictions of the 799 types. It suffices to do this for the five parity classes. The test vectors are found by enumerating the nonzero integer vectors $z$ with $z^\top Gz\le8$ where $G$ is the integer Gram matrix. In this search $z_i^2\le8(G^{-1})_{ii}$ by Cauchy–Schwarz. Determinants of order at most four give these bounds exactly. A vector at a site of parity $p$ need only be tested if its addition leads to another allowed parity.

The two remaining types are $(-1,-1,-2,-2,-4,-4)$ and $(-1,-1,-4,-2,-2,-4)$. Here take a smaller subset. Join two basis indices if the absolute product is $1/2$. Allow $z\in P$ just when its support is a clique in this graph. For every clique $C$ we have kept all of $P$ supported in $C$. For two maximal cliques $C,D$ a difference between the two corresponding subsets has support in $C\cup D$ and parity the sum modulo two of either zero or one coordinate from each clique. The function `forced` in [closure.py](closure.py) checks that among vectors of squared length at most one with these necessary support and parity conditions, every nonzero one is a unit vector supported on a clique.

To justify the shortcut in that check, each clique can be oriented so all products are $1/2$. Indeed a triangle of opposite sign product would have determinant zero. Within such a clique, the squared length is $(\sum_i z_i^2+(\sum_i z_i)^2)/2$ in the oriented basis. Thus unit vectors are signed basis vectors and differences of oriented basis vectors.

If $x,y$ touch, with supports in $C,D$, then $2x-y$ retains the parity of $y$ and its support is contained in $(C\cap D)\cup\operatorname{supp}(x-y)$. The latter set is a clique since every index in the intersection is adjacent to all others in the union. This proves closure for contacts. At an even site the contact lines are among the original basis lines. At a site with odd coordinate $i$ the possibilities are the line of $e_i$ and differences of oriented basis vectors involving $i$. They are a subset of the four basis lines after orthogonal reflection perpendicular to $e_i$, since that reflection sends $e_j$ to $e_j-2(e_i\cdot e_j)e_i$. Hence all local angle restrictions are satisfied. This completes the proof.

Run the exact check from this directory with Python's standard library.

~~~sh
python3 -ISB realize.py ../both2500.json
~~~

For the exploratory search, `python3 -ISB closure.py ../both2500.json 16` propagates forced contact reflections through squared length 16 in cases with extra short vectors. A finite search without a contradiction is inconclusive. The positive constructions above verify the infinite sets.
## Multiplicities across the two ends of a diagonal

These two calculations are exploratory. Use Python with NumPy, SciPy, NetworkX and CVXPY. From here include both parent directories on the Python path.

~~~sh
export PYTHONPATH=..:../..
python3 diagonal.py fitted.json 2500 2160
python3 right.py fitted.json
~~~

For a diagonal joining two centers sharing a contact, let $t$ be eight times the product of the two unit vectors from the common center. Project its common neighbors to the sphere around the diagonal midpoint. Adjacencies of these neighbors are determined by contact triangles. Counts of paths of length two through a specified common neighbor use four vectors at that center. Reversal exchanges the diagonals. [Joint SDP](diagonal.py) · [Output](diag.log).

For $t=0$ we also tried enumerating orthogonal components with nonpositive products. The proposed mixtures match the path statistics we tested. This is a feasibility screen only. It gives no proof of realizability or impossibility. [Component calculation](right.py) · [Output](right.log).
[Further simplex test and refit](simplex/README.md). A robust continuous inequality excludes this table and the other three. New data pass this inequality, the rank-16 Walsh test, the earlier all-degree constraints and a positive five-slot extension at 5000 directions.
