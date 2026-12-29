# Common contacts across a pair at squared distance five

29 December 2026. A local consequence of the [contact proof](../contacts.pdf). No assumption on periods.

In a packing of unit balls on the reciprocal Barnes–Wall grid $G=L^*$, let $x,z$ be centers at squared distance five. Write $c$ for their number of common contacts, $h$ for their **combined** shortfall from 4320 contacts apiece, and $b$ for the sum of their numbers of other centers at squared distance five, excluding the pair itself. Then
$$
       c\ge \max\{82-12h,\ 142-8h-b/4\}.
$$
For example two full stars share at least 82 contacts, or at least 142 if this is the only pair at squared distance five incident to either center. These are necessary conditions. Existence of either configuration is open here.

## Proof

Translate to $x=0$, $z=w$. Use the following facts from [pages 1–2](../contacts.pdf). A contact $q\notin L$ replaces eight missing $L$-contacts $p$ with $p\cdot q=3$. At a missing $p$ put
$$
 k=\#\{q:q\cdot p=3\},\qquad d=8-k,\qquad
 e=6p-\sum_{q\cdot p=3} q .
$$
Here $q$ runs through contacts. Then $d\ge0$, and its sum over the missing contacts is eight times the shortfall at this center. Also
$$
 e\cdot p=3d,\quad |e-3dp/4|^2\le d(8-d)/4.
$$

There are thirty $L$-contacts $p$ with $p\cdot w=3$, all missing since $|p-w|^2=3$. For each of these, let $C,D$ count the replacements at squared distances four and five respectively from $w$. We claim
$$
                 C\ge4-3d,\qquad C+D/2\ge6-2d.
$$
Indeed $w\cdot q$ is at most $5/2$ and is $5/2$ and $2$ in the two counted cases. In all other cases it is at most $3/2$. So
$$
       18-e\cdot w\le\min(2k+C/2,\ 3k/2+C+D/2).
$$
For $d=0$ this proves both estimates. At $d=1$, $e\in G$ has squared norm at most four, so $|w-e|^2\ge2$ gives $e\cdot w\le7/2$. At $d=2$, projection along $p$ gives $e\cdot w\le9/2+\sqrt{3\cdot11/4}<15/2$. Half-integrality then gives at most seven. These bounds suffice, and for $d\ge3$ the claims are immediate.

Use the same argument from $z$, with coordinates $s\mapsto w-s$. Here are the finite incidences, checked below.

* Any contact of one endpoint at squared distance five from the other contributes at most once to the $D$ counts.
* A common contact contributes twice to the $C$ counts over the two endpoints, except for 1260 candidate positions which contribute four times. Write $w=u+v$ for its decomposition into two roots of squared norm two, unique up to switching them. The 1260 positions are exactly $u+R$ and $v+R$ where $R$ consists of the 630 roots perpendicular to both.
* Among the vectors of $R$ at most **nineteen** can have pairwise nonpositive products. Thus at most 38 of the exceptional positions can occur.

Consequently $\sum D\le b$ and $\sum C\le2(c+38)$. The total of $d$ over the sixty terms is at most $8h$. Summing the two claims proves both bounds.

## Finite details

The [reduction to two representatives](../../halves/halves.pdf#page=7) uses affine index changes and sign changes in the extended Hamming code. All coordinates in the tests are doubled. For each representative the [coordinate check](geometry.py) generates the two shells of squared lengths two and four using the formulas in the contact proof. It compares all incidence counts directly, including those at squared distance five. No comparison depends on rounding. For $R$ it finds an ordering of an orthogonal frame such that taking products with the frame gives exactly the signed four-subsets of the fifteen nonzero elements of $\mathbb F_2^4$ with index sum zero, with two signs of each kind. It compares the full Gram matrices up to the factor of two on undoubled vectors.

On these 630 signed subsets use an edge for nonpositive product. The general linear group is transitive, because any ordered three different positions in a support form a basis, determining the fourth. Thus a largest clique may be taken to contain the first vertex. The [graph search](nineteen.cc) records a clique of size nineteen and excludes twenty. At a node with $k$ chosen vertices and current record $m$, cover part of the candidates by $m-k$ independent sets. A clique improving the record must use a candidate outside these sets. Branch on the first such candidate, removing earlier ones from the list. This proof includes the case where the record increases during the loop.

Run the exact checks with NumPy and GCC C++20 from this directory. The [output](check.log) includes the clique and search size. The graph search also passed with library assertions and the undefined-behavior sanitizer.

~~~sh
bash check.sh | diff check.log -
~~~

## Further numerical test

The following SDP calculation is **exploratory**. For two full stars the weighted count, with weight two for an exceptional position and one otherwise, must be at least 120. Use the matrix of joint occupations on 8190 positions normalized by the weighted count. It must be entrywise nonnegative and positive semidefinite, with zeros on conflicts. Include the sixty upper and lower bounds on the selected positions contributing to one $C$, also conditional on selection of each other vertex. The upper bound seven follows from $18=\sum w\cdot q$ at $d=0$. The rotations used give four types of positions and 1504 types of ordered pairs. The [trial](trial.log) returns about 210 against the required 120. More information would be needed from the rest of the two stars. This is no feasibility or existence proof.

Reproduce this diagnostic by running [replay.sh](replay.sh) by absolute path in an empty scratch directory, with NumPy, SciPy, CVXPY and Clarabel. It uses a 1.6 GB table. Only the exact checks above enter the inequalities.
