# How many neighboring root configurations force the central lattice cell?

Use separation $\sqrt2$. Call a site **regular** if its contacts contain an isometric copy of the $D_5$, $E_6$ or $E_7$ roots about it, according to dimension. Each regular site may use its own orientation. A contact means a center at separation exactly $\sqrt2$.

**Theorem.** Suppose the origin is regular. The table gives the least number of regular neighbors sufficient to force its Voronoi cell to be exactly the corresponding lattice cell, regardless of which neighbors are regular. Neighbors here are the contacts of the origin.

| Dimension | Root system | Contacts | Required regular neighbors | One fewer can give a smaller cell |
|---:|:---:|---:|---:|---:|
| 5 | $D_5$ | 40 | **31** | 30 |
| 6 | $E_6$ | 72 | **58** | 57 |
| 7 | $E_7$ | 126 | **106** | 105 |

The thresholds hold even in the class of saturated periodic packings. They quantify the difference between prescribing one contact configuration and prescribing overlapping ones. See the [single-site minimum](root-cells.md) for what happens with no condition on the neighbors.

## 1. Propagating the orientations

Use the notation of [the central cell proof](root-cells.md). Take the central contacts to be $R$ and write $P=\{x:\langle x,r\rangle\le1\text{ for }r\in R\}$ for the lattice Voronoi cell. No extra contact is possible since it would be in $P$ by separation from $R$, whereas $P$ has maximum squared norm below two. This holds at every regular site.

If $r\in R$ is regular, its contacts include the origin and every $s\in R$ with $s-r\in R$. The differences from $r$ in this list generate all of $R$ by reflections in the differences and their images. For completeness [the checker](check_second_shell.py) starts at one simple root, giving lists of length 13, 21 and 33. Closing under $b\mapsto b-\langle b,a\rangle a$ for found $a,b$ gives respectively 40, 72 and 126 roots. The Weyl group acts transitively on $R$ by the same orbit computation. As each copy of $R$ is closed under these reflections, all of $r+R$ is forced.

## 2. A local condition at the deep corners

A new site $y$ cutting the cell must satisfy $\|y-v\|^2<\|v\|^2$ at some chamber corner $v$ of $P$. For corners of squared norm at most one this is impossible since the bisector halfspace contains $\operatorname{conv}R=P^\circ$ and every such chamber corner lies in it. The latter follows from the Gram inequalities in the [central cell proof](root-cells.md). The remaining corners are the images of the final fundamental weight by the Weyl group and diagram symmetries. Fix that weight as $v$, and write $G=\|v\|^2$ and $X=\{r\in R:\langle r,v\rangle=1\}$.

| Dimension | $G$ | Size of $X$ | Sufficient regular sites in $X$ |
|---:|---:|---:|:---|
| 5 | $5/4$ | 10 | Any one |
| 6 | $4/3$ | 16 | Any two |
| 7 | $3/2$ | 27 | Two orthogonal roots |

In seven dimensions, any seven members of $X$ contain an orthogonal pair. Indeed the pairings of distinct members are zero or one. If seven have all pairings one then their Gram matrix is $I+J$ with $J$ the all-ones matrix. They span, so $G=\mathbf1^\top(I+J)^{-1}\mathbf1=7/8$, a contradiction. Thus the claimed global thresholds imply the local condition at every deep corner by counting the $|R|-|X|$ contacts outside $X$.

To prove sufficiency, let $B$ be the indicated subset of one or two regular roots. Among the forced sites $\{0\}\cup R\cup\bigcup_{r\in B}(r+R)$, let $F$ consist of those at squared distance $G$ from $v$. The key inclusion is
$$
 \operatorname{conv}(F-v)\supseteq \overline B\left(0,\frac{G-1}{\sqrt G}\right). \tag{1}
$$
In fact this says that for $y=v+u$, $d=\|u\|<\sqrt G$, some $z\in F$ satisfies
$$
 \|y-z\|^2\le d^2+G-2d(G-1)/\sqrt G<2 .
$$
The quadratic on the right is convex and takes values $G<2$ and $2$ at the endpoints $0,\sqrt G$. Thus separation excludes every cutting site.

## 3. Exact polytope check

The polar of the convex hull in (1) is given by the inequalities $\langle x,z-v\rangle\le1$ for $z\in F$. The checker uses rational halfspace-to-vertex conversion in the Parma Polyhedra Library. It verifies boundedness and checks that every vertex has squared norm at most $G/(G-1)^2$. Convexity then gives (1) by polarity. All calculations use the coordinates of pairings with the simple roots, whose metric matrix is $A^{-1}$ for Cartan matrix $A$. All but the last simple reflection fix $v$. Their permutations of $X$ give the following exhaustive orbit counts.

| Dimension | Type of $B$ | Orbit size | Size of $F$ | Polar vertices | Maximum squared norm |
|---:|:---|---:|---:|---:|---:|
| 5 | Single | 10 | 14 | 20 | 20 |
| 6 | Pair of inner product 1 | 80 | 24 | 67 | 12 |
| 6 | Orthogonal pair | 40 | 26 | 84 | 12 |
| 7 | Orthogonal pair | 135 | 47 | 374 | 6 |

## 4. Sharpness

Keep the central configuration and force translated root sets at every root in $R\setminus X$. Also force them at the lexicographically first $0,1,6$ members of $X$ in the three dimensions respectively, in the same dual coordinates. The six selected in 7D have pairwise inner products one. All these sites belong to the even root lattice, so their mutual separation holds automatically.

Now insert $y=v+3b/5$. The table gives the full check of the new distances and of strict cutting. The column of site counts precedes insertion.

| Dimension | $b$ | Sites | Minimum squared distance of $y$ | $G-\|y-v\|^2$ |
|---:|:---|---:|---:|---:|
| 5 | $(0,0,0,0,1)$ | 366 | $2$ | $4/5$ |
| 6 | $(1,1,-1,0,0,1)$ | 1045 | $32/15$ | $2/15$ |
| 7 | $(2,0,-1,0,0,0,1)$ | 2863 | $54/25$ | $6/25$ |

The new halfspace removes positive volume because its defining inequality fails strictly at a point of the full-dimensional cell $P$. Periodize with a sufficiently large cubic period, then add points to saturation on the torus. All required contacts and the strict cut persist. By the upper argument, no further neighbor can have become regular. This proves sharpness.

Run **python geometry/check_second_shell.py** with SymPy and pplpy 0.9.0. See the [exact replay](second-shell.log).
