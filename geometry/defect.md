# A sharp test for recognizing root configurations from neighboring sites

Work at separation $\sqrt2$. As in the [second-shell theorem](second-shell.md), call a site regular if its contacts contain an isometric copy of all the roots of $D_5,E_6$ or $E_7$, according to dimension. Contacts are other sites at distance $\sqrt2$. There is **no assumption on the contacts of the central site** in the following tests.

| Dimension | Most regular contacts of a nonregular site | Regular contacts forcing regularity | Regular contacts forcing the exact lattice cell |
|---:|---:|---:|---:|
| 5 | **27** | 28 | 31 |
| 6 | **51** | 52 | 58 |
| 7 | **93** | 94 | 106 |

All three columns are sharp even in saturated periodic packings. We prove the first column. The second follows immediately. The third follows by first applying the second column, then the [second-shell theorem and its examples](second-shell.md).

## The contact graph

Place a nonregular site at the origin and write $F$ for its set of contacts and $S\subset F$ for those that are regular. Empty $S$ needs no argument. Use the published upper bounds $K=45,78,135$ on $|F|$ from [Bachoc and Vallentin, Table 5.1](https://arxiv.org/pdf/math/0608426#page=15). We use the theorem as an external input.

Join two members of $S$ when they touch. Each connected component $T$ uses one and the same oriented root set $R$ as its contact differences. This follows by the reflection argument in the [second-shell proof](second-shell.md) applied along each edge. Every $p\in T$ has $-p$ among its contact differences, so $T\subset R$ as sets of vectors from the origin. In the graph on $R$ joining roots of inner product one, write $N[p]$ for the closed neighborhood of $p$ and $N[A]=\bigcup_{p\in A}N[p]$. Then
$$
 N[T]\subset F,\qquad N[T]\setminus T\subset F\setminus S.
$$
Indeed $p+R$ forces precisely the other roots in $N[p]$ as contacts of the origin, and any regular site there would belong to $T$.

The closed neighborhoods have common sizes $D=13,21,33$ respectively. If $F\subseteq R$ for any component's orientation, choose a missing root $z\in R\setminus F$. Every $p\in S$, even in another component, forces $D-1$ contacts of the origin touching $p$. There are exactly $D-1$ candidates in $R$. Hence $S\cap N[z]=\varnothing$ and $|S|\le |R|-D$, as desired.

## When there is a contact outside the root system

Suppose now that for each component there is a $q\in F\setminus R$ in that component's coordinates. We prove a boundary estimate whenever $T$ contains a nonadjacent pair. The estimate is
$$
 |N[T]\setminus T|\ge B,\qquad B=18,34,56 \quad\text{respectively}. \tag{1}
$$
This suffices since $|S|\le K-B=27,44,79$ in that case.

Here is the finite proof of (1). Move $q$ into the closed dominant Weyl chamber, transforming $T$ as well. If a positive root $r$ satisfies $\langle q,r\rangle>1$, it cannot be in $F$, since $q$ is a different contact. Call the set of all such roots $Z$. It is upward closed in the coordinatewise order on **simple-root expansion coefficients**, since $q$ pairs nonnegatively with each simple root. Then $T\subseteq R\setminus N[Z]$.

To find a short list of sufficient deleted sets $L\subseteq Z$, start at $L=\varnothing$. In the chamber, impose $\langle x,r\rangle\le1$ for every undeleted positive root. It suffices to impose these inequalities on the maximal undeleted ones. Test if this polyhedron has a ray, a vertex of squared norm greater than two, or a vertex of squared norm two that is not a root. If any test holds, stop this branch and retain $L$. Otherwise the polyhedron cannot contain a nonroot of squared norm two, by strict convexity of the squared norm. Thus if $L\subseteq Z$, some maximal undeleted root must still belong to $Z$. Branch by deleting one maximal undeleted root in every possible way. Induction shows some retained $L$ is contained in the actual $Z$. All polyhedra contain zero. The procedure only needs rational halfspace and generator calculations.

For each retained set put $A=R\setminus N[L]$. For every nonadjacent pair $i,j\in A$ let $U=N[\{i,j\}]$. Find a matching from $A$ into $R\setminus U$ with edges $p\mapsto z\in N[p]$. If its size is $m$, any $i,j\in T\subseteq A$ force all of $U$ and at least $m-(|A|-|T|)$ distinct additional neighbors outside $U$. Therefore
$$
 |N[T]\setminus T|\ge |U|+m-|A|.
$$
No claim of optimality of the matching is needed. The [exact checker](check_defect.py) verifies distinct endpoints, adjacency and the required bound for every pair.

| Dimension | Deleted sets visited | Terminal sets | Sizes of allowed sets $A$ | Minimum boundary proved |
|---:|---:|---:|:---|---:|
| 5 | 8 | 4 | 19, 15, 14, 14 | 18 |
| 6 | 12 | 5 | 27, 27, 23, 23, 25 | 34 |
| 7 | 13 | 4 | 48, 44, 41, 45 | 56 |

## When every component is a clique

The Gram matrix of a clique has diagonal two and off-diagonal one. It is nonsingular, so the clique has size at most $n$, the dimension. For a nonadjacent pair $p,q\in S$, the regularity of $p$ implies $2(q-p)/\|q-p\|^2$ belongs to its root polar, by separation of $q$ from $p+R$. Thus $\|q-p\|^2\ge4/G$, where $G=5/4,4/3,3/2$ bounds the squared norm in that polar. Their unit directions have inner product at most $\sigma=1-1/G$.

Use the polynomial
$$
 f(t)=(1+t)(t+2/5)^2(t-\sigma).
$$
All its Gegenbauer coefficients in dimension $n$ are nonnegative, with constant coefficient $f_0>0$, checked by exact expansion. The spherical harmonic addition formula gives a lower bound $f_0 |S|^2$ for the sum over ordered pairs of unit directions, including the diagonal. Nonedges contribute at most zero and each direction has at most $n-1$ edges. Hence
$$
 |S|\le\frac{f(1)+(n-1)f(1/2)}{f_0}
 =\frac{16079}{608},\quad\frac{3567}{86},\quad\frac{16079}{192}
$$
in the respective dimensions. This completes the upper bound.

## Sharp examples

Fix a root $z$. Include the origin and all roots except $z$. At every root $p\in R\setminus N[z]$ also include $p+R$, so at least $|R|-D$ contacts are regular. All these points are in the root lattice and none is $z$. Add $y=3z/2$. Every old point $x$ satisfies $\langle x,z\rangle\le2$. This follows for $p+r$ from $\langle p,z\rangle\le0$ and $\langle r,z\rangle\le2$. Thus moving $z$ radially outwards cannot decrease any of its old distances, and $y$ blocks reinsertion of $z$.

The origin cannot be regular in another orientation. Otherwise any of the prescribed regular contacts would propagate its orientation back to the origin and require $z$. These facts survive large-period repetition and saturation. This realizes equality in the first column of the theorem.

The finite replay is **python geometry/check_defect.py**, using SymPy and pplpy. See the [complete output](defect.log).
