# Bounding the number of good contacts when the components are small cliques

Here is an elementary alternative local incidence estimate for the [degree argument](../../a48/density.md). It works in exact labeled limits, allowing bad labels even at some sites possessing full stars.

**Lemma.** Let the origin be a bad site with at most $B$ bad contacts. Assume that the contact graph on its good contacts consists of disjoint cliques of size at most three. Good sites have full stars at separation $\sqrt2$. Then the number of good contacts at zero is at most $b$ as follows.

| Dimension | $B$ | $b$ | Root graph degree $d$ | $z$ | $r_0$ |
|---:|---:|---:|---:|---:|---:|
| 6 | 36 | 6 | 20 | 6 | 3 |
| 7 | 61 | 5 | 32 | 8 | 2 |

This is a conditional local bound. A separate propagation or seed argument is needed to handle larger components.

## The common contact lists

At a good contact $x$ of zero orient the root set so that $x$ is one of its roots. The $d$ sites touching both $x$ and zero are the list $s=x/2+v$ where $v$ ranges over the sets below in $x^\perp$.

* In dimension six take the sum-zero space in $\mathbb R^6$ and use the 20 vectors $v=\mathbf1_T-\mathbf1/2$ with $|T|=3$.
* In dimension seven take $\mathbb R^6$ and use the 32 half-sign vectors with an even number of minus signs.

For a direct verification, the seven-dimensional model is the usual $E_8$ section perpendicular to $e_7+e_8$, with $x=e_7-e_8$ and one coordinate sign adjusted. The six-dimensional model consists of $\pm x$, the differences $e_i-e_j$ on the first six coordinates, and the 40 vectors $\pm x/2+\mathbf1_T-\mathbf1/2$. Indeed these are the $E_8$ roots in the sum-zero six-coordinate subspace plus the line $\mathbb R x$. They contain the five consecutive simple differences $e_i-e_{i+1}$ and $-x/2-\mathbf1_{\{1,2,3\}}+\mathbf1/2$, with $E_6$ Gram matrix. These simple reflections generate all 72 roots by permutations, negation of roots and adding two complementary three-sets' roots with the same axial sign. Transitivity permits the chosen axial root in each case.

Two touching good contacts have a common frame by [regular propagation](../../../geometry/second-shell.md). Their lists overlap in $d/2-1$ sites, by the degree on the displayed sets (exchange one element, or flip two signs). For two vertices of a triangle, at least one of the shared sites is good.

Let $y$ be another good contact of zero not touching $x$. Put $\alpha=x\cdot y$, and let $w$ be the projection of $y$ to $x^\perp$. Every $y\cdot s\le1$ by separation. A shared site must maximize $w\cdot v$, attaining $1-\alpha/2$. If $w=0$ there is no shared site. Otherwise the squared support divided by $|w|^2$ is
$$
 h^2=\frac{(1-\alpha/2)^2}{2-\alpha^2/2}
     =\frac{2-\alpha}{2(2+\alpha)}. \tag{1}
$$
Call an unordered pair of such contacts exceptional if the two lists share more than $z$ sites, before excluding good ones.

* In dimension six maximizers choose the three largest entries of $w$ up to ties. More than six choices require five coordinates equal with one exceptional coordinate. This gives ten choices with $h^2=3/10$, hence $\alpha=1/2$. The only other case exceeding four choices has four equal middle entries with one larger and one smaller, giving six choices. Then the support is half the difference of the extreme coordinates, so $h^2\le1/2$. In particular $\alpha=-1/2$ permits at most four choices.
* In dimension seven, if $w$ has $j\ge1$ zero coordinates there are $2^{j-1}$ choices. Otherwise the best signs agree with the coordinates or must flip one of the smallest absolute entries, with at most six choices. More than eight choices thus require an axial direction, giving 16 and $h^2=1/4$, hence $\alpha=2/3$. Eight choices require just two nonzero entries, so $h^2\le1/2$ and $\alpha=-1/3$ permits at most six choices.

In either dimension exceptional pairs have overlap $d/2$. In dimension six all exceptional neighbors of $x$ project to scaled signed vertices of a regular simplex. Thus two distinct ones have mutual dot product $-1/4$ for equal signs on different axes, $1/2$ for opposite signs on different axes or $-7/4$ for opposite signs on the same axis. In particular the graph of exceptional pairs among them is bipartite, so the entire exceptional graph is $K_4$-free. In dimension seven the projections are scaled signed coordinate vectors, giving dot product $2/9$ or $-14/9$. The exceptional graph is triangle-free. In either case it has clique number at most $r_0$.

## Counting

Every list at $x$ splits into opposite pairs $s,x-s$. For an exceptional pair $x,y$ exactly one member of each such pair is shared. In fact no distinct $y$ can touch both, by adding its dot products. If $x'$ is another good contact in the same clique as $x$, then $y$ does not touch $x'$, and consequently touches $x-x'$. This gives
$$
 y\cdot x'=\alpha-1.
$$
Thus the lists for $y,x'$ overlap in at most $z-2$ sites, by (1) and the counts above.

Between two different cliques the exceptional edges therefore form a matching. If one clique has at least two members, each exceptional edge can be charged a *distinct* pair with overlap $\le z-2$ by keeping the smaller clique's endpoint and changing the larger clique's endpoint. Break size ties by fixing one side. This saves two against the baseline $z$ for each such edge.

If at least $b+1$ good contacts occur, choose entire cliques until the first time this count is reached, taking $k\in\{b+1,b+2,b+3\}$ sites. Let $u,p,t$ count singletons, pairs and triangles chosen. The number of exceptional edges across cliques with a nonsingleton is at most
$$
 E=3\binom t2+2tp+2\binom p2+(t+p)u.
$$
Among singletons there are at most $G=\lfloor (r_0-1)u^2/(2r_0)\rfloor$ exceptional edges by Turán's bound. For completeness, give weight one to each vertex, then for any two nonadjacent positive-weight vertices move their combined weight onto the one of larger weighted degree. The sum of products along edges never decreases, and the process terminates on a clique. Cauchy gives the bound.

After excluding good contacts, the total number of entries in these $k$ lists is $S=dk-2p-6t$. By Cauchy on their multiplicities on at most $B$ bad contacts, and bounding all pair overlaps, we get
$$
 S^2/B\le S +zk(k-1)+2(d/2-1-z)p+6(d/2-2-z)t
     +(d-2z)G+(d-2z-4)E .
$$
For each of the six possible pairs $(n,k)$ this fails in every nonnegative solution of $u+2p+3t=k$. The [short integer check](cliques.py) gives minimum contradiction margins after multiplying by $B$ of $880,1696,2268$ and $192,3464,6104$, respectively. This proves the lemma.
