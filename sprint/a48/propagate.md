# A five-dimensional star propagation rule at degree 19

Use $R=D_5=\{\pm e_i\pm e_j:i<j\}$ for the 40 roots and separation $\sqrt2$. Label the sites of a packing **good** or **bad**. Every good site has all 40 contacts of a root star in some frame. A bad site may also have an exact star. Assume each bad site touches at most 19 other bad sites. Call a site distinguished if it is

* good with at least 11 good contacts, or
* bad with at least four good contacts.

Let $A$ consist of all distinguished sites and every good site touching a distinguished site.

**Claim.** Every member of $A$ has at least 37 contacts **in $A$** at root positions in some frame. The statement allows $A$ to be empty. It does not claim containment of the whole packing in one lattice.

## 1. Good contacts at a bad site

The root graph joins roots of inner product one, with degree 12. Write $N[T]$ for the union of closed neighborhoods of $T$, and $N[i]$ for one closed neighborhood. A triple is called small here if $|N[T]|=21$. Every small triple is a clique with no common graph neighbor. Every four distinct roots contain a triple that is not small. These are finite [checks](propagate.py).

Fix a frame of the root system. A good site is aligned if its exact star is in this frame. Two touching good sites use the same frame up to permutation of the root set by [reflection propagation](../../geometry/second-shell.md). Good sites have no extra contacts. Mark the aligned good sites and any bad site having three aligned good contacts whose directions form a triple that is not small. The markings depend on the frame.

Every distinguished bad site is marked in **some** frame. To prove this take a bad site at zero having no mark in any frame. Group its good contacts into connected components under contact. Each component is aligned in a common frame. Hence each component is a singleton, an adjacent pair or a small triple.

If there is a component containing an adjacent pair $a,b$, it forces at least 17 bad contacts of zero. Indeed $|N[a]\cup N[b]|=19$ and a small triple forces 21 sites including its three good contacts. All other forced sites in this union are bad by connectivity. Another component would have a member $y$ forcing at least ten bad contacts of zero among its 12 neighbors also touching zero. At least eight of these must overlap the first component's forced bad contacts because $17+10-19=8$. In fact, for a triple component use just the pair $a,b$ and exclude its third good contact. Even then there are 16 forced bad contacts, requiring overlap at least seven. Both are impossible by the next observation.

**Observation.** If the good contact $y$ belongs to a different component, it touches at most six members of $N[a]\cup N[b]$. Write $a=e_1+e_2,b=e_1+e_3$ after a signed permutation. All the indicated labels are occupied. The pairings of $y$ with them are at most one by separation, and with $a,b$ at most $2/5$ by the polar gap $\|y-a\|^2,\|y-b\|^2\ge16/5$ from [the full-star bound](../../geometry/root-cells.md).

If more than six labels are touched, interchange $a,b$ if necessary to have at least four in $N[a]$. These maximize pairing on the directions $e_i\pm e_j$ with $i=1,2$ and $j=3,4,5$. Put $u=\max(y_1,y_2)$ and $v=\max_{j\ge3}|y_j|$, so $u+v=1$. If $v=0$ then $y=(-1,1,0,0,0)$ by its squared norm two and the bounds on pairings with $a,b$. The only touched graph neighbor of $b$ is $e_3+e_2$, already in $N[a]$. If $v>0$, four maximizers require $y_1=y_2=u$ and at least two absolute tail coordinates equal to $v$. From $2u\le2/5$ and $2u^2+2v^2\le2$ we obtain $0\le u\le1/5$ and $v\ge4/5$. One of $|y_4|,|y_5|$ equals $v$, so $y_3\le u$ by the neighbors of $b$. If $y_3<u$, all touched neighbors of $b$ have first coordinate one and already lie in $N[a]$. If $y_3=u$, then $|y_4|=|y_5|=v$. Exactly four neighbors of $a$ are touched and at most two further neighbors of $b$ are touched. This proves the observation.

If all components are singletons, choose any four good contacts. Each forces 12 bad contacts. Two of these lists overlap in at most six. Indeed the 12 neighbors of a good contact $r$ occur in pairs $s,r-s$ and no other contact $y$ touches both, since then $\langle y,r\rangle=2$. With multiplicities $b_i$ on at most 19 bad contacts this would give
$$
 48^2/19\le\sum b_i^2\le 48+2\binom42\cdot6=120,
$$
a contradiction. This completes the proof that a distinguished bad site admits a mark.

## 2. A marked bad site

In a fixed frame let $p$ be a marked bad site with aligned good contact directions $T$ in this frame. The good stars force every label in $N[T]$ to be occupied. Every good site there is aligned, so $|N[T]\setminus T|\le19$.

**Cut bound.** If $T$ and the complement of $N[T]$ each contain a triple which is not small, the external boundary has size at least 20. The [checker](propagate.py) tests all such pairs of triples fixing the first root by signed permutation. It certifies the boundary vertices by [vertex-disjoint paths](README.md) in 179,424 cases. Thus the complement has at most three labels and any triple in it is small.

Consequently $p$ has at most three missing prescribed neighbors. Every good contact at $p$ is aligned, even one not forced by $T$. To see this, [the extra-contact test](../a11/extension.md) in dimension five permits at most two contacts off the prescribed root positions when at most four roots are absent. If the good contact $y$ were off those positions, the 12 other shared contacts of $p$ and $y$ in the good frame would contain a complete pair on prescribed positions at $p$. Their two root vectors from $p$ have pairing $-1$ and sum to $y-p$, forcing this to be a root. Thus $y$ lies on a prescribed position. The reverse step and shared directions at $y$ now omit at most three entries in the comparison list, losing at most one whole pair. The [reflection comparison](../../geometry/incomplete.md) gives alignment. This also shows that $|T|\ge40-3-19=18$ and $p$ is distinguished.

### Counting sources in the shell at $p$

Let $h\in\{0,1,2,3\}$ be the number of absent directions, with absent set $Z$. We allow $h=0$ since labels are fixed. Write $J$ for the good labels in this shell. Then
$$
 J\subseteq R\setminus N[Z],\qquad |J|\ge21-h.
$$
Call a present label available if it lies in $J$ or has at least three graph neighbors in $J$. Every available site is marked. For the latter assertion the three good directions as seen from this site have a common graph neighbor, the direction back to $p$, so cannot be small.

For a present unavailable label $j$, let $k$ count its available graph neighbors and $g\le2$ its good graph neighbors. The following lower bounds on $k$ are verified in [the checker](propagate.py).

| $h$ | $g=0$ | $g=1$ | $g=2$ |
|---:|---:|---:|---:|
| 0 | 10 | 9 | 8 |
| 1 | 10 | 9 | 9 |
| 2 or 3 | 10 | 10 | 10 |

For $h>0$ the checker fixes one missing direction by transitivity, enumerates $Z$ as above with a small triple when $h=3$, and tests every $J$ of minimum allowed size. The bounds persist when $J$ grows because availability increases and the bound is nonincreasing in $g$. For $h=0$ fix $j$ and its $g$ good neighbors. The remaining labels of $N[j]$ are excluded from $J$. A failure would give $3+g$ further unavailable labels among the graph neighbors of $j$, all already excluded. At each such label $s$ at most two members of $N[s]$ can be good. Exclude the minimum further number necessary in every way respecting the initially specified good labels. If an actual counterexample existed there would be a branch choosing only actual exclusions. Each branch exceeds the budget of 19. See [the recorded counts](propagate.log).

### Marking the remaining labels

Let $q=p+j$ be a present unavailable site. Relabel in the shell at $q$, with $r=p-q$. The $k$ available graph neighbors above give $k$ marked contacts of $q$ in $N[r]\setminus\{r\}$, called sources. Exactly $t\le h$ positions in $N[r]$ are absent. In fact $t\le2$, since a missing triple at $p$ has no common graph neighbor. Each marked source likewise omits at most two positions among its closed graph neighborhood at $q$.

Each of the 12 potential sources has six neighbors outside $N[r]$. Count incidences from the $k$ sources to occupied labels outside $N[r]$. A good source supplies all six, another source at least four. Moreover each absent label of $N[r]$ is adjacent to five of the other eleven labels in $N[r]\setminus\{r\}$. Hence it consumes one omission at each of at least $k-6$ sources. These cannot be good. The incidence count is at least
$$
 4k+2g+t(k-6).
$$
If there are $c$ occupied labels outside $N[r]$, the count is at most
$$
 4c+\max(2,k-8)-3g .
$$
Indeed, across all twelve potential sources the exterior multiplicities are $0,1,4,6$ with respective counts $1,12,12,2$. Every source sees exactly one label of multiplicity one and one of multiplicity six. The $g$ good sources therefore force $g$ distinct labels of multiplicity one. If both multiplicity-six labels are present they contribute $k$ in total, and if only one it contributes at most six.

These inequalities imply $c\ge10+t$. For $k\ge10$ use $4c\ge 3k+8+t(k-6)$. For $k=9$ use $g\ge1,t\le1$ and $4c\ge39+3t$. For $k=8$ use $g=2,t=0$ and $4c\ge40$. Thus $q$ has at least $13-t+c\ge23$ prescribed contacts. At most 19 are bad. For clarity, in counting aligned good contacts one need only count **forced** exterior positions, those in at least one source's neighborhood. The upper incidence estimate applies unchanged with $c$ restricted to these, and all sites in $N[r]$ touch $p$ or are $p$. Each good site counted this way is aligned by the marked-source comparison. The four aligned good contacts force $q$ to be marked. This proves that every present prescribed neighbor of a marked bad site is marked.

## 3. Good shells and iteration

At an aligned good site $p$ every neighbor is present. In this shell a label $j$ becomes marked if it has three marked graph neighbors, or two that together with $p$ give a triple which is not small as viewed from $p+j$. Indeed if any one of the marked neighbors is bad we already proved the conclusion. Otherwise all are aligned good contacts and three of them have a common graph neighbor, the reverse step.

The finite spreading test in [the checker](propagate.py) shows that an adjacent pair marks eight labels, and adding any further label outside these eight marks the whole shell. Signed permutations are transitive on adjacent pairs. A distinguished good site therefore starts a fully marked shell. Its 11 good neighbors include an adjacent pair because a set of unit directions with pairwise nonpositive products has size at most ten in dimension five. One proof sums $u^2+u\le0$ over off-diagonal Gram entries and uses the trace bound on the sum of squares.

Start now at any distinguished site, in its good frame or a marking frame from §1. Its present shell is marked. Whenever an aligned good site occurs at a present prescribed step from a predecessor whose present shell is marked, it sees that predecessor and at least nine of their common neighbors as marked. This is more than eight and includes an adjacent pair, so its whole shell becomes marked. Marked bad sites already have the required property. Follow all present prescribed steps. Every reached site is marked and has at least 37 of these neighbors reached. Every reached bad site is distinguished. A reached good site is either distinguished or touches a reached bad site, and so is in $A$. Conversely a good contact of any distinguished starting site is reached, by the alignment proof of §2. Taking the union over all starting sites proves the claim.

Run `venv/bin/python sprint/a48/propagate.py` from the repository root with assertions. Only the standard library is needed for these additional graph tests.
