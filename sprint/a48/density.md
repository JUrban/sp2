# Sharp density with a defect-degree bound and no seed

Use separation $\sqrt2$ and let $R$ be the root system in the table. Call a site good if its neighbors include a full star to tolerance $\epsilon$. This means there is an orthogonal map $U$ and distinct other sites $p_r$ satisfying $\|p_r-p-Ur\|\le\epsilon$ for all $r\in R$. The other sites are bad.

**Theorem.** For each row there exists a uniform $\epsilon_0>0$ such that for any $0\le\epsilon\le\epsilon_0$ the single hypothesis
$$
 \text{each bad site has at most } B \text{ other bad sites within distance } 3/2
$$
implies the sharp upper number density in that row. No good site, pair or triangle is assumed to exist. Periodic equality forces the root lattice up to isometry.

| Root system | $N=\#R$ | Root graph degree $d$ | $B$ | Sharp upper number density |
|---|---:|---:|---:|---:|
| $D_5$ | 40 | 12 | **19** | $1/2$ |
| $E_6$ | 72 | 20 | **33** | $1/\sqrt3$ |
| $E_7$ | 126 | 32 | **55** | $1/\sqrt2$ |

The radius $3/2$ is part of the hypothesis **even when $\epsilon=0$**. Exact contact-degree bounds alone are a separate question. In particular there is no lattice containment conclusion in dimension five at degrees 18 or 19, even in the presence of a regular triangle, by [the periodic example](triangle.md).

## 1. Two cases

Count pairs at distance at most $3/2$ as neighbors. For sufficiently small tolerance a good site has exactly $N$ neighbors, all specified by its star. This follows by the [polar gap](../a11/explicit.md) or by passage to the exact limit where $2/\sqrt G>3/2$ with $G\le3/2$ the squared root polar radius.

In dimensions six and seven use [the regular triangle density theorem](../a11/triangle.md) whenever three good sites are pairwise neighbors. For dimension five define a distinguished site to be a good site with at least 11 good neighbors or a bad site with at least four good neighbors. Whenever at least one exists let
$$
 A=\{\text{distinguished sites}\}\cup
   \{\text{good neighbors of distinguished sites}\}.
$$
For any fixed $\delta>0$ and all sufficiently small $\epsilon$, every member of $A$ has 37 root positions occupied to tolerance $\delta$ by other members of $A$, in some frame.

Indeed if this failed, take a sequence with $\epsilon\to0$ centered at violating members. Pass to a local limit retaining the good and bad labels. This compactness uses separation, bounded local counts and the compact orthogonal group on successively larger balls. Every good label has an exact star. A bad label may have one too. It has at most 19 other bad contacts since $\sqrt2<3/2$. Every neighbor relation involving a good label persists in both directions, by the strict polar gap at good labels. Thus membership in $A$ passes in both directions to its exact counterpart, defined using contacts. The [degree-19 propagation theorem](propagate.md) gives 37 exact neighbors in the limiting set $A$ at the distinguished or adjacent good site in question. These persist to tolerance $\delta$, a contradiction. Choose $\delta$ to be the positive tolerance in [the extended incomplete-star theorem](../a11/extension.md). Its requirement of 36 neighbors is satisfied and it gives the density and periodic equality claims for the **whole packing**.

It remains to consider dimension five without a distinguished site and dimensions six and seven without a good triangle. We prove a strict density gap in these cases.

## 2. Few good neighbors in the remaining cases

The table gives bounds $a,b$ on the number of good neighbors of a good site and of a bad site respectively, for all sufficiently small tolerances.

| Dimension | $a$ | $b$ |
|---:|---:|---:|
| 5 | 10 | 3 |
| 6 | 12 | 9 |
| 7 | 14 | 10 |

The first row holds by definition. For the other rows, it suffices to prove the bounds in labeled limits centered at potential violating sites, as in §1. Good labels have the exact star and there is no triangle of good contact sites. A bad label has at most $B$ bad contacts. The good contacts of a good site form an independent set in its root graph, hence have pairwise nonpositive products. The unit Gram matrix of $l$ such vectors has squared entry sum at least $l^2/n$, entry sum nonnegative, and sum of these two quantities at most $2l$ by $t^2+t\le0$ off the diagonal. Thus $l\le2n$.

At a bad site taken as the origin consider the good contacts. A connected component of their contact graph lies in a single root system by [regular contact propagation](../../geometry/second-shell.md). No component can have three or more members. Otherwise let $T$ be that component in the corresponding root frame. All labels in its closed root-graph neighborhood $N[T]$ are forced to be occupied. Those outside $T$ have bad labels by connectivity, so $|N[T]\setminus T|\le B$. The [triangle boundary estimate](../a11/triangle.md), also [checked independently](README.md), gives $|T|\ge N-2-B$. Such a subset contains a triangle by the same spectral argument as in the triangle theorem. Its average graph degree is at least $(d+4)|T|/N-4>4$. Five neighbors of one root in a triangle-free set would project orthogonally to its perpendicular space with squared norms $3/2$ and pairwise products at most $-1/2$, contradicting the nonnegative squared norm of their sum.

Now take $k$ distinct good contacts. Each forces a list of at least $d-1$ bad contacts of the origin among its $d$ neighbors also touching the origin, since its component has size at most two. The lists from two good contacts intersect in at most $d/2$ sites. Indeed the full list at the first contact $r$ splits into pairs $s,r-s$. No distinct contact $y$ can touch both members, since $\langle y,r\rangle$ would then be two.

Let $m_i$ denote multiplicities on the at most $B$ bad contacts, and put $S=\sum_i m_i\ge k(d-1)$. Then
$$
 S^2/B\le\sum_i m_i^2\le S+k(k-1)d/2 .
$$
For $(B,d,k)=(33,20,10),(55,32,11)$ one has
$$
 [k(d-1)]^2>B[k(d-1)+k(k-1)d/2].
$$
Since $S^2/B-S$ is increasing here, this proves the remaining two bounds on $b$.

## 3. Averaging the close-pair count

In a ball of radius $L\ge1$ let $g,h$ be the numbers of good and bad sites. Counting mixed pairs gives
$$
 (N-a)g\le b h+O(L^{n-1}),
$$
where pairs leaving the ball cost only a fixed-width boundary layer by separation. The total ordered count $E$ of distinct pairs within $3/2$ in the ball therefore satisfies
$$
 E\le Ng+(B+b)h
 \le \left(B+b+(N-B-b)\frac{b}{N-a+b}\right)(g+h)+O(L^{n-1}).
$$
The three coefficients are $260/11$, $1056/23$ and $70$. All are below the respective $49/2,49,92$ in [the close-pair Fourier bound](low.md). That bound gives a strict density gap. This proves the theorem since the three lattice examples have no bad sites and attain their stated densities.

Moreover the [mean star-error conclusion](../a11/average.md) holds here with $c=10^{-26}$ in all rows. In §1 it follows from the indicated star or triangle hypothesis and in §3 from the uniform strict gap and $b_Y(p)\le1$. The argument there also yields almost sure lattice equality for stationary packings of optimal intensity.

## Reproduction

The new checker commands from the repository root are

```bash
venv/bin/python sprint/a48/low.py
venv/bin/python sprint/a48/propagate.py
```

Use the [audit instructions](README.md) to check the earlier inputs. This is a sufficient condition for sharp density. Optimal defect thresholds for density are open.
