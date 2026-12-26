# Sharp density with a defect-degree bound and no seed

Use separation $\sqrt2$ and let $R$ be the root system in the table. Call a site good if its neighbors include a full star to tolerance $\epsilon$. This means there is an orthogonal map $U$ and distinct other sites $p_r$ satisfying $\|p_r-p-Ur\|\le\epsilon$ for all $r\in R$. The other sites are bad.

**Theorem.** For each row there exists a uniform $\epsilon_0>0$ such that for any $0\le\epsilon\le\epsilon_0$ the single hypothesis
$$
 \text{each bad site has at most } B \text{ other bad sites within distance } 3/2
$$
implies the sharp upper number density in that row. No good site, pair or triangle is assumed to exist. Periodic equality forces the root lattice up to isometry.

| Root system | Number $N$ | Root graph degree $d$ | $B$ | Sharp upper number density |
|---|---:|---:|---:|---:|
| $D_5$ | 40 | 12 | **19** | $1/2$ |
| $E_6$ | 72 | 20 | **36** | $1/\sqrt3$ |
| $E_7$ | 126 | 32 | **61** | $1/\sqrt2$ |

One can take [the five-dimensional tolerance](tolerance5.md) $\epsilon_0=10^{-85}$ or [in dimensions six and seven](tolerance.md) $\epsilon_0=10^{-36}$. The radius $3/2$ is part of the hypothesis **even when $\epsilon=0$**. Exact contact-degree bounds alone are a separate question. There is no general lattice containment conclusion. The [periodic example](triangle.md) in dimension five even has arbitrarily large patches of regular sites.

The [layer constructions](layers.md) prove that the five-dimensional cap 19 is optimal for the periodic equality and mean error conclusions. Periodic examples of equal density with a positive proportion of bad sites occur at caps 20, 40 and 72 respectively. They leave the density inequality itself open at those caps.

## 1. Propagation when there are enough good neighbors at any one site

Count pairs at distance at most $3/2$ as neighbors. For sufficiently small tolerance a good site has exactly $N$ neighbors, all specified by its star. This follows by the [polar gap](../a11/explicit.md) or by passage to the exact limit where $2/\sqrt G>3/2$ with $G\le3/2$ the squared root polar radius.

Call a site distinguished if it is good with **more** than $a$ good neighbors, or bad with **more** than $b$ good neighbors. Use the constants

| Root system | $a$ | $b$ | Exact propagation |
|---|---:|---:|---|
| $D_5$ | 10 | 3 | [Degree 19](propagate.md) |
| $E_6$ | 16 | 9 | [Degree 36](exceptional.md) |
| $E_7$ | 16 | 20 | [Degree 61](exceptional.md) |

Suppose at least one distinguished site exists. Let
$$
 A=\{\text{distinguished sites}\}\cup
   \{\text{good neighbors of distinguished sites}\}.
$$
For any fixed $\delta>0$ and all sufficiently small $\epsilon$, every member of $A$ has at least $N-3$ root positions occupied to tolerance $\delta$ by other members of $A$, in some frame.

Indeed if this failed, take a sequence with $\epsilon\to0$ centered at violating members. Pass to a local limit retaining the good and bad labels. This compactness uses separation, bounded local counts and the compact orthogonal group on successively larger balls. Every good label has an exact star. A bad label may have one too. It has at most $B$ other bad contacts since $\sqrt2<3/2$. Every neighbor relation involving a good label persists in both directions, by the strict polar gap at good labels. Thus membership in $A$ passes in both directions to its exact counterpart, defined using contacts. The exact propagation theorem in the table gives $N-3$ exact neighbors in the limiting set $A$ at the distinguished or adjacent good site in question. These persist to tolerance $\delta$, a contradiction.

Choose $\delta$ to be the positive tolerance in [the extended incomplete-star theorem](../a11/extension.md). Its requirement of 36, 66 or 118 neighbors is satisfied and it gives the density and periodic equality claims for the **whole packing**. In dimensions six and seven one can alternatively use [the earlier theorem](../../geometry/incomplete.md) requiring 68 or 121 neighbors.

## 2. A strict density gap otherwise

If there is no distinguished site, in a ball of radius $L\ge1$ let $g,h$ be the numbers of good and bad sites. Counting mixed pairs gives
$$
 (N-a)g\le b h+O(L^{n-1}),
$$
where pairs leaving the ball cost only a fixed-width boundary layer by separation. The total ordered count $E$ of distinct pairs within $3/2$ in the ball therefore satisfies
$$
 E\le Ng+(B+b)h
 \le \left(B+b+(N-B-b)\frac{b}{N-a+b}\right)(g+h)+O(L^{n-1}).
$$
The three coefficients are $260/11$, $3168/65$ and $1143/13$. All are below the respective $49/2,49,92$ in [the close-pair Fourier bound](low.md). That bound gives a strict density gap. This proves the theorem since the three lattice examples have no bad sites and attain their stated densities.

Moreover the [mean star-error conclusion](../a11/average.md) holds here with $c=10^{-26}$ in all rows. The explicit arguments linked above improve this to $10^{-18}$ in the first row and $10^{-7}$ in the other two. In §1 it follows from the indicated star hypothesis and in §2 from the uniform strict gap and $b_Y(p)\le1$. The argument there also yields almost sure lattice equality for stationary packings of optimal intensity. To exclude an empty realization of positive probability, apply the uniform density estimate conditional on nonemptiness. Its intensity cannot exceed the stated value, so the probability of nonemptiness must be one.

## Reproduction

The new checker commands from the repository root are

```bash
venv/bin/python sprint/a48/low.py
venv/bin/python sprint/a48/cross.py
venv/bin/python sprint/a48/propagate.py
venv/bin/python sprint/a48/exceptional.py
venv/bin/python sprint/a48/sources.py
```

Use the [audit instructions](README.md) to check the earlier inputs. This is a sufficient condition for sharp density. Optimal defect thresholds for density are open.
