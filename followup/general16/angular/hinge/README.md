# How two overlapping projections constrain paths

**[An exact separation](escape.md)** · [Rational check](escape.py) · [Plan and clique formulas](plan.md) · [Numerical probes](search/links.py) · [Runs](search/offsets.py) · [Log](search/offsets.log)

The [two formal kissing models](../atoms/planes/README.md) survive the angular tests we used to prove 6999. A new inequality using just a band of the triple distribution rules out both. It charges counts in a second band whenever a pair has three common near neighbours. See the [one-page proof](escape.md).

The effect on a reoptimized model can be quite different. Here is a **numerical** test of more detailed compatibility in four-point configurations. Columns give the optimized sizes of formal arrays at **fixed support**. The first column uses spherical moment conditions and some integer and plane charges. The second adds contact cycles, links and bounds on the number of common neighbours of three points, extending [an earlier comparison](../soft/edgepair/README.md). The last counts paths using the same variables in two different projections. These columns omit the new elementary charge above to isolate the contributions of the other conditions.

| Product support starting from the 6910 example | Baseline | Cycles and links | Also paths |
|---|---:|---:|---:|
| Unchanged | 6951.28 | 6884.74 | 6881.63 |
| Move $-0.25$ to $-0.246$ | 6951.96 | 6929.42 | 6928.12 |
| Add $0.4999$ | 6951.29 | 6951.21 | 6951.20 |
| Move and add | 6951.96 | 6951.94 | 6951.94 |

A tiny new band below contact can absorb nearly all the gain. This is a reason to require wide-band tests if we pursue this argument. These are exploratory fits, without any conclusion on the feasibility of the arrays, let alone a new upper bound. Apparent differences of hundredths should be treated with caution.

## The path variables

For each ordered contact $x,v$ consider ordered pairs $w,y$ of other distinct points with $w\cdot x=y\cdot v=1/2$. Record $t=x\cdot y$, $s=y\cdot w$, $u=w\cdot v$, giving a path $w,x,v,y$ with the other three products recorded. Write $A(t,s,u)$ for its multiplicity divided by code size. Reversing the path interchanges $t,u$. At $s=1/2$ this is the cycle variable $Y_0(t,u)$ of the plan. At $t=1/2$ it is the triangle count in links for products $1/2,s,u$.

1. Project perpendicular to $x,v$. Group vectors by product with the opposite end, separately in the neighbours of $x$ and $v$. At each degree take the Gram matrix of sums of spherical harmonics by group. The diagonal blocks come from triples in the links, the off-diagonal blocks from $A$. Average over $x,v$. Test both sum and difference, including a constant at degree zero. The top group consists of the same common neighbours on the two sides.
2. Instead use the pair $x,y$ with product $t<1/2$. The set $W$ of their common neighbours contains $v$. The set $R$ of neighbours of $x$ with product $s<1/2$ with $y$ contains $w$. The two sets are disjoint. The inequalities $|W|\le M$, $|R|\le L$ from a spherical bound after projection give
$$
 M|R|+L|W|-ML\le |W||R|\le\min(M|R|,L|W|).
$$
The sum over $u$ of $A$ is the aggregated middle term. At positive degree take the Gram matrix of the two harmonic sums projected perpendicular to $x,y$. The $W,W$ entry comes from $Y_0$, the mixed entry from $A$ evaluated at the projected products. Enlarge the $R,R$ entry to the aggregate of $L|R|$ using the unit normalization of the harmonics.

## Replay

Run `python -ISB escape.py | diff -u escape.log -` here for the exact check. For the numerical exercise use NumPy, SciPy, Clarabel, a single BLAS thread, and run `python -B search/offsets.py`. Optional arguments such as `0 3` select supports. The log also lists the populations at the two highest products. We use degrees through 19 on pairs, through 8 at a marked point, through 5 inside the link, through 4 at the marked contact in the path test and through 2 at the second marked pair. Integer caps are floors of floating point estimates on finite supports. Some optional charges use the code in [the earlier fitter](../atoms/search/fit.py). The case with no extra tests allows the pair distribution to vary, with an augmented positive matrix at degree zero. The fits omit the full consistency equalities for any one fixed integer size. Solver status and the last digits can vary.
