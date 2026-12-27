# Including the third layer in the angular inequality

This extends [the three-layer paper](translates.pdf) by including the second translate in the angular inequality. The optional fourth and fifth radial layers are only experimental. The numerical search by itself gives no conclusions.

Let $E=2t+L$ have minimum squared length parameter at least $\beta$ with $0<\beta\le1$. Use $L$ lines, individual $C=t+L$ vectors and individual $E$ vectors. Their short ranges have respective left ends $l_i=1,1,\beta$ and right ends $B_i=2,2,1+\beta$. Include the left endpoints and exclude the right. Use the same kernels as in the paper with $s$ replaced by $1+s-l_i$ in the Chebyshev and taper factors. Keep the actual $s$ in the odd factors and the angles. The even blocks now use all three colors. Odd blocks use the latter two.

For $L$ lines and translated objects, pair labels remain distinct even if layers coincide as sets. As before a class modulo $2L$ has at most one short object of its given type. For $E$ this follows from $s_y+s_z\ge 2(1+\beta)$ for distinct same-class elements. A lattice line and an $E$ vector in corresponding classes (subtract $2t$) have parameters summing to at least four, since the two half combinations have length at least two.

## Triangle partition

The following triples and the residual pairs exhaust the short pairs. Each listed triple is defined by one vector equation, up to changing line signs.

| Triple | Equation | Radial terms available for the three wedges |
| --- | --- | --- |
| 000 | $x-y=v$ | three $H_0$ |
| 110 | $y-z=v$ with $y,z\in C$ | $H_2$ for the sum and two $H_1$ |
| 220 | $y-z=v$ with $y,z\in E$ | optional $H_4$ for the sum and two $H_2$ |
| 112 | $y+z=w$ with $y,z\in C$, $w\in E$ | $H_0$ for the difference and two optional $H_3$ |

In the first row the notation takes $x,y,v$ all from lines. In the last row the angle for the first two vectors uses the opposite sign of the usual formula. The two other angles there use the usual sign with the vector difference as third side. The radial argument of the long output at a wedge of lengths $r,s$ with remaining length $a$ is always $2(r+s)-a$.

Indeed, for a mixed pair of a line and an element of $C$ or $E$, at most one translated output is short, since the two output parameters sum to at least twice the short threshold. If one is short the resulting triple has type 110 or 220. In reverse, the difference of the two translated objects in either such triple gives that line, so both mixed pairs recover the triple. For two $C$ elements the difference and the sum cannot both be short, since their parameters add up to at least four. A short sum yields type 112, where the difference is long. For a $C,E$ pair the difference is of type $C$ and if short recovers this last triple. The two $C$ elements are distinct since twice one would have parameter at least four. Type 000 is as before.

## No double use of radial terms

The marks for types 000, 110 and the $H_0$ part of 112 are exactly the marks in Lemma 4 of the paper. For 220, the two long $E$ outputs come from a line and an $E$ vector, hence each determines the other short $E$ output by class and therefore the original pair. None of these can coincide with a marked $H_2$ output of 110. That would give a short $E$ object and a short lattice line in corresponding classes. For an optional term $H_3(y+w)$, the short difference $w-y\in C$ is determined by the class of $y+w-3t$ since $w-y-t$ differs from it by $-2(y-t)$. This recovers the pair. Similarly the sum of two $E$ vectors in 220 determines the class of the short lattice line of their difference and thereby recovers the pair.

Require $H_i\le0$ on $[B_i,\infty)$ for the first three layers and on $[0,\infty)$ for the optional layers. Use the same diagonal inequalities including the third layer. In each triple require the sum of the three kernels and available radial terms to be nonpositive. This uses the full $H_0$ term in 112. For remaining pairs require the untapered kernel to be nonpositive. The third argument $d'$ of the paper lies in the following ranges.

| Pair | Left end | Right end |
| ---: | ---: | ---: |
| 00, 01 | $0$ | $r+s-2$ |
| 11 | $1+\beta-r-s$ | $r+s-2$ |
| 02 | $0$ | $r+s-1-\beta$ |
| 12, 22 | $-2\sqrt{rs}$ | $r+s-2$ |

For 00, 01, 02 choose the orientation with nonnegative third argument. The last row uses Cauchy–Schwarz. If a separate lower bound $g$ on the squared parameter of the sum is available, we may replace that left end by $\max(-2\sqrt{rs},g-r-s)$.

If the optional layers are used, extend the frequency sum using $\cos(j\theta)$ with $\cos(\theta)=c$. The search imposes nonnegativity for each Bernstein coefficient on small intervals of $[-1,1]$. The density formula of Proposition 5 is unchanged with $S$ extended over the additional layers.

## Arithmetic

For the three radial layers, [active.py](active.py) uses the estimates and arithmetic of the paper. [active_cross.py](active_cross.py) uses positive-ray substitution, explicit zonal coefficients and a different partition. For each of the last two pair tests, write $R=\sqrt{r}$ and $S=\sqrt{s}$. Enclose each radius interval outward by dyadics, use the affine interpolation of the left and right ends in the table for the third argument, then check the resulting polynomial after multiplying by $(RS)^{2p}$. The first four tests use the parameters directly. In the triangle tests write $r=l_i+x,s=l_i+y,a=l_j+u$, with $x,y,u$ running independently in $[0,1]$. The order of the four cases is $(i,j)=(0,0),(1,0),(2,0),(1,2)$. Multiply the full sum by $(rsa)^p$. The usual argument of a radial term at the first wedge now shifts by $2(l_i-1)+2(l_i-1)-(l_j-1)$ and at each side wedge by $(l_i-1)+2(l_j-1)$. The only nonzero shifts used in the three-layer test are $\beta-1$ on the side wedges of 220 and $1-\beta$ on the first wedge of 112.

## Search

Follow the setup of [the earlier example](README.md) including the C++ libraries and Python path. Then try the following in the search directory.

~~~sh
g++ -O3 -march=native -ffast-math -fPIC -shared three.cc -o three.so
NZ=3 IT=18 NF=4 DENSE=31 python -Bu three.py .9 39 4 5 trial
INIT=trial NZ=3 NF=4 IT=32 DENSE=39 python -Bu three.py .89 59 6 6 larger
~~~

Each trial tests the C++ evaluation against Python at random points before fitting. The four triangle groups come first in the order of the table. The other six groups are in order 00, 01, 11, 02, 12, 22. The search uses the whole product of the three coordinate intervals, extending constraints to some geometrically infeasible triples as well. This can be particularly wasteful for small $\beta$.


The programs [geom.py](search/geom.py) and [geom.cc](search/geom.cc) use the Cauchy–Schwarz endpoint and require positive leading signs separately. Earlier grid runs used [three.py](search/three.py) with the weaker endpoint $-r-s$. [The exporter](search/active_export.py) reads either format. Compile geom.cc to geom.so with the same flags as three.cc.
