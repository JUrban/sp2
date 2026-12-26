# Angular proof with the three class rules

Use the [direct triangle criterion](README.md), including the relaxation. We indicate precisely how to replace all binary comparisons in the [binary assignment](../hybrid/binary/README.md), its [multiplicity](../hybrid/binary/multiplicity.md) and its [area proof](../hybrid/binary/area.md). Keep $R=1/\sqrt2$, $D=3/5$, $T=5/4$, $C=4D^2$, the functions $G,f,A,J$ and the same assignments. Write $L=561/500$ for the relaxed threshold of rule 2. A negative triple has all three pairs unselected. Write $a,b,c$ for its three lower bounds $h$. By rule 3,
$$
 1/2\le a,b,c\le1,\qquad a+b+c\ge5/2.
$$
In particular any two sum to at least $3/2$. When equal classes are compared use lower bound one, even if the parities allow two. When distinct selected classes are compared use $T$.

Run from repository root
```sh
venv/bin/python -B sprint/a46/continuous/certificate.py
```
for the [new tests](certificate.py), using the same directed arithmetic and rectangle routines as the binary proof. See [the numerical log](certificate.log). All successful tests are strict. The earlier label-independent tests still apply.

## Selected sides

Two selected neighbors have mutual squared gap at least $1/2$ by rule 1 or by the direct gap bounds if their classes agree or are selected. Thus compact feet remain strictly active. A selected direction of squared length below $T$ is necessarily in the same class with opposite parity. Its interior corners must involve a distinct selected class. The third edge is therefore also selected and has square at least $T$. The [fourth competitor argument](../../a07/mixed.md#regrouping-the-mixed-triangle) needs only these facts and rule 1. In detail, a competitor selected from either short endpoint is selected from both and has a different class by the two parities. It has both squared gaps at least $T$, and the third at least $1/2$. If selected from the apex alone its gap to the apex has square at least $T$ and the others have square at least $1/2$. These are the exact inputs of that geometric argument.

All assignments, mixed groups, transfers and disjoint reservations from selected neighbors consequently work unchanged. In a critical corner, the two short endpoints are in the same class, and the apex is in a distinct selected class.

## Multiplicity

Use the support bounds of [the binary proof](../hybrid/binary/multiplicity.md). Each negative-triple site has one incident squared gap at least $3/4$, hence radius at least $\sqrt{3/4}-R>0.15$. The endpoints of a pair of lower bound $a$ have radius at least $\sqrt{3/2-a}-R$, by the other incident gap. This justifies the upper-radius replacements for first-kind companions, since
$$
 (3/4)^2-(\sqrt{3/2-a}-R)^2\le a
$$
on $[1/2,1]$ by evaluating the left side minus $a$ at $1/2$ and using monotonicity. A first-kind companion itself has radius greater than $D$. For second-kind tests all used radii lie between $0.15$ and $0.715$, and all compared squared gaps are at least $1/2$.

* For a second-kind support the apex $p$ has two companions of a single distinct class selected with it. If that class is selected with either of the other retained sites $q,r$, retain just this latter site in the test. Its class is different from the companions since it is unselected with $p$. Use squared gaps $T$ to both companions and $1/2$ to $p$. The first four-point cyclic test in `apex` rules this out. Otherwise with $q,r$ and the companion class there is another negative triple. Thus the two squared gap bounds $l,m$ from the companions to $q,r$ have sum at least $3/2$, as do the bounds $a,b$ from $p$ to $q,r$. Use $1/2$ for the remaining gap $qr$. To lower-bound $a,b$, subdivide $a\in[1/2,1]$ into eight equal intervals, taking its lower endpoint and $3/2$ minus its upper endpoint for $b$. Do the same independently for $l,m$. The five-point cyclic test in `apex` excludes every case.
* For two or three first-kind supports use the identical gaps for the original site and its same-class companion against each different class. Test every cyclic order as in the binary proof. For one first-kind support with adjacent original and companion repeat the squared-radius split there. For separated original and companion the same proof already uses just the minimum gap $1/2$.

For the first-kind tests `orders(n)` subdivides $a,b$ independently into $n=64$ equal intervals on $[1/2,1]$, skipping boxes whose upper endpoints sum to less than $3/2$. Use lower endpoints for $a,b$ and the larger of $1/2$ and $5/2$ minus the sum of the upper endpoints for $c$. The comparisons only get harder when the gap bounds decrease. This explains the complete cover and gives multiplicity at most two off ties.

## Negative blocks

At $p$ use the notation of [the negative block proof](../hybrid/binary/area.md#negative-triples), with $x=|pq|^2$, $y=|pr|^2$ and lower bounds $a,b,c$ on $pq,pr,qr$. Since $a+c,b+c\ge3/2>C$, the minimum block angle exceeds $0.59$ as before.

Consider a third site $s$ that is a potential block endpoint at $p$ or a compact selected neighbor. Let $t=|ps|^2\le C$, and denote lower bounds on $qs,rs$ by $l,m$. A bearing inside the block requires
$$
 G(x,t,l)+G(y,t,m)<f(x,D^2)+f(y,D^2).
$$
Every test below excludes this by the strict reverse inequality using rectangle minima on the left and lower arguments on the right, with longest-side subdivision.

**General case.** If the class of $s$ differs from that of $p$ and $l,m\ge1/2$, we have
$$
 x+y\ge3/2,\qquad l+m\ge3/2,\qquad x+l,y+m\ge L.
$$
For the second inequality use rule 3 if $s$ is unselected with both $q,r$, and otherwise one summand is at least one. For the last two, if $s$ is a potential block endpoint it is unselected with $p$. If $qs$ is unselected, use rule 3 on $p,q,s$ to obtain $a+l\ge3/2$. If selected, $l\ge1$ suffices. For a selected compact $s$ use rule 2 on $p,q,s$ when $qs$ is unselected and otherwise $l\ge1$. Likewise for $r$. These inequalities still hold upon truncating $l,m$ above at one. Use $x,y,t\in[1/2,C]$ and $l\in[1/2,1]$. On each box with upper endpoints $X,Y,U$ for $x,y,l$, the lower bounds used by `general` are $\max(l_{\min},L-X)$ and $\max(1/2,L-Y,3/2-U)$.

**Weak gap.** If $m<1/2$ then $s$ cannot be a potential block endpoint, since $p,r,s$ would be negative. Similarly $s$ cannot be unselected with $q$, since $q,r,s$ would be negative. Thus $s$ is selected with $p,q$ and has a distinct class from either since $pq$ is unselected. Use $t\ge T$, $l=T$ and $m\ge\max(1/4,L-y)$ by rule 2. This is the test `weak`. Interchange $q,r$ if $l<1/2$.

**Same class as $p$.** Here $l=a$, $m=b$, and $t\ge1$. Use $x,y\in[1/2,C]$, $a\in[1/2,1]$ and $t\le1.38$ in `same near`. For $\min(a,b)\ge0.7$ use $x,y,a\ge0.7$ and $t\le C$ in `same far`. On each box with upper endpoints $X,Y,U$ for $x,y,a$, use $a\ge\max(a_{\min},3/2-Y)$ and $b\ge\max(1/2,3/2-\min(U,X))$. Thus the only possible exception has $t>1.38$ and $\min(a,b)<0.7$.

Consequently blocks have disjoint interiors. Two potential endpoints have squared mutual gap at least $1/2$ by rule 3 if unselected, and at least one otherwise, so cannot share a bearing. Every compact direction is separated from a block endpoint with lower bound $a$ by more than $0.399$ for ordinary and $0.55$ for short. Use gap bounds $\max(1/4,L-a)$ (rule 2, or a selected pair) and $a$ respectively, as checked at the start of `blocks`. Two exceptional directions would have mutual square at least two by parity. Their angular distance plus twice $0.399$ exceeds even $2f(1/2,D^2)$. This excludes two exceptions.

All group exclusions, reservation penetrations and the loss integral now work unchanged, except for allowing the extra $0.1$ charge whenever $\min(a,b)<0.7$. The exceptional direction has this allowance by the old bound $2J(1.38)<0.1$. The lower cutoff $5/18$ still holds by rule 3. The test `spending` uses the same upper Riemann sum as the binary budget proof with `orders(32)`. By symmetry take $a\le b$. On each parameter box use the lower gap bounds and subtract $0.1$ if the lower endpoint for $a$ is below $0.7$. Decreasing $a,b$ enlarges the radial ranges and can only increase the penetration bounds. Decreasing $c$ lowers the angular separation bound, increasing the upper cost and decreasing the width available. This covers the full continuum. Summing the area estimates and using multiplicity proves the theorem.
