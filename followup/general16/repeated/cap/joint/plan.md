# Opposite diagonals and an average price

January 1, 2027, 08:29 UTC. Can we prove the [six-clique conclusion](../degree/README.md) with one more member allowed? The two bottlenecks are the excess at a full six-member cap and how many times a positive chord is charged. The second can be tied to the first through triangle counts on the sphere of contacts.

Fix a chord of squared length $8-2t$, $0<t<1$. Its $m$ common contacts project into a 15-dimensional sphere of squared radius $r=2+t/2$ at the midpoint. The chord between any two of them has squared length at most $4r<10$, so its product is $t/2$ if they touch, and in $[t/2-2,t/2-1]$ otherwise. On this projected sphere take
$$
 W(x)=(x+1-t/2)(x+2-t/2),\qquad 2b=r^2/15+(1-t/2)(2-t/2).
$$
It is positive definite with constant term $2b$, diagonal 12 and value 2 at contact. Thus $b m^2\le6m+2e$ where $e$ counts touching unordered pairs among the common neighbors. For every scalar $\ell$ we have
$$
1\ge 2\ell m-\ell^2(6m+2e)/b.
$$
This prices the chord. In each contact sphere in which it occurs, charge $2\ell-\ell^2(6+\tau)/b$ times $|G|$, where $\tau$ counts the other directions touching both endpoints. These three directions form a triangle with products $t,2,2$. The total charge is at most $|G|$ since $\sum\tau=2e$. The multiplier $\ell$ may depend on $t$ but must agree at all occurrences. This is the quadratic test on [opposite diagonals](../../../mean280/clique/README.md) used as a term in the modular inequality. We can combine it with the simpler cubic on the common contact sphere.

Normalize pair and triangle counts on each contact sphere per direction, then average the spheres with weights equal to their sizes. Write $E_t$ for the resulting number of other directions of product $t$ and $U_t$ for the sum of $\tau$ over them. Optimizing $\ell$ gives the price $|G|bE_t^2/(6E_t+U_t)$. This is an averaged statement, with a linear version on taking any common tangent in each $t$. A sufficient estimate is
$$
1+\sum E_t-4320\le4320\sum_{0<t<1}|G|b E_t^2/(6E_t+U_t).
$$
Indeed $n(n-4320)\ge4320(n-4320)$ at every size $n$. Summing first over whole spheres omits boundary terms of lower order in the volume. The value 4320 on the right, and counting ordered pairs in both sums, are essential.

Test only cuts which vanish on the Barnes–Wall contact sphere. The perturbation problem subtracts the table at this sphere, permits either sign on entries positive there, and keeps only the moment blocks on their null spaces. Fix the decrease of the opposite count at one. Then only a loss for genuinely unpaired directions matters. Include a linear bound on the weighted sum of long chords and also apply this bound conditional on every product. The search uses the apparent optimal price for caps through size six, assuming the equal-product endpoint maximizes the cap sum. This needs proof or a correction. Unpaired count at most 5000 is an exploratory auxiliary constraint. The finite programs and solver reports are numerical tests only.
