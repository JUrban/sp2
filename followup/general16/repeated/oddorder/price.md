# Two fixed prices

Use the notation of [the plan](plan.md). The following improvement removes the intermediate gap in the first numerical tests. Consider an even unimodular lattice $L$ containing the large labels. Give each label the weight $v_i=256 f_i$ and units in which it contributes mass $v_i/g$. There are $g$ labels on $L$. For $j$ outside and $i$ inside with $T(i,j)>0$, orthogonality gives $v_i v_j\le1$. Therefore, if $S_j$ is the incident sine mass on $L$,
$$
v_j S_j =\frac1g\sum_{i\text{ on }L} v_i v_j T(i,j)\le1.
$$
This bound works even for tiny nonzero costs. If $S_j\ge s>0$ for every exterior site, the compressed phase matrix now has second diagonal entry at least $(D-\min(1,1/s))/2$. A violation requires
$$
      2Ds^2\le F(2+\min(1,1/s)-D).
$$

For $13-1/256\le F\le15$ use the two fixed prices $1$ and $3/2$ of the plan. The required estimates for every equally spaced set of odd size $k\ge5$ on the circle, with arbitrary shift, are
$$
16\overline{p_1}\ge3.8,\qquad 16\overline{p_{3/2}}\ge4.75.
$$
The minimum occurs when one point hits $0,1/3,1/2,2/3$ by concavity in between. This should need just a short table as the limiting values exceed 4.05 and 5.02. For large $k$ use a chord sum on a fixed mesh to bound the integral from below and then an error $O(k^{-2})$ from the four upward corners. The order-three case with a layer at zero uses [thirds](../three/thirds.pdf). Without zero the minimum sine already exceeds 0.34.

For $15\le F\le15.4$ use the first Fourier coefficient of the convolution with the root shifts. The multiplier is at least $1-12\delta/F$ by the run bound, giving $s\ge5$. For $15.4\le F<15.7$ it gives $s>7.1$. These bounds should suffice with $D>\delta-1/256$. For higher $F$ use [the vacancy gap](vacancy.md).

The new estimate saves a more delicate intermediate argument. One part may be worth retaining independently. Set $A(t)=\sin^2(\pi t)/d(t)$ for $0<t<1/2$, and $A(0)=0$. Then $A\le2$. On a dependent triple, $\sum A\le5$ since their unsigned arguments have sum at most one. For an argument up to $1/6$ we have $A\le1$, and up to $1/4$ we have $A\le1.5$. With all three above $1/4$ use concavity of $2\sin^2(\pi t)$. With one argument $t\in(1/6,1/4]$ and two above $1/4$, concavity bounds the sum by $3\sin^2(\pi t)+2+2\cos(\pi t)\le5$. Assign $A$ to the unpaired steps. Every nontriple component costs at most four per unit of deficit. This improves the first multiplier bound to $1-10\delta/F$.
