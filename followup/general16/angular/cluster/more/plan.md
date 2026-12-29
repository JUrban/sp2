# Can we reach 21 points in dimension sixteen?

29 December, 18:25 UTC. The [first proof](../cluster.pdf) loses positivity when the residual weight $L$ reaches one. Its rounded matching only gives $L\le22/21$ here. A more careful argument seems to work. Use a *maximum-weight* matching of five edges. Keep the joint inequality on $L$ and the shortfall $g$, and use the exact coefficients for the pair differences in $H$. Allow excess $\epsilon\le .001$.

The total projection loss is at most $.525$. For a residual edge of weight $x$ joining two pairs of combined weight $T$ we have $T\ge x$ since we could swap, inserting a zero weight edge if needed. These three edges are a path. Their contribution to the loss is at least
$$
 x+T-\sqrt{x^2+T^2},
$$
using the sum of positive eigenvalues. The same applies with only one matched edge incident. Hence each $x\le .9$, also true for a residual edge joining two singles by the exchange bound. Moreover if $x\ge .75$ joins two pairs then $T\le1.25$.

For $L+1.8g\le1.05$ with all edge weights at most $.75$, the vertices have at most two nonzero residual edges. If some weight exceeds $.75$, designate that one and use vertices at either $.75$ or $.9$ with up to one more residual edge. For a designated edge between pairs $i,j$ subtract $(\delta_i+\delta_j-.75)/16$ from the trace gap before applying convexity. This is safe at the actual data, and helps at the previously worst vertices. Floating point tests suggest slack at least one twentieth of the first trace. Need exact arithmetic and review of the vertex list.
