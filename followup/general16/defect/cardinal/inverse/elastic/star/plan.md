# A local identity that cancels on equilateral triangles

January 2, 08:38 UTC. The [elastic proof](../README.md) at the endpoint coefficient uses a strengthened Korn inequality on Barnes–Wall. For all periodic even optima the contact star is an integral antipodal seven-design. Can we prove the needed inequality from this local datum alone?

For a star write $P$ for normalized adjacency at product 2. At a root set $w_v=u(x+v)-u(x)$ and $f_v=v\cdot w_v$. Average over directed edges $v,t$ of the star. Then
$$
     J=\operatorname{av}[ f_v f_t - (v\cdot w_t)(t\cdot w_v)]
$$
has **zero global sum**. It is the product of two oriented areas on the same triangle. At each edge the averaged third vertex is its midpoint, so all terms cancel after expanding the second area. This gives an allowance to control local infinitesimal rotations.

Add a multiple of $J$ to a mixture of the longitudinal and full energies on the spokes and on the edges of the star. With the right coefficient the bilinear cross terms disappear. On the odd part the spectrum of $P$ is determined by cubic interpolation. On the even part use $T:f\mapsto v f_v$ and $T^* PT=2P$ to constrain the extra eigenvalues. Seek a sum of squares that works for every such star.
## January 2, 08:41 UTC. Collapse to an identity

The numerical optimization of the mixture appeared to stall at an inferior coefficient. I had omitted one more cancellation, switching the two ends of the same edge. In fact there is an exact identity. Average over all ordered contact triangles with increments $w_v,w_t$ from the first site. Write $f,g,h$ for the three longitudinal changes, $l=t\cdot w_v$, $m=v\cdot w_t$. Then $l+m=f+g-h$. The oriented-area cancellation gives $E(lm)=E(fg)$. Also $E(l^2)=(D+Q)/5$, where $D=E|w_v|^2$ and $Q=E f^2$. Expanding both sides gives
$$
      13Q=2D+20 E(fg).
$$
A degree-four positive kernel shows $14 E(fg)\ge -Q+15 E(\operatorname{av}_v f)^2$. Thus
$$
       101Q\ \ge\ 14D+150 E(\operatorname{av}_v f)^2 .
$$
No radial tails, no ambient grid and no large certificates. This should improve the old contact theorem for **all** periodic even optima and enables the endpoint energy test if we control the far shells on nonlattices. Also seek an approximate version on arbitrary well-connected contact graphs.
