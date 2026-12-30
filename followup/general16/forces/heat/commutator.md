# A trace inequality for functions of the jump operator

08:16 UTC. Suppose $P$ is a symmetric stochastic matrix supported on
contacts of a periodic packing, using the full infinite cover. Let
$\tau$ denote trace per vertex. Multiplication by the coordinate
$x_j$ is $X_j$. Then
$$
     \sum_j[X_j,[X_j,P]]=4P .
$$
For any polynomial $f$ choose a primitive $G$ of $(f')^2$. The
divided differences give
$$
 \sum_j\tau(|[X_j,f(P)]|^2)\le 4\tau(P G(P)).
$$
Indeed $(f(s)-f(t))^2\le(s-t)(G(s)-G(t))$. Use the commuting
left and right actions of $P$ on the space of edge matrices, with
vectors $[X_j,P]$, followed by summation by parts. The left side
weights each entry of $f(P)$ in absolute square by the squared
physical distance of its endpoints. This contains information about
paths of arbitrarily many steps. On a lattice the commutators
$[X_j,P]$ commute with $P$ and there is equality.

With $f(s)=e^{t(s-1)}$, the right side is $2t(R(2t)+R'(2t))$.
Separation gives a lower bound of four times the off-diagonal
square sum. This alone is too weak at large time. The same method
should give a sharp error term in terms of physical four-point
data at degree two. Test what it says about the trace distribution
and conditional shell statistics.
