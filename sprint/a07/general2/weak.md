# A two-site component obstructs redistribution along weak edges

For any projected gap cutoff
$$
 1/2\le h<\sqrt{5/4-1/\sqrt2}\approx0.73681,
$$
**even redistributing the full ordinary areas arbitrarily within each component of the graph of gaps at most $h$ cannot give $1/2$ per site**. This includes the natural weak cutoff $1/\sqrt2$. The example is a four-shift packing and concerns a particular allocation method. It does not obstruct the target density itself.

Write $w=(1/2,\ldots,1/2)$ and $e=e_1$. Put $c=\sqrt2/4$, $q=(c,c)$, and
$$
 U=\{(0,0),(0,1),(1,0),(1,1)\},\qquad a=(-63/65,-16/65).
$$
Use the five sites $A=U\cup\{a\}$ and their reflections $B=\rho(A)$ under $\rho(x,y)=(c-y,c-x)$. This reflection exchanges zero with $q$. Place complete $D_7$ layers above $A$ with shifts zero at $(0,0),(1,1)$ and $e$ elsewhere. Above $B$ use the corresponding shifts increased by $w$.

## Separation

Within each list the required projected squares are two for equal labels and one for opposite parities. The unit square satisfies these conditions. Also $|a|=1$ and the squared distances from $a$ to $(0,1),(1,0)$ both exceed two. Between lists the internal squared gap is $7/4$, so the projected distance must be at least $1/2$.

* On $U\times\rho(U)$ each coordinate of the difference has magnitude at least $c$. The squared distance from $0$ to any member of $\rho(U)$ except $q$ is at least $c^2+(1-c)^2=5/4-1/\sqrt2$.
* Between $a$ and $\rho(U)$, a first coordinate $c$ of the second site gives separation exceeding one. When its first coordinate is $c-1$ and the second is $c$, the vertical separation exceeds $1/2$. For the remaining site $(c-1,c-1)$ the squared gap is $213/260-51\sqrt2/130>1/4$. The same bounds apply by reflection between $\rho(a)$ and $U$.
* The gap between $a$ and $\rho(a)$ exceeds one.

Thus $0,q$ form an entire component for every stated $h$.

## The cut at one corner

The four bisectors from zero to $\rho(U)$ alone enclose a quadrilateral with vertices
$$
 (c-1/2,\pm1/2),\qquad (\pm1/2,c-1/2).
$$
Indeed consecutive bisectors meet there by substitution. Its perpendicular diagonals both have length one, so its area is $1/2$. But at the left vertex $z=(-1/2,c-1/2)$ we have
$$
 2a\cdot z=\frac{79-32c}{65}>1=|a|^2
$$
since $c<7/16$. The additional bisector removes positive area. Both full ordinary cells therefore have area strictly below $1/2$ by reflection. The obstruction can be repeated at a large period. A boundary error of order perimeter cannot repay the combined deficits of a positive spatial frequency of these components.

A rational variant takes $c=17/48$. [The exact checker](weak.py) verifies the gaps, the same component at cutoff $0.736$ and the area $220691/441894<0.49943$ at each endpoint. Run `venv/bin/python -B sprint/a07/general2/weak.py` from the repository root.
