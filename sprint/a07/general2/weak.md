# A two-site component obstructs redistribution along weak edges

For any projected gap cutoff $h$ with $1/2\le h\le0.736$, **even redistributing the full ordinary areas arbitrarily within each component of the graph of gaps at most $h$ cannot give $1/2$ per site**. This includes the natural weak cutoff $1/\sqrt2$. The example is already a four-shift packing. It concerns a particular allocation method and does not obstruct the target density itself.

Write $w=(1/2,\ldots,1/2)$ and $e=e_1$. Let
$$
 A=((0,0),(0,1),(-1,0),(1,0),(1,1)),\qquad
 q=\left(\frac{1-t^2}{2(1+t^2)},\frac{t}{1+t^2}\right),\qquad
 B=\rho(A),\quad \rho(x)=x+(1-8x\cdot q)q .
$$
Since $|q|=1/2$, the reflection $\rho$ exchanges zero with $q$. Place complete $D_7$ layers above $A$ with shifts $(0,e,e,e,0)$ and above $B$ with corresponding shifts increased by $w$. In either list the internal squared gap is zero for equal labels and one for the opposite parity. The planar integer grid, or its reflection, gives squared gap at least two for equal labels and at least one otherwise. Between lists the internal square is $7/4$.

[The exact rational calculation](weak.py) checks all cross distances are at least $1/2$, with the distances of either distinguished site $0,q$ to every site outside their pair strictly larger than the indicated cutoff. Their two projected ordinary areas agree by reflection.

| $t$ | Cutoff | Area at either endpoint |
|---|---|---|
| $5/13$ | $0.71$ | $7298410443757/14602506023040$ |
| $41/99$ | $0.736$ | $54000043511434306823240057/108000087636722298708989760$ |

Both areas are strictly below $1/2$. For the area calculation use the five cyclic normals $B_4,B_3,B_0,B_1,A_2$, indexing each list from zero. Their successive determinants are positive and the indicated quadrants give one turn. Each consecutive bisector intersection satisfies all nine inequalities $2z\cdot n\le|n|^2$. Thus these are the corners of the bounded cell, allowing the shoelace formula.

The pair is an entire component at each applicable cutoff. The example may be repeated at a large period without affecting the obstruction. For a finite-region proof even a boundary error of order perimeter cannot repay the combined deficits of a positive spatial frequency of these components. Run `venv/bin/python -B sprint/a07/general2/weak.py` from the repository root.
