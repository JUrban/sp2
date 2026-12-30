# Can angular parity close the gap?

December 30, 02:19 UTC. Here is a different approach, independent of Fourier optimization. The four-function certificate at degree 27 is within $1.64\cdot 10^{-10}$. That is evidence to aim at equality.

Take every edge in the 14-cube. Its 2 endpoints and the 26 other neighbors of its ends each give a subset of the plane. On that copy of the plane put disks of radii $s=\sqrt{5/2-\sqrt2}$ at the endpoints and $r=1/\sqrt2$ at the others. Sum the disk area minus all pair overlaps, separately in each copy. This needs no assumption about triple overlaps. Counting per original label we get area $14\pi(s^2+13r^2)$. The target after overlaps is 224 per label, since there are $7\cdot2^{14}$ copies and the target density is 512.

At one site, account for the overlaps incident to it. Write $L(a,b,x)$ for the lens area for two disks at distance $x$. The nonzero weights for Hamming distance $k=0,1,2,3$ should be
$$
14L(s,s,x),\quad L(s,s,x)+26L(s,r,x),\quad 4L(s,r,x),\quad 6L(r,r,x).
$$
They start at projected distances $2,\sqrt3,\sqrt2,1$ respectively with weights $w_0,w_1,w_2,w_3$ about $0.461,0.348,0.916,1.712$. Tight is 4,0,28,112 such neighbors. The corresponding total is twice the allowed overlap.

Draw an arc centered at each direction, of half-width $\pi/4$ times its weight relative to its own maximum. Call a neighbor a triple, pair, singleton or repeat by the support of the binary difference. At every **fixed pair of indices** the arcs of the pair and triples containing it should be disjoint by separation. In the units of $\pi/2$ this gives 364 slots and pays all triples with value $w_3/3$ per slot. Each pair needs a premium $w_2-w_3/3$.

The important point is parity. At a fixed index $i$ and a ray, assign the 13 other indices using the arcs covering that ray. Each triple uses two and each pair one. Thus if zero or two pairs are present, there is at least one unused incidence. Three pairs should be impossible. Hence each index averages at most one pair per ray plus the unused incidences. This suffices since the premium is less than $w_3/3$. The deficit on missing and doubled arcs should also pay for repeats beyond four and for singletons. A singleton should force a whole interval where all 13 incidences are unused. A repeat at radius two needs at least a 45 degree angle with every near pair through $i$, and extra repeats should open gaps in the arcs of those pairs. Check all these inequalities analytically.
