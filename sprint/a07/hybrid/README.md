# A hybrid twofold Voronoi allocation

Let $R=1/\sqrt2$ and let $E$ be the selected pairs. For each site $p$ keep $z$ with $|z-p|< R$ if no nearer site is selected with $p$ and all sites nearer than $p$ are pairwise selected. Distances tied at $z$ can be ignored in area calculations. The retained sets have multiplicity at most two, because for three retained sites the two nearest of the three would have to be both selected and unselected.

## The full gap-dependent selection fails on seven sites

Use exactly the [gap-dependent selected pairs](../../a46/extended.md) and a common $D_7$ translation lattice. Put $h=e_1$ and $w=\tfrac12\mathbf1$ in seven dimensions. Assign shifts to the following sites.

| Positions | Shift |
|---|---|
| $p=(0,0)$ | $0$ |
| $(\pm1,0),(0,\pm1)$ | $h$ |
| $q=(99/100,99/100)$ | $(3/10)\mathbf1$ |
| $r=(0,1/2)$ | $w-h$ |

All planar and internal squared distances sum to at least two. This follows directly for the five integer positions, and $r$ has squared internal distance $7/4$ to every integer position. Site $q$ has internal squares $63/100$ to $p$, $103/100$ to a unit neighbor, and $88/100$ to $r$. The corresponding planar squares are $19602/10000$, at least $9802/10000$, and $12202/10000$.

The four unit neighbors are selected with $p$. Their bisectors restrict its retained set to $[-1/2,1/2]^2$, of area one. But none of $pq,pr,qr$ is selected. Their rounding sums are respectively $21/10,7/2,7/5$. For $qr$ the cutoff is $1+(15/16)(12202/10000-1)<7/5$. In the square, $q$ is closer than $p$ whenever $z_1+z_2>99/100$, and $r$ whenever $z_2>1/4$. Thus at least a right triangle of legs $1/100$ disappears. The retained area for $p$ is at most $1-1/20000$.

This defeats the fixed selection. Changing the selection can affect the test in either direction, since omitting edges incident to $p$ may restore some of its area.
