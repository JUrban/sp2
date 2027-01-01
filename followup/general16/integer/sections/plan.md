# Projecting a packing with eight periods

January 1. Let $P$ have separation two in $\mathbb R^8\times\mathbb R^8$. Suppose it is invariant under a full lattice of translations in the first factor, of covolume 32. Keep one point per orbit, remembering multiplicities in the second factor.

**Sharp projected theorem to write up.** In dimension eight take a multiset with integer squared distances in which no three occurrences have all mutual distances at most one. Its number density is at most two. This includes every projected multiset above if the projected distances are integral in square and the horizontal torus has no triple separated by $\sqrt3$. Test the two horizontal lattices $\sqrt2 D_8$ and $\sqrt2(E_7\oplus A_1)$, both index two in $\sqrt2 E_8$. No grid condition is needed on horizontal positions. Every such rank-eight period result works without periods in complementary directions.

1. For a multiset of unit roots on a vacancy use that the graph of positive products has no triangle. A vertex at multiplicity two has no further neighbors. A singleton has at most four, since the neighbors have product one half with it and are pairwise nonpositive. Combine the two moment bounds to give at most $4n$ roots in dimension $n$. An occupied vacancy has a sharper count. In the full E8 case average $16m_0+m_1\le32$.
2. All projected differences multiplied by $\sqrt2$ generate an even integral lattice. For each irreducible component $R$ of its root system use $2n m_0+m_1\le4n$ counting only the roots of $R$. For $D_5,D_6,D_7,E_6,E_7$ the component has to split off a sparse enough complement. Project to its orthogonal complement. A nonzero projected vector of squared length below two lifts through $R^*/R$ to an additional root. For $E_8$ the local count suffices. For only $A_n,D_4,D_8$ components use a largest root clique and a coloring with that many colors. A color class of the lattice has projected minimum at least $\sqrt2$ so Viazovska's theorem applies. This also covers the case with no roots.
3. For $D_8$ the circle distances in a purported far triple have total sum at most one per coordinate before correction for parity. At all three displacements the largest coordinate must exceed $2/5$, so the parity correction is below $1/5$. If one largest coordinate exceeds $9/20$ the sum of corrections is below $1/2$. Otherwise sum the circle distances multiplied by $9/20$.
4. For $E_7$ the nearest alcove argument gives $d(x,E_7)^2+d(x,h+E_7)^2\le3/2$ whenever $d(x,E_7)\ge1$, for $h$ the nonzero dual class. The $A_1$ circle then rules out a far triple. Check the alcove inequalities directly with rational numbers.

## Different first test

[The script](project.py) tests a separate one-slice inequality. Work with two copies of $E=E_8/\sqrt2$. Keep only points projecting onto a fixed unit sphere of 240 roots in the first, and take periods $4E$ in the second. Want at most 4096 points in this slice in an approach by counting at the center as well as on the sphere. The second displacement runs through the ten Weyl orbits as in the [torus test](../torus/README.md). Multiply its Fourier kernels by root zonal functions through degree four. Even requiring both orientations of each chosen root at a single projected site and even squared distances throughout, this LP allows about 5461.33 numerically. See [the log](project.log). No claimed packing follows. To repeat from here run with NumPy, SciPy, CVXPY and Clarabel.

~~~sh
PYTHONPATH=../outer python3 -B project.py
~~~
