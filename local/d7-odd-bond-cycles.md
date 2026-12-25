# Odd cycles of arbitrarily short projected bonds in D7-fibered packings

Use minimum center separation $\sqrt2$ and let $d(t)$ denote distance to zero in $\mathbb R^7/D_7$. The [sharp theorem for four shift classes](d7-four-shift-fibers.md) partitions the planar base into two families, each of which has projected separation at least one. Such a partition fails for general continuous shifts. In fact, for every $\epsilon>0$ the graph of projected pairs at distance less than $1/2+\epsilon$ can contain an odd cycle in a periodic packing with complete parallel $D_7$ fibers. The value $1/2$ is the smallest admissible projected separation.

Let $\ell\ge11$ with $\ell\equiv3\pmod4$. Put $h=(1,0,\ldots,0)$ and

$$t=h+\frac{\ell-1}{2\ell}(1,\ldots,1)\pmod {D_7}.$$

We have $\ell t\in D_7$ because $\ell$ and $(\ell-1)/2$ are both odd. Place the shifts $it$, $i\in\mathbb Z/\ell\mathbb Z$, on a planar regular $\ell$-gon with side length $r_\ell$ given by

$$r_\ell^2=2-d(t)^2=\frac14+\frac{5}{2\ell}-\frac{7}{4\ell^2}.$$

The formula follows by rounding to the odd vector $h$ and correcting parity on one coordinate. The fibers over consecutive vertices are thus separated by at least $\sqrt2$ in the full packing, with equality for closest pairs in the fibers. We verify the remaining pairs according to their shorter polygonal step $k$.

For $k=2$, rounding $2t$ gives the odd vector $2h+(1,\ldots,1)$ with residual coordinates $-1/\ell$. Hence

$$2-d(2t)^2=1+2/\ell-7/\ell^2.$$

The squared second chord is $4r_\ell^2\cos^2(\pi/\ell)$. Using $\cos^2(\pi/\ell)>1-10/\ell^2$, its excess over the required squared length is greater than

$$8/\ell-10/\ell^2-100/\ell^3+70/\ell^4>0\qquad(\ell\ge11).$$

For $k=3$, rounding gives the even vector $3h+(1,\ldots,1)$ with residual coordinates $1/2-3/(2\ell)$. Thus $2-d(3t)^2\le1/4+21/(2\ell)\le53/44$. The third chord equals $r_\ell[1+2\cos(2\pi/\ell)]$. It exceeds $5/4$ since $r_\ell>1/2$ and $\cos(2\pi/\ell)>1-20/\ell^2\ge101/121>3/4$. Its squared length therefore exceeds the required value. For all $4\le k\le(\ell-1)/2$ the chord is no shorter than the fourth chord, whose length is

$$4r_\ell\cos(\pi/\ell)\cos(2\pi/\ell)>2(116/121)(101/121)>\sqrt2.$$

These inequalities use $\pi^2<10$. Every pair in the motif is therefore admissible. Repeat the planar motif and its fiber shifts with sufficiently large rectangular periods to leave distance at least $\sqrt2$ between motif copies. This gives a periodic packing with a projected odd cycle of edge length $r_\ell\to1/2$. It rules out a general bipartition that makes all projected same-class distances at least one, or even any fixed distance greater than $1/2$. The periodization is sparse and yields no improvement of the packing density.
