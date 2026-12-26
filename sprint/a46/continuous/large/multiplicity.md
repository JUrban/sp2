# Multiplicity with the variable cutoff

Repeat [the cluster multiplicity proof](../clusters/multiplicity.md) with $D=3/5$, $T=113/100$ and $V=9/16$. The three original retained sites lie in distinct clusters. A site $p$ above radius $D$ has a companion $s$ in its cluster on the supporting side. For $X=|p-s|^2$, $x=|p-z|^2$ and $v=|s-z|^2$ we now have
$$
 d<x\le1/2-(9/10)(X-1),\qquad
 x\le v\le x+X(1-\sqrt{2x})\le d+T(1-\sqrt{2d})<V.
$$
The angle at $z$ is at least $\pi/2$ as before. The upper-radius justification only uses $V$ and the negative triangle lower bounds, so carries over.

For two or three companions apply the identical dynamic program with the new radius bounds. In [check.py](check.py) the test `multiple` uses 128 closed subintervals for each gap bound from $1/2$ to one, with successive indices through three distinct clusters summing to at least $126$. In a one-companion test with the two paired sites separated in the cyclic order use the same test `split` with the new $T$.

With a single companion and cyclic order $p,s,q,r$, the revised test `adjacent` uses $a=h_{sq},b=h_{pr},c=h_{qr}$. They satisfy
$$
 c\ge\max\left(3/2-a,\,3/2-b,\,5/2-a-b-\tfrac12(1-\sqrt{1-7(X-1)})\right)
$$
by conditions 2 and 3. Use the same angular sum as in the earlier cluster proof while skipping boxes where even the smallest $x$ exceeds the cutoff at the smallest $X$. All directed comparisons pass. Thus the cyclic order of any three retained sites and their required companions is impossible.
