# Index-four proof route

**Historical sketch.** The [completed proof](smallperiods.pdf) includes index three and replaces the separate root-system bounds with the [weighted theorem](../roots/weighted8.pdf).

Let $E=E_8/\sqrt2$. Allow any packing in $E\times\mathbb R^8$ with integer squared distances in the vertical projection. Require just the horizontal periods $\sqrt2 J$, where $J$ is any index-four sublattice of $E_8$. No vertical periods needed. Keep one projected occurrence per horizontal orbit. Target vertical number density 4 because horizontal covolume is 64.

1. For the [integer checks](check.log), the horizontal quotient has 1024 elements. No five are mutually at squared torus distance at least three. Thus the vertical multiset $Y$ has no five occurrences mutually within one. After the reduction of [the earlier theorem](../projected8.pdf), all but the scaled E8 grid follow by counting cliques. For a root component $D_n$ use $n$ vertices. For $E_6,E_7$ use a longest chain of simple roots, giving 6, 7 vertices respectively. For $E_7$ in the covolume-two case use its $A_7$ subsystem, or embed the direct sum with $A_1$ in $E_8$. Any other case attaining four must embed in $E$, too. Check the equality caveat when writing up.
2. On $E$, $m(z)$ counts projected occurrences and $d(z)$ counts projected occurrences one step away. At an occupied position show $16m+d\le64$. With four, three or two occurrences, the no-five rule gives $d\le 0,16,32$ by the orthoplex and the triangle-free sphere lemma. At a singleton require $d\le48$. The eleven exact certificates concern this one case only.
3. At a singleton, horizontal labels of its unit neighbors are in the set $F$ of displacements of horizontal squared distance at least three. A pair of them at labels $a,b$ and vertical squared chord $j$ needs $D(a,b)+j\ge4$, with $D$ the squared distance truncated at four. This includes $a=b,j=4$. For each of five normalized zonal harmonics on $S^7$, the certificate gives an **integer matrix of vectors** indexed by $F$. Add their Gram entries times the respective harmonics divided by $10^{12}$ to 1. This kernel has pair sum at least $d^2$, nonpositive off the diagonal and diagonal strictly below 49. The search in commit 1ef53b6f incorrectly counted a pair with $a=b,j=4$ as a repetition. The checker caught this, the normalization was corrected, the logs replaced and the new Gram matrices pass on all pairs.
4. Only occupied positions need be counted. On the 240 unit roots let $A_{rs}=1_{r\cdot s=1/2}$ and $P$ interchange opposites. Then
$$
     A+4I-J_{\rm all}/4=(r\cdot s)_{rs}+2((r\cdot s)^2-1/8)_{rs}+(I-P)
$$
is positive semidefinite by Gram matrices. For $c_r=m(z+r)$, each unit step is a difference of 56 ordered positive-product pairs, so
$$
 \sum_z m(z)(16m(z)+d(z))=
 \sum_z\left((m(z)+d(z)/16)^2+
   c^\top(A+4I-J_{\rm all}/4)c/64\right).
$$
Cauchy gives mean at most 1/4 since $\sum_z(m+d/16)=16\sum_zm$. This recovers the [known minus-sixteen spectral bound](https://arxiv.org/abs/1907.09751) by a short sum of squares. Equality gives opposite counts throughout the grid, hence periods $2E$ in the projection. Five of the period types give $d<48$ for singletons. Then no singletons and no triples at one site, so halving gives the two-sheet count.

This covers a sparser period subgroup but adds a horizontal grid condition relative to the index-two result. It does not settle the no-period problem on $E^2$.
