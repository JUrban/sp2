# A parity count outside the maximal even lattice

## Target

In dimension sixteen let $P$ satisfy the complementary bands or their reversal. Require $q|x-y|^2/2$ integral for one odd positive integer $q$, with no prescribed grid. Prove the sharp bound and the same $4095/4096$ gap as on the [odd grids](../oddorder/roots.pdf).

After translating a site to zero, use $M=\mathbb Z P$, $K=M\cap M^*$, $g^2=[M:K]$, $D=[M^*:K]=a^2 n$, $a$ a power of two and $4\nmid n$. Then $qM\subseteq K$, $K$ even, $\mathrm{covol}(K)=g\sqrt D$. Let $B$ be the product space $K/2K$ modulo its radical. Its dimension $R$ is even and $2^R\ge2^{16}/a^2$. A site has both a label in $M/K$ and a parity $w=[qx]\in B$. On each label these parities have equal available density.

## Counting occupied parities

Use masses equal to 256 times number density. Let $e=1/\sqrt n$. The usual estimates as in [thirds](../three/ternary.pdf) give at most $3e$ mass on labels occupied to fraction at most $a/256$. Translate so zero has a larger label. The large labels lie in a maximal totally singular subgroup $S$ for the form $|x|^2/2\bmod1$. Its preimage $L$ in $M$ is even integral with determinant $\Delta=D h$, $h$ odd. Write $V=\sqrt\Delta$, $F$ for the mass on $L$, $Y$ for the remaining mass.

* **One parity.** On sites of fixed $w$, the character table at $t=1/2$ has the same norm bound in label space as at $t=1$. Indeed the phase $e^{-\pi i x\cdot y}$ is a character at $(q+1)/2$ times $(-1)^{qx\cdot y}$ with exponent parity given by $w\cdot w$. Each available fraction is at most $2^{-R}$. Sum $1\le\Re E_1+2|\Im E_{1/2}|$ over sites of this parity. Their mass is at most $3\cdot256/(2^R\sqrt D)\le3ae/256$.
* **Number of parities.** For a label $i$ inside $L$ with fraction $f_i>0$, all exterior sites incompatible with $i$ together use at most $1/f_i$ parities. In fact for each exterior site, the cross squared distances to this label are constant modulo four. Thus mixed differences make the exterior parities orthogonal up to translation to the span of parity differences in label $i$. This span has size at least $f_i 2^R$.
* If every outside site is incompatible with mass at least $A>0$ on $L$, each exterior parity uses up at least $A$ of the total budget $256/V$ by the second count. Hence $Y\le3ae/(VA)$. With $m=\lceil16/V\rceil$, use $F\le256/(Vm)$ and $A\ge F-256/(Vm')$ where $m'$ is the least integer at least $m$ with an odd divisor larger than one. Indeed the compatible part is empty or lies on a layer of odd index at least three, and the rounded occupancy bound applies there separately.

## Proposed finish

Assume $F+Y>16-1/256$, hence $F>12.99$ and $\Delta<400$. The resulting comparisons appear to leave powers of four and eleven additional determinants. For the latter the root lower bound, even with the degree-57 certificate alone, forces an impossible rank or determinant. For powers of four embed $L$ in an even unimodular lattice $U$ by the earlier argument. Then $P\subset U/q$ since $qM\subseteq K$. This is an odd grid with parameter $q^2$.
