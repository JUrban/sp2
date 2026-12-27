# Squared cutoff 14

Continue [the reflection argument](../annulus.pdf). Everything here is subject to review. Write $D=\sqrt{14}$ and assume squared distances even below $D^2$. The new shell $(14,16)$ does not need a pointwise envelope for the density inequality, since $F$ is negative there. We still give it the same positive weight $H$ in reflection. The intended equalities and positive tolerance will follow exactly as in the previous paper. Four things change.

## Contact identity

Inner products of distinct contacts belong to $[-4,-3]\cup\{-2,-1,0,1,2\}$. For a fixed center, put an edge on the unpaired contacts $u,v$ if $u\cdot v=-3-t$ with $0<t<1$. Define $r(t)=R(-3-t)/R(-4)$ and $A$ as the total of $r(t)$ on ordered edges. As in the previous paper
\[
  \mathcal D+\mu(U-A)=n\delta,\qquad
  \mu=540\cdot36/43,\qquad \mathcal D=\sum_{i=1}^7 b_i\|M_i\|^2.
\]
At a vertex of degree $k$, the sum of the incident $t$ is at most $f(k)=\sqrt{8k(k+1)}-3k$, by bounding the norm of the sum of its neighbors. Hence $k\le7$. The ratio $r(t)/t$ increases to one, so $A\le U$ and $n\le4320$.

First, $A\le167$. While the graph has edges choose a vertex of minimum positive degree and discard it and all its neighbors. If the degree is $k$, the lost undirected weight is at most $k f(k)\le2.6$ since $f$ decreases. The chosen vertices are pairwise integral. Each is outside the integer span of its predecessors, since a remaining neighbor pairs integrally with all predecessors. The covolume of the even lattice generated in its own span is at least one, at most doubles in an independent step, and at least halves in the sense of decreasing by a factor at least two in every dependent step. Thus at most 32 steps occur.

Second, when $\delta<80$ we have $t\le.4$ on every edge. If $u\cdot v<-3.4$, put $h=u+v$ so $q=|h|^2\in(0,1.2)$. For any other contact $w$, either $h\cdot w$ is integral, or one product (say $u\cdot w$) is less than $-3$. In this case $v\cdot w>1$ by the Gram estimate, thus $v\cdot w=2$. Hence $h\cdot w\in[-2,-1]$. Accordingly $Q(h\cdot w)\le0$ except possibly for $u,v$, where $Q(x)=x^2(x^2-1)(x^2-4)$. On $u,v$ we have $h\cdot u=h\cdot v=q/2$. Apply the contact harmonic estimate to $Q(\sqrt q\,z)/q$, where $z=w\cdot h/\sqrt q$. Its spherical mean is $(2-q)(3-q)/6$. Even after subtracting the two exceptions, Cauchy--Schwarz forces a deficit at least 80. The comparison reduces to a univariate polynomial in $q$. Hence $A\le.32 U$ for $\delta<80$, since $r(t)/t\le .39$ when $t\le.4$ and the incident sum of $t$ is at most $\min(.4 k,f(k))\le .8$.

## Angular annuli

To replace the large annular constant of the first paper, average the Blichfeldt inequality on three spheres centered at the origin. Their radii are $3.52,4.30,5.03$, with multipliers $32,1.5,.1$ respectively. For radius $R$, a packing point at $d$ contributes
\[
 B_R(d)=dR\frac{2^{14}}{\pi\binom{14}7}
 \int_0^a(a-v)(2v-v^2)^{13/2}\,dv,
 \qquad a=\frac{(2-(R-d)^2)_+}{2Rd}.
\]
The weighted sum dominates $H(d)$ between $D$ and $5.5$. For a lower bound take the cubic Taylor polynomial of $(1-v/2)^{13/2}$ at zero. The tail beyond $5.5$ adds less than $.11$ to the sum by the previous estimate. This gives an annular constant **34** for all the angular inequalities, now using cosines at least $.925<\sqrt{6/7}$.

## Incoming terms

For each reflected pair with new origin $0$ and step $s$, the center $s$ must be present in either type. If $|s-y|^2\ge14$, allow both incoming terms as before. If $|s-y|^2=12$ allow only the $j=2$ term. In that case the two squared lengths sum to 32. In all other cases neither term is possible, since $|2s-y|^2=2|s-y|^2+8-|y|^2<14$ if $|s-y|^2\le10$ and $|y|^2>14$. This extra restriction is essential. The new polynomial certificate should have $T_0=6.96$ and harmonic coefficient below 51.

## Final comparison

Take $\epsilon=.15$ for Young's inequality on the harmonic error. Its coefficient on $\mathcal D$ is at most $.67$, since $34\cdot51/(4\cdot4320\epsilon)<.67$. The unpaired cost is at most $34\cdot6.96\cdot1.0001\,U$. For $\delta<80$ this is at most $.78\mu(U-A)$. For larger $\delta$ use the absolute error 167 on replacing $U$ by $U-A$. These two costs together are then at most $.785\cdot4320\delta$. This leaves a strict margin for the rounding and reflection errors.
