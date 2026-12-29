# Preserving a small diagonal under an arbitrary pairing

December 29, 07:40 UTC. New route to the parity case. Work with random pairs of an affine phase $\ell(x)=u\cdot x+b$ and a point $x\in B_R$ drawn jointly. Let $W$ be the mean distance from $\ell(x)$ to an integer, $\sigma$ the root mean square under independent marginals. Expect
$$
     W^2\le C (d\log(2d)+\log K)\sigma^2,\qquad
     K=(R/r)^d\sup_y\Pr(|x-y|\le r)
$$
when $0<r\le R$ and $r\sup|u|\le1/16$. For dense separated lists $K$ stays bounded as $R$ grows. The slopes need no integrality. This would give a scale-free mean charge for disjoint bounded-length edges against global rms errors in squared distances modulo two, even at arbitrarily small errors.

## Argument to audit

Sample $m\ge\max(256,32d)$ pairs independently with bias proportional to the diagonal deviation $\eta$, restricted to $\eta\ge W/2$. Negate a phase as needed so the diagonal residual is positive. Write $F_{ij}$ for the centered representative of $\ell_i(x_j)$, $D$ for the diagonal, $G=D^{-1/2}FD^{-1/2}-I$. For an independent draw $X$ of a point put $e(X)_i$ equal to the centered representative of $\ell_i(X)$, $L=\mathbb E\|D^{-1/2} e(X)\|^2$. If $W^2\ge4096m\sigma^2$, some sample satisfies
$$
     \|G\|_F^2+mL/W\le 6m^2\sigma^2/W^2\le m/640 .
$$

Send $m$ uniform independent bits $A_i$ by the noisy sum $Z=X+\sum_i A_i x_i$. Observe $Z$ to within $r$, and the Hamming weight. After subtracting the known intercept contribution and the row centers, the observed phase vector modulo one equals
$$
   e(X)+F(A-1/2)+Uw
$$
where $Uw$ denotes the slopes applied to the unknown spatial error with norm at most $r$. Each entry of $Uw$ is at most $1/16$ in magnitude. For most draws of $X$ the scaled noise has norm squared $\le W/160$. For most bit strings the unscaled off-diagonal error has squared norm at most $m/2048$. The diagonal costs at most $1/4$ per entry. Hence at most $m/32$ coordinates wrap. Reveal their locations.

Split $G=G_0+G_1$ with $\|G_0\|_{\rm op}\le1/2$ and $\operatorname{rank}G_1\le m/160$. Apply $D^{-1/2}(I+G_0)^{-1}D^{-1/2}$ to the observed representative. The noise now has squared norm $\le 8/160$, so cannot change any sign. Treat the other errors as arbitrary vectors in the sum of the three known subspaces for spatial error, wrapping and $G_1$, transformed the same way. All bit strings are sign patterns of points on an affine space of dimension at most $d+m/32+m/160$. Hyperplane counting gives exponentially fewer than $2^m$ possibilities, even after paying for the locations of the wrapped entries and the Hamming weight.

For fixed bits the probability of arriving in any one radius-$r$ ball is at most $K(r/R)^d$. Cover the whole observation range by at most $(3(m+1)R/r)^d$ balls. This gives the desired bound by choosing $m$ large enough. A side advantage over small diagonal thresholds or dyadic grouping is that the number of possible signs does not depend on the range of the diagonal deviations.

## Packing application

For an ordered edge $(p_i,q_i)$ use $\ell_i(x)=(|x-q_i|^2-|x-p_i|^2)/2$ and $x_i=p_i$. There is an analogous estimate for prescribed cross inner products or signed differences. Check the density requirement with unions of matching pairs on a sparse transverse string. Try to make the logarithmic dependence on concentration sharp.
## Extension at 07:45 UTC

The bounded-slope restriction can be removed entirely for dense sets on **both** sides. Use balanced bits and center the sums. Add the expected squared norm of the probes from independent rows against the sampled columns to the smallness conditions. Then every pair of good outcomes $Z,Z'$ has $|\widehat\mu(Z-Z')|$ large, where $\mu$ is the row marginal. The large spectrum has small integrated volume by the Gaussian identity. Each good outcome brings a whole ball of radius $1/(32a)$ into the estimate, where $a$ is the radius of the row set. Use the affine-subspace counting argument inside each ball. This makes the loss from the slopes cancel. An offset on each column can enter as one nuisance coordinate and an extra four bits.

Intended constants. In dimension 16 with both sets separated by at least two and at least $R^{16}/1024$ points in a radius-$R$ ball, any one-to-one pairing has mean phase error at most $1024$ times the rms for random independent points. The errors in all entries can thus be covered simultaneously by a sum of row and column costs with the same bound on their mean sum. A sparse example of $m$ pairs is
$$
      (2^j,0),\quad (2^j+2^{-j-1},3),\qquad 3\le j<m+3.
$$
Match each pair. The half squared distances in these pairs deviate from integers by almost one half, the independent mean square is $O(1/m)$. Thus the logarithmic dependence of the squared constant on the inverse densities is necessary even for squared distances on one packing.
