# New displacement thresholds without classifying the reference

05:16 UTC. Work with any nonempty reference of minimum distance two, all squared separations even, all stars of size 4320. The elementary spherical count gives antipodality and a spherical 7-design. Hence in every direction there is a step with projection at least one, by the fourth and sixth moments. Moving greedily towards any site at distance greater than two strictly decreases distance, by at least $1-o(1)$ far away. This proves connectivity, a bounded covering radius and paths of length at most $(1+\epsilon)|x-y|+C_\epsilon$. Thus no vacancy geometry or classification is needed. The step set is finite since the inner products of differences are integral and one star spans. For density use either the modular bound or a direct summation argument. The new estimate itself compares upper densities to the initial upper uniform density. Use the matrix bound $\kappa=41/216$ on all contact edges, with $4/9$ on the affine part by fourth moments. The periodic deformation cutoff becomes $\kappa$.

For a nonperiodic placement, take a rescaled affine limit as in the earlier Korn paper. With $A=I+T=U(I+B)$, step $v$, contact error $e$ of norm at most $d$, put $\xi=U^\top(e-Tv)$ centered given $v$. Let $r=|Bv|/d\le2$, $s=|Tv|/d\le1$, $t=E(|\xi|^2\mid v)/d^2\le1-s^2$. Then $|\xi|\le (1+s)d$ and
\[
  \frac{E(|Bv+\xi|^4\mid v)}{d^4}
    \le r^4 + (6r^2+4r(1+s)+(1+s)^2)t \le 13r^2+4t.
\]
Use Young's inequality on $4r(1+s)$ with budget $4-(1+s)^2$ to leave coefficient at most
$6(1-s^2)+4(1+s)^3/(3+s)\le9$ on $r^2$, besides $r^4\le4r^2$. Thus the earlier argument with $a=2d-d^2/2$ gives the coefficients $4/9-d-3d^2$ and $\kappa-d-3d^2/4$. The second vanishes at $d_*=2(\sqrt{1+3\kappa}-1)/3$, about 0.16851646. The first divided by $a$ there exceeds $7/12$. Prove quantitative motion rigidity along sequences of balls at density $1/16$ for $d<d_*$. Check the endpoint, exploiting strictness in the matrix operator on compact frequency sets away from the zero mode.
