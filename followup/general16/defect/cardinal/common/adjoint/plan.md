# Can we include the moving shared sites?

December 29, 19:16 UTC. In the [common-grid theorem](../common.pdf) the disjointness assumption enters twice. The linear term involving $J$ is no longer small at shared sites. In the nonlinear part a jump into a shared site can change the displacement without directly changing $g=fd$. Test the first issue separately.

## Proposed matrix test

On $M=D_{16}^+$ or $E_8\oplus E_8$ let $\phi_j(t)=\sum_{|v|^2=j}\cos(v\cdot t)$, and put
$$
 K=1+\phi_2/32,\qquad F=480+30\phi_2+\phi_4,\qquad
 G=4800 K-F,\qquad U=1080 K I+\nabla^2 F.
$$
Seek
$$
        (\nabla F)(\nabla F)^T\preceq
          32000 K(U-G I/8).
$$
A positive answer would pay for both the sampled derivatives and the mixed term, by extending the test on $X$ to a convolution on $M$. The cost of the new derivative correction uses $1/3072^2$. The available coefficient from the Hessian is about $0.003724$, with a loss of about $0.000457$ times the scalar contact energy. On retaining only support on $X$, $G$ is exactly the scalar contact Laplacian and $U$ its longitudinal version. Check the tail arithmetic including directions with large longitudinal component.

At $K=0$, $F$ and its first two derivatives vanish by the character calculation. Near the origin of the frequency torus $U$ and $G$ vanish to order two. Direct tests on a few axes and random directions looked favorable in both lattices. For the first case set $u_i=\cos t_i$, $s=\sum u_i$, $b=\sum(1-u_i^2)$, $d=\sum u_i(1-u_i^2)$, $e=\sum(1-u_i^2)^2$. Then $16K=s^2+b$, and the integral part of $F$ is
$$
 \tfrac23s^4+\tfrac43s^2+4bs^2+2b^2-\tfrac{16}3ds-4e.
$$
Add $2^{15}(\prod\cos(t_i/2)+\prod\sin(t_i/2))$ for the remaining part.
