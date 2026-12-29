# Can we get the sign to second order?

29 December, 14:45 UTC. [The first derivatives](../jet/jet.pdf) are no longer a barrier. Test the stronger condition that the signed matrix itself contracts on square sums. At a coincidence $X=Y=L$ the matrix is the identity. Move $X$ by the flow of any infinitesimal isometry $u(x)=Ax+b$. The first derivative is skew, with a contact coefficient $p\cdot u(x)/3072$.

For a real finitely supported column $f$, put $g(x)=f(x)u(x)$. The second derivative uses a negative Hessian sum on $g$ and the squared divergence $\sum_x|\sum_p p\cdot g(x+p)|^2/3072^2$. The full sign follows if for every character $e^{it\cdot p}$ on $L$ and every unit $z$,
$$
  \sum_{p\in L}(1-\cos(t\cdot p)) z^T D^2 C(p)z
    > \left(\sum_{p\in S}\sin(t\cdot p)\,p\cdot z\right)^2/3072^2
$$
except at the trivial character. Here $S$ denotes the 4320 contacts.

The directional fit can be reduced to the 480 roots in a scaled $D_{16}$ subset. It gives the coefficient $1/8$ of [the Korn estimate](../../../korn/korn.pdf) on the full contact list with a new positive correction for exactly this squared divergence. On each further shell choose paths in contact steps equivariantly. The conditional covariance of the endpoint given a step is scalar on the perpendicular space. A rough cost appears to be about 0.000130 versus 0.000140 available. Prove the cost using the theta integrals for the signed function, with a separate elementary argument for the infinite tail.

Even a positive answer only treats the second derivative at the identity. It would also give contraction under small translations uniformly on all finitely supported columns. No nonidentity rotation is a small global displacement. Test the full displacement torus separately.
