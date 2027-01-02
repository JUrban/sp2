# Can we reach every periodic even optimum?

January 2, 08:48 UTC. The [triangle cancellation](../star/README.md) gives a clean contact Hessian estimate without a lattice. To apply the [soft endpoint inequality](../README.md) we need to transport the longer displacement differences to contacts. A step subtracting a contact $p$ from a displacement $d$ is legal when based at its start, but the next step sees a different star.

Select $p$ by probabilities proportional to $j^2(j^2-1)(j^2-4)$ at positive integers $j=p\cdot d$. This forces strict descent in squared length. The normalization is independent of the edge by the seven-design property. The marginal of the first edge is uniform for the same reason. To bound the load on the second, shorter edge, now reverse the first step and use the star at the new root. Its projection moments still control the multiplicity. For the few lowest shells retain the longitudinal information as well. This argument uses no addition closure. At large squared radius use the finite number of site types and short paths.

Prove the Hessian estimate first and check the infinite tail. The nonlinear Taylor remainder should then carry over. The sign of this energy away from all the known optima remains the main issue.
