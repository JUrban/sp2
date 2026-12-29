# Using movable contacts in finite moment problems

29 December, 18:17 UTC. Work after [the matching argument](../cluster/README.md).
Keep $\sqrt2$ separation, use $m=d+q+1$ and put $H=I-J/m$. The graph in these notes is the **complement** of the contact graph. Its weights are $B_{ij}=|x_i-x_j|^2/2-1$ for $i\ne j$, with row sums $D_i$. Minimize the sum $s$ over unordered pairs. Its affine equivalent is the sum $M$ of squared distances to the centroid.

At an optimum let $X$ have rows the centered points. Multipliers $\lambda$ on contacts give a Laplacian $L$ with $LX=X$ and stress $W=m(L-H)$ vanishing on the ones and on $X$. Its entries off the diagonal are at most one with equality on every graph edge. For each velocity $V$ maintaining all contact distances to first order, some such stress has $\operatorname{tr}(V^TWV)\le0$. Use Farkas on accelerations and a strict dilation to include singular frameworks. The stress can depend on the velocity.

From $W(I-B)=r\mathbf1^T$ one gets
$$
 W_{ii}\ge1+(D_i-D_j)/(1+B_{ij})
$$
on every directed edge. A vertex of degree greater than $q$ has a one-site velocity. Some stress thus has $W_{ii}\le0$, forcing all neighbors $j$ to have $W_{jj}\ge2$. The corresponding rows of $W$ lie on a common affine hyperplane, and by testing their diagonal entries each is an extreme point.

For $q=2$ and full span this proves maximum degree two. When $s\le3$ full span is automatic. Unless the matching wins, a component with first eigenvalue greater than one must also have second eigenvalue one. This requires at least four vertices. For a path, prove every stress positive definite on the two-dimensional dependence space. For a cycle use a largest edge, except for constant weighted degree. A positive stress on that space rules out too many edges by an infinitesimal motion supported on four distance errors. For constant degree on a cycle, try the same motion changing its row sums. The target survivors are a matching and a four-vertex path. The path leaves a simplex and forces two reflections in its facets.

Check the argument for dimension three and up, especially the four-cycle, the case of extraneous components and the signs in the motion test. Then try $q=3,4$ where the hyperplane argument alone does not suffice. The wider purpose is to control finite moment inequalities used in spatial averaging. The second moment problem alone cannot supply the infinite density theorem.
