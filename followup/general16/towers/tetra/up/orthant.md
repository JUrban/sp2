# How much angular information is necessary?

At exact input one may require just a common positive axial frame, with 35 downward displacements $(-v,-1)$ where $v$ is in the positive orthant of $\mathbb R^{15}$. Distances to the forward axial neighbors of the target imply $v_i\le1$. Thus we need to understand
$$
      v\in[0,1]^{15},\quad |v|^2=3,\qquad v\cdot w\le1\quad(v\ne w).
$$
A set of 35 binary vectors is the triple system. In adjacent frames the signs can be synchronized by nonnegative cross products between the two orthonormal bases, since such a matrix is a permutation. A positive lower bound on the product of the distinguished axes then fixes that one too.

## A trace check

Suppose there are 35 vectors. Let $\lambda$ be the top eigenvalue of their second moment matrix. The all-ones vector gives
$$
  \lambda\ge {1\over 15}\sum_v\|v\|_1^2\ge 21.
$$
The inequality $t^2\le t$ off the diagonal and the Gram matrix give
$$
     \lambda^2+\frac{(105-\lambda)^2}{14}
         \le 210+35\lambda.
$$
Consequently $\lambda\le77/3$, $\sum(\|v\|_1^2-9)\le70$ and the total $\sum_{v\ne w}(v\cdot w)(1-v\cdot w)$ is less than six, counting ordered pairs.

A quick consequence uses an extra gap excluding $v_i$ between $1/3$ and one. If $v$ is nonbinary it has at most two ones. The remaining squared norm gives $\|v\|_1\ge5$, so at most four vectors are nonbinary. Any nonbinary vector has at least one unit entry as $15/9<3$. All pairs joining this position to another positive entry must be uncovered by binary triples. At the position there must be at least ten such pairs. Yet at most eight can be missing since the remaining triples are pair disjoint and there are at most twelve uncovered pairs altogether with even degrees. Check this last count carefully before use. Can we remove the gap altogether?
