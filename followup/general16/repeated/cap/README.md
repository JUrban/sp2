# Testing the geometry of two full caps

December 31, 13:12 UTC. [Program](probe.py) · [Output](probe.log) · [Previous one-cap experiment](../../defect/interpolate/full/even/quad/reverse/experiments/eight/README.md)

**Numerical result.** We tested a marked point against two incident caps on the same contact sphere, then also against caps seen from opposite ends of a touching pair. The first check excludes 204 of the 1073 profile pairs in the numerical calculation. The sampled LP still reaches the same 4553.6842 contacts per center, even with both tests. The desired bound here would be 4320. There is no realization claim and no proof by the LP.

## Model

This tests the special case where on every contact sphere all products are in
$\{-3,-2,-1,0,1/2,1,2,4\}$ and every contact has eight long neighbors (product $-3$). Other squared distances are integers at least four, excluding one modulo four. Work with unit balls. For example, take periodic center sets and average over all directed contacts. The objective is then the second moment of the contact count divided by the first moment.

At the origin let $x$ be a contact and $x_i$ its long neighbors. The roots $e_i=x+x_i$ of squared norm two are pairwise orthogonal and sum to $2x$, by equality in the projection bound. For any contact $z$, form its profile at $x$ from
$$
 t=z\cdot x,\qquad v_i=z\cdot x_i,\qquad d_i=t+v_i .
$$
We record the sorted tuple, with $\sum v_i=-6t$ and $\sum d_i^2\le8$. There are 75 profiles in the program. Normalize the means by the number of directed contacts, so the profile at $t=4$ has mass one. Impose nonnegativity in the first 32 angular degrees on the $t$ distribution.

## Two incident caps

Pick $y$ among the $x_i$ and form its corresponding frame. Remove the common root $x+y$ and negate the remaining seven roots at $y$. For the two resulting lists use the possible matrices of their cross products in the previous experiment. They are integral under the chosen angle restrictions, by the projection estimate there. Each profile at $x$ contributes a known number of pairs with this $y$ when counted by the value $z\cdot y$. The marginal on reversing $x,y$ must agree.

We test whether one can assign both profile lists to their seven axes with a common probe $z$. If $B$ is a cross matrix, put $R=\left(\begin{smallmatrix}I&B/2\\B^\top/2&I\end{smallmatrix}\right)$. The vector $h$ of signed products with the fourteen axes must be in its range and satisfy
$$
            h^\top R^+ h\le 8-(z\cdot(x+y))^2.
$$
This takes account of the common root. The program uses a large penalty for a null direction and numerical eigenvalue tests. It permits different matrices for different probes.

## Crossing the contact

Use the frame at the contact $-x$ from the center $x$. With its signs reversed call the axes $f_i$, so $\sum f_i=2x$ and $2x-f_i$ are centers. It is enough for the numerical test to consider a single possibility. Take $f_i=e_i$ except at the first two axes and put
$$
    f_1,f_2=(e_1+e_2)/2\pm w
$$
for a unit vector $w$ orthogonal to the first frame. This assumption on the frame pair applies across all contacts in the test. Write $q_i=f_i\cdot z$. Then $q_1+q_2=d_1+d_2$ and $q_i=d_i$ on the other axes. Test the squared distances $18-4t+2q_i$. When $t=2$, $z$ is also a contact from $x$, so its reverse profile uses products $-1-q_i$ with the long neighbors at that end. Impose the corresponding symmetry of the two-profile distribution. For each distinct ordered list of products the remaining positions are on a sphere with known squared radius in dimension eight or seven. Use the elementary simplex, orthoplex or volume bound for its capacity. These tests do not require the probes in different profiles to fit together simultaneously.

## Replay

Run here with Python, SciPy and NumPy. Set a single BLAS thread for efficiency. The frame search uses the preceding draft's script.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../../defect/interpolate/full/even/quad/reverse/experiments/eight
python -B probe.py
~~~

An exploratory test of the harmonic moments on the span of the eight roots gave an inaccurate numerical value around 4553.59 rather than a substantial change. The larger variant adding the angle $-1.5$ failed to solve. We have no rigorous improvement from that calculation.
