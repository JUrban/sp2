# Spectral measures of the long chords

On a contact sphere with even squared chords and seven as the only odd possibility, assume every point has eight neighbors at product $-3$. This is an exploratory test. Compare the [earlier transition experiment](../README.md).

Let $Y_t$ be the adjacency matrices at each product $t$, including $Y_4=I$. Put $A=Y_{-3}$ and take one connected component of order $n$. On an edge of $A$ the two contact vectors sum to a vector of squared norm two. At each site the eight sums are orthogonal and add to twice the site vector. Consequently $A$ acts as $-6$ on all the coordinate columns. For an eigenvalue $a$ let $\Pi_a$ be the corresponding spectral projection. The matrices
$$
     X(a)_{tu}=n^{-2}\operatorname{tr}(Y_t\Pi_a Y_u)
$$
are positive semidefinite. They annihilate the all-ones vector unless $a=8$, and the product vector unless $a=-6$. Row $-3$ is $a$ times row $4$. Testing the fourth-product row (the one indexed by $t=4$) on the normalized zonal polynomials also gives nonnegative values. The first three power moments of these matrices are known from the local transition profiles, since
$$
    \sum_a a^j X(a)_{tu}=n^{-2}\operatorname{tr}(Y_t A^j Y_u).
$$
For $j=2$ these are joint second moments of the eight neighbor counts. Finally a uniformly chosen nonbacktracking walk gives a nonnegative test. Starting with $Q_0(a)=1,Q_1(a)=a/8$ use $7Q_{k+1}=aQ_k-Q_{k-1}$. These give entrywise nonnegative matrices $Q_k(A)$. The angle distributions after $k$ steps and one additional unrestricted step must admit a mixture of the same profiles.

Numerical trial with Python, SciPy, NumPy, CVXPY and Clarabel, using one BLAS thread.

~~~sh
python3 angles.py 3 12
for n in 4321 4553; do
  FLOW=1 FIX=$n python3 matrix.py 3 12
done
~~~

[Scalar screen](angles.py) · [Matrix search](matrix.py) · [4321](ft4321.log) · [4553](ft4553.log)

The eigenvalue search used a grid of thirds and an approximate feasibility solver. Both runs carry accuracy warnings. No clear reduction near the previous scalar maximum of 4553.684 was visible. A discrete grid would also be insufficient for an upper bound. These tests are being set aside.
