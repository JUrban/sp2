# Can contact paths price a density excess?

December 30, 08:15 UTC. Take a periodic packing with $m$ orbits in real
dimension $n$. Choose symmetric periodic nonnegative jump rates $w$
with finite range and connected infinite graph. Normalize the mean
total squared jump length per unit time to four. The continuous-time
return probability averaged uniformly over sites in one period has
the asymptotic
$$
     R(t)\sim\frac{V/m}{(2\pi t)^{n/2}\sqrt{\det A}}
$$
for physical period volume $V$ and effective covariance $A$.
Each $z^t A z$ is the minimum over periodic scalar corrections of the
average weighted square of the corrected increment of $z\cdot x$.
Thus $\operatorname{tr} A\le4$. When lengths carry balancing forces
there is no correction. The [selection theorem](../forces.pdf)
gives $A$ tending to $4I/n$ by using edges through distance four,
placing arbitrarily little of the weight away from actual contacts.

This gives a return probability criterion for optimal packing.
In dimension sixteen the limit of $(\pi t/2)^8 R(t)$ should always
be at least 16. The sharp assertion remains open. Beware that for a
single packing the criterion is just another form of the determinant
of the effective conductance. It needs a new inequality on paths.

For spatial frequency $\xi$, let $H(t,\xi)$ be the mean characteristic
function of the displacement using a uniform initial site per period.
The self-adjoint spectral theorem gives $H(t,\xi)\ge e^{-tF(\xi)}$
where $F$ is the mean jump expression using $1-\cos(2\pi \xi\cdot v)$.
If $f$ is a linear programming function with $f(0)=1$, then
$$
           R(t)\ge\int\widehat f(\xi)e^{-tF(\xi)}\,d\xi .
$$
With long-range jumps of arbitrarily small weight, a generic graph
has no common spatial periods of the phases except zero. The origin
contribution recovers just the two-point LP. Extra periods, or
control of the gap in Jensen, are essential.

Next test whether the small-time displacement data can ever make this
construction useful. Each $H(t,\xi)$ has complete monotonicity in $t$.
In particular its initial spectral moments are constrained by support
and positivity of the finite-step transition measures. Ask what these
conditions say for proposed pair and triangle witnesses.
