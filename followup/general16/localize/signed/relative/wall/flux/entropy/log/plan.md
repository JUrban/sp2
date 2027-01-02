# Can the last transverse moment be removed?

January 2 at 12:34 UTC. A logarithmic entropy would suffice in the [higher codimension argument](../section/section.pdf). With $r$ the transverse radius, floored at one, aim at a bound on
$$
   \sum_y\frac{1}{r(y)\log(1/|u_y|)}
$$
by a constant times the number of broken bonds, in the notation of [the fractional power result](../entropy.pdf). A smoothed version linear at zero is needed for cutting off the field at infinity. A uniform estimate at this critical scale would handle displacements at tolerance $T^{-100}$ along some radii going to infinity, by divergence of the integral of $1/(r\log r)$. Check also the cost of the large patches where labels cannot be assigned.

## A potential and a concrete cone inequality

Write $s$ for a local scale of displacement, $L=\log(1/s)$. In the proof of the fractional entropy lemma, try potentials having derivative
$$
        \operatorname{sign}(t) H(\xi)/L,\qquad
           \xi=\log(1/|t|)/L,\quad t=v\cdot U .
$$
Here $v$ is a contact vector, $U$ is the smoothed motion. For $\xi<a$ take $\xi H(\xi)=1$ and between $a$ and $b$ let $\xi H$ decrease to zero, with $1<a<b<2$. The upper endpoint below two keeps quadratic errors from the true strains affordable. The derivative in $t$ is $-H'/(|t| L^2)$. The cross derivative in $s$ is $(\xi H)'/(s L^2)$ up to sign. It only occurs where the contact is almost perpendicular to $U$. Its coefficient can approach one by sending $a,b$ to $1,2$. On summing the Hessians, can the other contact coefficients pay this error?

For instance, take $s=|U|$ and seek for every unit $e$ and every symmetric $A$ nonnegative on the contact tensors the strict bound
$$
 2\sum_{v\cdot e=0}|v^t A e|
       <\sum_{v\cdot e\ne0}\frac{v^t A v}{|v\cdot e|}.
$$
Assume also $Av\cdot v=0$ on the contributing zero set and $A$ nonzero. The other zero directions should have large positive direct coefficients available. A seven-design gives promising moment estimates. With $A$ of trace one and $\lambda=e^tAe$, the right side per direction is at least $\frac14\sqrt{4.5/(1+2\lambda)}$ by Jensen. The left side divided by the contact count is at most $0.628|Ae-\lambda e|$ using the degree-four and degree-six Christoffel estimates for the fraction of projections zero and their transverse variance. Need a stronger bound on the transverse component in the dual cone.

## Other possible ways to pay

* In a triangle of directions $v,w,z$ with $v=w-z$, regulate small $v\cdot U$ using the size of $(w+z)\cdot U/2$. This gives the mixed tensor $ww^t-zz^t$ exactly. At most one member of a triangle can be tiny relative to the other two. Thus the loss can be assigned to one other edge at price close to one. A remaining issue is the case in which all three projections are tiny relative to the total displacement.
* Each vacancy in an even unimodular extension gives the full $D_{16}$ root system of contact directions among its 32 occupied neighbors. All the calibrated strains can be tested after smoothing at a sufficiently large fixed scale. Two smoothed fields using different types should agree in gradient up to an arbitrarily small multiple of the average strain, by first cancelling local infinitesimal rotations in their difference.
* The soft inequality of the preceding paper should admit the gluing with no moment hypothesis already, since it charges jumps continuously. The question here is actual unit balls.
