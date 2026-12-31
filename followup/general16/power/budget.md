# Using the slack of a fixed weighted kissing test

[Three angular witnesses](../mean280/taper/total/README.md) · [Earlier coupling](../mean280/taper/cost/coupling.md)

Consider one of the tapers of the linked proof. Write $w_i$ for the positive weights at one centre, $M=\sum_i w_i$, $a_i=1-w_i$, $A=\sum_i w_i a_i$, $m=N-1$, $\Delta=N-M$. On a pair with angular product $t=t_{ij}$ put $\delta_{ij}=(w_i+w_j)/2$ and $d(t)=1-\beta(t)$, so $\delta_{ij}\le d(t)\le1$.

## Lemma

Suppose Proposition 4 of the linked paper holds with a nonnegative function $\psi(t)$ **added** inside its cyclic sum. Put $D(t)=W(1;t,t)$, $b=B(1)$ and $U=dD+mK$. Then $M<N$, and for $M\ge4$ we have

$$
\begin{aligned}
 &(M-2)m\sum_{i\ne j} w_i w_j\psi(t)
 +(N-2)\sum_{i\ne j} w_i w_j (d(t)-\delta_{ij})D(t)
 + b m (M-4) A \\
 &\qquad\le
 \Delta\left[\sum_{i\ne j} w_i w_j U(t) +(M-2)b M\right].
\end{aligned}
$$

The additional $\psi$ means the angular test is harder. An already verified slack can be retained this way. The other nonnegative terms on the left require **no additional angular test**. For example, the middle term charges every pair below angular product one half with one intermediate radial weight, provided $D(t)>0$.

### Proof

Dropping $\psi$ gives the ordinary test, hence $M<N$. Use the actual $M$ in summing over triples. As in Proposition 4 sum over distinct ordered triples with product weights, keep one cyclic summand and multiply by $m$. For a fixed ordered edge the third weight sums to $M-2\delta_{ij}\ge M-2$. This gives the $\psi$ term. The price has sum at least $-m\Delta\sum_{i\ne j}w_i w_j K(t)$ by the admissibility of $K,J$ and $K\ge0$. For the projected kernel the missing diagonals cost at most $(N-2)\sum_{i\ne j}w_i w_j\delta_{ij} D(t)$. Use
$$
 (M-2\delta_{ij})d(t)-(N-2)\delta_{ij}
 \ge (N-2)(d(t)-\delta_{ij})-\Delta d(t).
$$

For the central kernel, take Gram vectors $y_i$ of squared norm $b$ and set $Y=\sum w_i y_i,\ Z=\sum w_i a_i y_i$. Including the diagonal for the moment,
$$
 \sum_{i,j}w_i w_j(M-2\delta_{ij}) B(t_{ij})
 =(M-2)|Y|^2+2Y\cdot Z\ge-b A^2/(M-2).
$$
The diagonal divided formally by $b$ has coefficient at most
$$
 (M-2)(M-A)+2(A-A^2/M)=(M-2)M-(M-4)A-2A^2/M.
$$
Since $2/M\ge1/(M-2)$ the combined contribution of $mB$ on distinct pairs is at least $mb[(M-4)A-(M-2)M]$. Its compensating constant $b$ contributes at least $b(M-2)M(M-1)$ there. Adding all estimates gives the result.

## Converting to a linear test on triples in the packing

Take a positive definite zonal kernel $P$ with $U(t)\le C-P(t)$ on the allowed interval, with $C\ge0$. Its diagonal gives $\sum_{i\ne j}w_iw_j U(t_{ij})\le C M^2+P(1)M$. For $M\ge M_0\ge4$ it follows that
$$
 m\sum_{i\ne j} w_iw_j\psi(t_{ij})
 \le M(N-M)\left[b+C+\frac{2C+P(1)}{M_0-2}\right].
$$
The bound can be extended to $M<M_0$ when $m M_0\sup\psi$ is at most $(N-M_0)$ times the bracket. One can now use a tangent to $M(N-M)$ at any chosen point. The tangent at $N$ gives $N(N-M)$, hence a single upper bound on the weighted count plus an angular charge. This translation preserves the three-angle test and involves no unknown density or neighbourhood data.

The numerical question is how much $\psi$ one can afford in the angular gap near product .41 while keeping $N$ small. The numerical fit for the current density bound has many triangles with two contact legs and that product. For an optimality argument one would need a reason the inequality continues to have force as the density approaches Barnes–Wall.
