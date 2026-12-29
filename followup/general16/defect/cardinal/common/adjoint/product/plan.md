# Can we prove the second matrix inequality?

December 29, 19:44 UTC. The [first proof](../adjoint.pdf) only needs another matrix test to cover the second even unimodular lattice. For $E_8\oplus E_8$ use 4 instead of 6 in the trace-free root correction. Write $\phi,\psi$ for the root and squared-length-four trigonometric sums on just $E_8$. Put
$$
 k=16+\phi,\qquad h=112+14\phi+\psi .
$$
Then on two copies we have $32K=k+k'$, $F=h+h'+kk'$. The off-diagonal Hessian is $\nabla k\,(\nabla k')^T$. Guessing $h\ge0$ was too optimistic. It reaches $-2$ at some points with $k=4$ in numerical tests. Try $h\ge L(k)=\max(-8k,52k-7680)$ instead.

In one factor put $\ell=\nabla k, j=\nabla h, U=\nabla^2 k, V=\nabla^2 h$. Test $0\le k\le256$, $h\ge L(k)$ and the following three matrix inequalities for $p=0,128,256$.
$$
\begin{pmatrix}
768 k&0& j^T\\
0& p k & p\ell^T\\
j&p\ell& V+(p-4)U+
 (14.5(k+p)+16+(h+pk+L(p))/8)I
\end{pmatrix}\succeq 0 .
$$
By interpolation they hold for any $p=k'$ in $[0,256]$. Take Schur complements in the middle entry in both inequalities. The removed terms combine with the cross Hessian to give the square on $(\sqrt{k'/k}\ell,\sqrt{k/k'}\ell')$. To recover the extra terms in the coupling to the first coordinate use at most $kk'\le128(k+k')$ in the top entry. Since $768+128<30000/32$ this would suffice.

For a finite check first translate by $2\pi E_8$ to minimize norm. Rotate a maximally projected vector of squared norm four to twice the first axis. Write $a$ for that coordinate of the frequency and $u_2,\ldots,u_8$ for decreasing absolute values of the rest. Root steps give $a+u_2\le2\pi$, four-coordinate vectors give $a\ge u_2+u_3+u_4$ and half vectors with one large entry give $a\ge u_2+\cdots+u_7-u_8$. Hence after folding the angles as before at most four have $\tan(t_i/4)>1/3$. Among those four all except possibly the first have $\tan(t_i/4)\le1/2$. This avoids the other zero characters in the coefficient test.

In the all-small box use a Gram correction near the corners. The candidate then needs only three symmetric coefficient transfers from pairs of ones to 0 and 2. Try the other boxes with no corrections. The final choice of the boxes may need a finer split.
