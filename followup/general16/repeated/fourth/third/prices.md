# Working reduction to the small comparison

December 31, 22:23 UTC. The [coupled test](../../anchor/phase/coupled/README.md) caps $A$ below 12.48 for the [flag](plan.md) once any odd quarter occurs. Indeed $8P\subset L$ and some point lies outside $L/2$. Try to contradict total mass at least 15.99.

1. For each of the top, middle and inner coarse labels write $k_i$ for the rank of the differences to conflicting labels. There are integral exponents $w_i$ with mass at most $2^{-w_i}$ and $w_i+w_j\ge k_i+k_j$ on conflicts. Use the maximum exponent from the [first-lift pairing](../plan.md) at the top, the codimension argument in the [half case](../../half/pairs/pairs.pdf) in the middle, and $w_i=k_i$ inside. Order by increasing $(k_i+w_i)/2$. The group and reverse estimates in the half case use only this edge inequality and integral powers. The heaviest class argument there also transfers directly.
2. On the outside take independent top representatives for groups compatible with a heaviest class, extended to a list of length $n$ by more witnesses if needed. Let $s,e,p$ be as in [the endpoint count](endpoint.md), and $l=\max(0,m-p+n-s)$. On avoiding $j$ independent inner price tests (when possible) the available mass is at most
$$
 U(2/3)^j,\quad U=256(3/4)^{m+h+l}(5/6)^{(m-h)_+}
    (2/3)^{\min(n,m)-l}(5/8)^{(n-m)_+}.
$$
Indeed $c\le g-(m-h)_+$ and $p\ge\max(m,n-e)$. These give the two monotone comparisons in the code.
3. At each level the crude debit is half the rank plus $3/4$, using $h$ on the inside. With $A\le\min(12.48,U)$ this leaves $n,m\le6$, $n+m\le8$, and $n+m\le7$ when a rank is six.
4. Write $o=0$ if all $n$ top groups compatible with a heaviest class occur and have prices at most one, otherwise $o=1$. With $j$ prices $1/2$ and $Y_*=15.99-n/2-3/4$, the exterior debit is at most
$$
 j/2+(n-j)/4-o/8+2^{n-j}/(4(Y_*-j/2))
 \le n/2+1/32-o/4.
$$
If $o=0$ some site of $X$ avoids all top representatives by total price. If $o=1$ the linear restrictions below may be affine.
5. The $n-s$ combinations with $2t\in B$ in the top tests factor through $2y\bmod2B$ and have independent linear parts on $C$. Middle representatives with no top conflict lie in an affine space of dimension at most $p-n+s$ in $C$, linear when $o=0$ since then an avoiding site lies in $X$. Choose by lowest rounded price, breaking ties in favor of no top conflict. In the middle groups compatible with a heaviest class, these $2y$ directions are independent, so at least $t=(l-o)_+$ debits among $m$ slots can be halved. Indeed a top conflict gives a further factor $1/2$ in the cap by shifts $4v$ for $v\in L_0$. With $i$ prices of $1/2$ and $X_*=15.99-(n+m)/2-1/32-3/4$, the middle debit is at most
$$
 i/2+(m-i)/4-\min(t,m-i)/8-(t-m+i)_+/4+2^{m-i}/(4(X_*-i/2))
 \le m/2+1/32-t/4.
$$
Together the two debits are at most $(n+m)/2+1/16-l/4$.
6. If $h=0$ there is no inner loss. Otherwise use $h+1$ inner prices $x_i$ sorted, padded and capped by 16. The debit is at most $\sum1/(4x_i)+1/(8x_1)$, dropping the last term when $h=1$. Indeed then all rejections live in a single nonzero coset modulo $L$, so every assigned group has at most $2^{k_i-1}$ members. Bound $A$ by the 12.48 cap and by the sum of the first $j$ prices plus the avoidance bound in step 2 for $0\le j\le h$, with zero residual for $j=h+1$.
7. [Exact comparison](bounds.py) run by Python 3.10+ with assertions. For every choice of ranks and prices, $A$ plus all debits is at most $799/50=15.98$. This gives the desired contradiction, subject to auditing the above reductions.
