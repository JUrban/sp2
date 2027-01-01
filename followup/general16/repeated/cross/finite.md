# A finite-order cross count

There is a related estimate that allows arbitrary finite order on two translates of the same even lattice. Write $L$ for a full even lattice of Gram determinant $\Delta$ in dimension sixteen. Let $r$ be the radical dimension of $L/2L$ with its ordinary product modulo two. Then $2^r\mid\Delta$ by reduction of the Gram matrix modulo two. Let $X=w+A$, $Y=B$ with $A,B\subseteq L$. Assume that $\sin(\pi Q(x-y))$ has one weak sign throughout $X\times Y$, with $Q=|\cdot|^2/2$.

Let $k$ be the order of $w$ modulo $L^*$ and suppose it is finite. Count only pairs with $Q(x-y)$ nonintegral. On any two growing balls of volumes $V_1,V_2$, one for each side, we have
$$
 \limsup\frac{256^2}{V_1 V_2}
    \#\{(x,y):Q(x-y)\notin\mathbb Z\}
 \ \le\ \frac{2^r}{\Delta}
     \begin{cases}
         1 & k\text{ odd},\\
         1/2 & k\text{ even}.
     \end{cases}
$$
Neither separation nor a sign within a set is required. At infinite order [Theorem 3 of the offset paper](offset.pdf) gives a bound of $1/16$ even for all pairs. Here $L$ is integral, so rationality in $L$ is equivalent to finite order modulo $L^*$.

## Proof

Split $A$ by $t=w\cdot u\bmod1$ for $u\in A$. Write $A_t$ for the part and $B_t$ for the set of $v\in B$ satisfying $w\cdot v\not\equiv t+Q(w)\bmod1$. Every pair from $A_t,B_t$ counts and these disjoint rectangles exhaust the required pairs.

Take a rectangle with both sets nonempty. Let $d$ be the affine binary dimension on $B_t$ modulo $2L$. For $u,u'\in A_t$ the values $Q(w+u-v)$ and $Q(w+u'-v)$ have a common nonzero residue modulo one for fixed $v\in B_t$. The sign gives the same lift modulo two. Thus
$$
  (u-u')\cdot(v-v')\equiv0\bmod2\qquad (v,v'\in B_t)
$$
by subtraction. Hence the parities occupied by $A_t$ lie in an affine space of size at most $2^{16+r-d}$.

At odd order, for each parity the fraction of $L$ in that parity with given phase $t$ is $1/(2^{16}k)$. The limiting upper fractions of $L$ occupied by $A_t$ and $B_t$ are therefore at most $2^{r-d}/k$ and $2^{d-16}$ respectively.

At even order the condition $w\cdot u=t\bmod1$ at fixed parity has twice that fraction or none. But in the first case there are two equally frequent lifts of $w\cdot u$ modulo two. Indeed the image of $2L$ under the product with $w$ modulo two is the cyclic group of order $k$, containing one. Testing against any fixed $v\in B_t$ forces at most one lift because $Q(u)\bmod2$ and $u\cdot v\bmod2$ are fixed on the parity. The same bound on $A_t$ holds. On $B_t$, at each parity and each allowed phase modulo one, test one $u\in A_t$ to force at most one lift as well. The bound on $B_t$ gains a factor of two.

Multiply the fraction bounds and sum over the $k$ phases. Counting on the two balls introduces the normalization $256^2/(\operatorname{covol}L)^2=2^{16}/\Delta$. All congruence classes have their ordinary limiting fractions uniformly over ball centers. This proves the estimate.
