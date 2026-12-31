# One test at large orders on the checkerboard

Here is a version that allows unbounded orders. Let $L=D_{16}^+$, and let $X\subseteq L$ have separation at least two. Let $y$ be any point such that $\sin(\pi|x-y|^2/2)$ has one weak sign on $X$. Write $k$ for the order of $y$ modulo $D_{16}^*$ and $K$ for its order modulo $L$. Either can be infinite.

**Claim.** If $k\ge18$, or $K$ is a power of two at least four, the upper uniform mass of $X$ in units of $256$ times number density is at most $40/3$. For $K=4,8$ use the [earlier single test](../anchor/phase/onepoint.pdf), which is stronger.

**Proof.** Write $L_j=D_{16}+j\mathbf1/2$ for the two layers. Along the balls and subsequence used for the upper density, write $h_j$ for sixteen times the occupied fraction of this layer. Sites in a fixed layer have thirty-two coordinate steps to the opposite parity checkerboard. Each destination receives at most two steps, and two have to be opposites. Let $u_j$ be $1/32$ times the sum over the thirty-two directions of sixteen times the layer fraction giving unpaired steps, taking further subsequences as needed. Counting used destinations yields
$$
          h_j+u_j\le1,\qquad F=8(h_0+h_1).
$$
All shifts are bounded, so the boundary errors disappear. If $F>40/3$ then $h=\min h_j>2/3$. We show $u_0+u_1\ge h/2$ to get a contradiction.

For a coordinate on layer $j$ put $b=2\operatorname{dist}(x_i-y_i,\mathbb Z)\in[0,1]$, independent of $x$ on that layer. On the other layer it is $1-b$. In steps by twice the coordinate unit vector the phase in turns changes by $\pm b/2$. For $0<b<1$ each run has at most $1+\lfloor1/b\rfloor$ points, since the phase stays in a closed semicircle. Its last point gives an unpaired step. This works in each orientation. Hence this axis contributes at least $h_j/(16(1+\lfloor1/b\rfloor))$ to $u_j$. The two layers together contribute at least $h/(2\cdot16)$, using $1/3+1/3$ for $b=1/2$.

Let $n$ count the axes with $b=0$ on one layer and $1$ on the other. We are done if $n=0$. On a layer with $b=1$ all occupied sites on that layer except endpoints of the semicircle give unpaired steps on this axis. At infinite order these endpoints have zero density by the nontrivial character of infinite order on $D_{16}$, or by taking arbitrarily many disjoint translates of the kernel. For even finite $k$, the vector $ky$ has integer coordinates since $n>0$ and $ky\in D_{16}^*$. For odd finite $k$ arrange the same by a simultaneous translation of $X,y$ by the all-half vector when $ky$ has half-integral coordinates, interchanging the two layers. In particular, if $K=2k$ and $k$ is even, $ky$ has odd coordinate sum and $|ky|^2$ is odd. Endpoints would require $k^2 |x-y|^2$ even, impossible since $kx$ is integral with even sum. This proves the assertion at the remaining small value $k=8$, $K=16$. Without endpoints each such axis contributes at least $h/16$ in total.

It remains to consider finite $k\ge16$. On either layer the endpoint condition is one value of $|x-y|^2\bmod2$, so the fraction of all points of that layer passing it is at most $1/k$. If there are $s>0$ axes with $b=1$ on that layer, all their positive steps from such occupied endpoints reach the same value of $|z-y|^2\bmod2$ on the destination checkerboard. This has fraction at most $1/k$ since $y$ has order $k$ on $D_{16}$. The positive steps are injective even across axes, giving an upper bound $16/(sk)$ for the contribution of the endpoints to $h_j$.

For a nonexceptional axis we now gain an additional $ch/16$ over the joint bound $h/32$, where $c=2/(k+2)$. In fact the smaller of $b,1-b$ is at least $2/k$ if $k$ is even, and at least $1/k$ if $k$ is odd. The latter case needs separate treatment below. For even $k$, the gain follows by the run length, including $b=1/2$ since $c\le1/6$. Hence for even $k$
$$
 u_0+u_1-h/2\ \ge\
 (1-n/16)ch+nh/32-\min(nh/16,2/k).
$$
The minimum in real $n$ occurs at $n=32/(kh)$ and is $(h-2/k)c-1/k$, nonnegative for $k\ge18$. At $k=16$, for $n\le2$ subtract $nh/16$ and for $n\ge4$ subtract $2/k$, both giving positive remainders. For $n=3$ we need the sharper endpoint count below.
At $n=3$ there are at least two axes with the same extreme value of $b$. On *both* layers these two axes have equal $b$, and even for $b=0$ the two positive steps at an endpoint use one fixed value of $|z-y|^2\bmod2$. Thus the endpoint loss over the three axes is at most $3/(2k)$, which suffices in place of $2/k$.

For odd $k$ use $c=1/(k+1)$ instead. The axes with extreme values all have $b=0$ on $L_0$ and $b=1$ on $L_1$, since $ky$ is integral. Thus the loss term changes to $\min(nh/16,1/k)$. The minimum over real $n$ is now $(h-1/k)c-1/(2k)$, positive for odd $k\ge19$.

This proves $u_0+u_1\ge h/2$ in all cases. Consequently $2\ge h_0+h_1+h/2>5/3+1/3$, as required.
