# Counting possible next rows in one relative frame

Take the [transition rule](README.md) with $A=\mathbb Z^7$ and the half-grid measured in this frame. Fix the two parity phases of the first row and fix a half-integral orthogonal matrix $W$ for the next row. Put $C=\operatorname{im}(2W\bmod2)$ and let $r$ be its binary rank. The following counts are for distinct second rows in these fixed coordinates. If the prescribed ambient grid is in another frame, one must also require containment of the second row in that grid.

| $r$ | Disjoint allowed fractional cosets | Allowed cube classes $B$ | Next rows including parities |
|---:|---:|---:|---:|
| 0 | 35 | 36 | 141 |
| 1 | 9 | 20 | 74 |
| 2 | 2 | 12 | 36 |
| 3 | 0 | 8 | 8 |

## Counting the words

Each generator of $C$ has weight zero or four, and any pair has even intersection by orthogonality. Therefore every weight is divisible by four. Since the length is seven, every nonzero word has weight four. The code is self-orthogonal, so $r\le3$.

The intersecting case always gives the single coset $C$. For a disjoint transition every word of the affine coset $a+C$ must have weight four. To count these, represent the seven coordinates on $C$ by linear functions $f_i$ of a parameter $v\in\mathbb F_2^r$. For $v\ne0$ the sum $\sum_i (-1)^{f_i(v)}$ is $-1$ and at zero it is seven. Multiplying by $(-1)^{g(v)}$ and summing over $v$ gives the multiplicity of each nonzero function $g$ as $2^{3-r}$. The zero function has multiplicity $2^{3-r}-1$.

For a disjoint allowed coset the signed sum
$$
 \sum_i (-1)^{a_i+f_i(v)}=-1
$$
must hold for every $v$. The same character comparison gives an equal split of zeros and ones of $a$ within every group of identical nonzero functions. Among the zero functions the number of ones exceeds the number of zeros by one. These conditions also suffice by summation.

* At rank zero there are $\binom74=35$ choices of $a$.
* At rank one choose two of the four positions in the nonzero group and two of the other three, giving $18$ choices.
* At rank two choose one from each of three pairs and take the remaining singleton, giving $8$ choices.
* At rank three the nonzero groups are singletons and an equal split is impossible.

Divide these counts by $2^r$ to obtain the first numerical column $N_r$.

## From words to actual rows

The possible translations $t$ of $B=t+W\mathbb Z^7$ form the group $\tfrac12\mathbb Z^7/W\mathbb Z^7$ of order $128$. The map to $\mathbb F_2^7/C$ sending $t$ to its doubled fractional word modulo $C$ is surjective, with kernel of order $2^r$. Thus there are $2^r(1+N_r)$ cube classes. The intersecting classes force both parity phases, while the disjoint ones permit all four pairs, giving $2^r(1+4N_r)$ next rows. In particular every half-integral orthogonal relative frame can occur, for instance by taking $t=0$ and using the forced parity phases. Alternating these two rows produces a periodic example.
