# Can we count contacts with three free coordinates?

For arbitrary occupancy on $\mathbb Z^{13}\times\mathbb R^3$, expect at most 2272 contacts at any site. The ideal array has 32 axis neighbors and all 16 signings of the 140 blocks. The density problem remains open even there. The exact Fourier test is [within $2.28$ parts per million](../hybrid/README.md).

## Pass to a mixed problem with weights

Average the root over the $2^{13}$ incident horizontal unit cubes. The horizontal axis contacts contribute at most 26 separately. Each other neighbor, changing $k$ of the 13 labels, is recorded with probability $2^{-k}$. Call their numbers inside one cube $A,C,B,T,H$ in order $k=0,1,2,3,4$. A sufficient bound would be
$$
                 A+2C+4B+8T+16H\le2246.
$$
The ideal values are $6,8,72,132,55$. This test applies with no global grid except on the one star.

At any triple of indices there is at most one four-set contact containing them or at most two triple contacts at antipodes. At a pair the directions of the triple and pair contacts form a set with pairwise nonpositive inner products in three dimensions. Thus
$$
  E=286-4H-T/2\ge0,\quad D=468-3T-B\ge0.
$$
Elimination gives the target $A+2C+2B-2D-4E\le166$. Write $b_{ij},c_i,t_{ij},h_{ij}$ for the incident counts and
$$
 d_{ij}=6-b_{ij}-t_{ij},\quad
 e_{ij}=22-4h_{ij}-t_{ij},\quad
 \gamma_{ij}=3d_{ij}+e_{ij}.
$$
Summing $\gamma$ over unordered pairs gives $3D+6E$. Also $\gamma_{ij}=b_{ij}+16-4h_{ij}+4d_{ij}$. At a saturated pair ($d_{ij}=0$) the six directions form an octahedron. If $c_i>0$ its directions are cube vertices in this frame, since inner products with the six directions are at most $1/\sqrt3$ and even at most $1/\sqrt6$ at pair directions. Every pair direction then has an unpaired triple opposite, so $\gamma_{ij}\ge b_{ij}$. This also holds for $d>0$ by the congruence and $h_{ij}\le5$.

For $b_i=\sum_j b_{ij}$ and $\gamma_i=\sum_j\gamma_{ij}$ try
$$
 v_i=b_i+2c_i-\gamma_i/3.
$$
Need $A+\sum v_i\le166$. The three-dimensional kissing number gives $b_i+c_i\le12$ and $A\le12$, hence $v_i\le8+4c_i/3$ for positive $c_i$. A zero $c_i$ gives at most $12$, with loss at least $4/3$ unless there are three squares of pair directions through $i$ and no deficits. Three such squares give a cuboctahedron since two orthonormal pairs in dimension three with all cross products at most $1/2$ absolutely have equality and perpendicular normals. Then $A\le6$. Try finite counting of the possible singleton counts and the necessary deficits. Each pair of positive singleton counts with sum above eight costs at least one unit of $D$. Also all $A$ and $C$ directions admit disjoint spherical caps.
