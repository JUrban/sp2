# Can we free two coordinates at unit grid spacing?

December 30, 02:09 UTC. After [one free coordinate](../stride/README.md) consider the exact horizontal grid with two free coordinates. For every unit 14-cube keep all its columns. We need an upper center density of 512 in
$$
     \{0,1\}^{14}\times \mathbb R^2,\qquad
           d_H(u,v)+|x-y|^2\ge 4 .
$$
Here density means number per *planar* area. This is equivalent to the target of $1/32$ on $\mathbb Z^{14}\times\mathbb R^2$, by averaging all adjacent cubes in one direction and repeating labels modulo two in the other. Two such arrays with arbitrary frames would give the sharp 16D density. Projection of the extended Hamming code lifts shows sharpness is possible. Positions can be arbitrary in every plane independently.

## Geometry

For every edge of the binary 14-cube take the union of the open neighborhoods of its two ends. There are 28 labels. Minimum planar distance one between the parts and $\sqrt2$ within each gives planar density at most one by the reference triangle argument. A mean of only $7/8$ would suffice. A tempting improvement is to give each endpoint weight three in its own edge since it has projected distances at least $\sqrt2$ to all other sites. This would give effective weight 32 in each edge. It fails on just two labels. Put alternating labels at the points of a rhombic lattice with basis squared lengths three and product one. Then same colors have distances at least two and different colors at least $\sqrt3$. The weighted density $3/\sqrt8$ is too large. Could transfer the losses across edges that share a label. A short pair of adjacent labels in one edge shows up in many other edges as well.

## A sharper-than-expected Fourier experiment

Use four radial functions $f_0,f_1,f_2,f_3$ for label distances $k=0,1,2,3$ and zero otherwise. Require $f_k(x)\le0$ at $|x|^2+k\ge4$. For each label character of weight $l$, require
$$
    G_l=\sum_{k=0}^3 K_k(l)\widehat f_k\ge0,
$$
where $K_k(l)$ sums the signs of that character on the $k$th shell. Then we get density at most $2^{14} f_0(0)/G_0(0)$ by positivity. A sharp solution needs ratio $1/32$. The reference on the continuous plane has period two. Thus the relevant radii in position space have integer squared lengths and the relevant squared frequencies are quarter-integers. Include these exactly in any experimental mesh. Omitting them gives spurious ratios below one.

With Gaussian times Laguerre polynomials of degree 23 and common scale $1/2$, the finite sampling relaxation at radial step 0.005 gives normalized ratio 0.99999997. A sweep from 1 to 12 free coordinates with a coarser step suggests a gap from dimension 3 up with the four functions. Allowing all 14 label functions at dimension 3 at low degree also gets close. These are exploratory numbers. They do not prove anything about the continuum. An attempted direct reduction to the $E_8$ linear program by a doubly nonnegative Krawtchouk matrix did not produce the necessary factor of two.

On the exact two-plane model, necessary zeros for a sharp solution include $f_0$ at positive squared sums of two even squares, $f_2$ at sums of two odd squares and $f_3$ at sums of an even and an odd square. There is no condition on $f_1$ from the reference. On the frequency side after multiplying squared frequencies by four, $G_0$ has the first list, $G_8$ the same list including zero, $G_6,G_{14}$ the second list and $G_7$ the third. This follows by the binary dual weights $0,8,16$ and parity of the two integer frequencies. The zeros are double except at thresholds or zero. The apparent closeness makes an exact construction worth attempting. Study contour representations and alternate finite verifications exploiting the local structure of near equality.
