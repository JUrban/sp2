# Contact stars on the full reciprocal grid

29 December, 08:10 UTC.

Try weighting the 4320 contacts using the [short-edge approach](../../defect/color/cross/README.md), but imposing signs just at integer squared distances. There is a direct proof of the required bound on contacts alone.

Put a site at the origin and use the Barnes–Wall lattice $L$ (minimum two) inside $G=L^*$. A contact $x$ outside $L$ has nonzero even label $s\in G/L$. The 32 roots of $s$ form an orthogonal frame of squared lengths two together with their negatives. For any one of these roots $v$, $x\cdot v$ is an integer because the labels agree and have even norm. Also $x\pm v$ are nonzero and in $L$, so $|x\cdot v|\le1$. The sum of squares over the 16 lines is eight. Consequently exactly eight roots have $x\cdot v=1$. Each gives a missing contact $p=x-v$ in $L$. Conversely for any one missing contact $p$, its $k$ displacements $x-p$ from this procedure each have squared norm two and product $-1$ with $p$. Their mutual products are nonpositive. Their sum has squared norm between $k^2/4$ and $2k$, so $k\le8$. Double counting proves the 4320 bound. Equality requires every missing contact to receive a set of eight orthogonal roots summing to $-2p$.

Test a Fourier polynomial supported on squared lengths $0,2,3,4$ with coefficients $1-4320t, 1/32-120t,1/512,t$. Its constant sums over labels force zeros on $G/L$. Can it be positive everywhere else on the frequency torus for a $t\ge0$? Can we add a cost for squared length five in the contact estimate and the polynomial? A site at squared distance five excludes 30 contacts in $L$. A group of eight displacements at a missing contact has to accommodate these extra sites too, which may force restrictions.
