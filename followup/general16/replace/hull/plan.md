# Must a finite replacement stay in the interior of what it removes?

29 December, 10:13 UTC. New test from the [two-copy matching problem](../../defect/cardinal/path/README.md).

Let $X$ be a periodic reference with all squared distances even and number density $1/16$, including Barnes–Wall. For $x\notin X$, does the interior of the convex hull of $Q=X\cap B_2^\circ(x)$ contain $x$? The answer was positive for the weaker closed hull in 5000 trials with uniformly sampled $x$ in a box of periods of Barnes–Wall. This could strengthen the [replacement theorem](../README.md) at every cardinality by confining the new sites to the hull of the removed sites. It would also give exact first moments for distributing the demand of a new point among the old ones, with no negative weights. This by itself gives no upper bound on the total load.

## Planar moment test

If the answer is no, choose a unit vector $v$ with $v\cdot(q-x)\le0$ on $Q$. Take a site $p$ nearest to $x+\beta v$ with $\beta=0.267$. Since $\sqrt3+\beta<2$, $p$ belongs to $Q$. Put $x-p=r e$, $v=c e+d z$, with $c,d\ge0$, $e,z$ orthonormal. Then
$$r^2+2\beta rc+\beta^2\le3.$$
For every site $p+s$ at squared distance $2m$ about $p$ write $a=s\cdot e$, $b=s\cdot z$. Necessarily
$$
a^2+b^2\le2m,\quad ra+\beta(ca+db)\le m,\quad
 a\le (m-2)/r+r/2\ \text{or}\ ca+db\le rc.
$$
This includes all ties. Central symmetry allows folding onto $a\ge0$ for an upper bound on any even polynomial.

Harmonic moment relations between the shells provide a test of these inequalities. In degree $\ell>0$ the homogeneous harmonic theta series has weight $8+\ell$, with at least order two at each cusp of $\Gamma_0(2)$. This uses the even distances and spectral support of the reference. The first $\lfloor\ell/4\rfloor-1$ coefficients starting at $m=2$ determine the rest, interpreting negative counts as zero. In particular every shell is a spherical 7-design. Use $m=2,3,4$ through $\ell=14$. Search for polynomials with zero combined sum on actual shells but strictly negative throughout the indicated domains using the projected harmonic relations.

The first numerical experiments with $p$ nearest to $x$ did not exclude some parameters around $r=1.5$. The shift $\beta$ improves the results. Grid samples without boundary control give false positives. Check the continuous domains and the harmonic identities before relying on the test. The sharp sphere packing problem remains open even on success.
