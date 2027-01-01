# Can the horizontal periods be dropped?

Set $E=E_8/\sqrt2$. For the no-period problem on $E\times E$, first try to overload one row of unit steps. A test with antipodal pairs alone gives a useful exact answer.

If $X$ consists of points of odd squared norm in $E$, and has separation at least $\sqrt2$, it has number density at most $1/2$. Each point lies at unit distance from exactly two points of $2E$. At each such center the possible directions have nonpositive mutual products, hence number at most sixteen. Now $2E$ has covolume sixteen. This settles the proposed overload of the odd positions. The [spectral screen](odd.log) suggested a sharp Hoffman bound. A short proof is to sum the positive root matrices $A+4I$ centered at the vertices of $2E$. An odd-odd edge has exactly one such center because nonorthogonal root lines fix their two signs once the difference is given. A vertex has two centers. Thus the odd graph has lower spectral bound $-8$.

## Stronger result from the same observation

Fix a vertical position $y$ and for any horizontal site $z$ count the occurrences at squared horizontal and vertical displacements $(i,j)$ as $n_{ij}$. Then
$$
 16 n_{00}+8(n_{10}+n_{01})+n_{20}+\tfrac12 n_{11}\le16 .
$$
For shell two, take the trace of the second moment in the horizontal factor. A family of unit vectors at nonpositive products has second moment at most twice the identity. Shell one is easy separately.

Summing over a class $a+2E$ gives credit 16 to every occurrence on row $y$ and credit $8,1,0$ to a vertical neighbor in class $a$, at odd difference, or at nonzero even difference respectively. The target needs credit one per neighbor. An odd translate for all neighbors suffices. So does concentration on eight classes, or a more general distribution condition. The [weighted theorem](../roots/weighted8.pdf) converts these estimates to density without any periods.

The attempts in [joint.py](joint.py) add shell $(2,1)$ to credit neighbors at nonzero even difference with weight $1/16$ each. This would require $16n_{20}+8n_{11}+n_{21}\le256$. The local relaxation allows 454. Also the full extension with $128n_{10}$ fails on two opposite first-shell vectors and one compatible $(2,1)$ point. Thus a direct extension by this one shell is insufficient. Study the averaging over labels globally next.
