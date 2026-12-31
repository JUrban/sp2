# Half-integral squared distances

Use one sign of the bands throughout and take the difference lattice $M$ with $2|x|^2\in\mathbb Z$. The rescaling $2M$ is even integral. Let $O\subset M$ consist of elements pairing half-integrally with $M$ and having integral squared norm. Equivalently, on $M/2M$ it is the kernel on the radical of the form $q(x)=2|x|^2\bmod2$ with polar form $4x\cdot y$. Put $Z=O\cap O^*$. Then $2M\subseteq Z$ since it pairs integrally with $O$ and belongs to $O$.

## Labels and a four-site rule

Give each site the binary projection $\pi(x)=2x\cdot O\bmod2$ and bit $q(x)$. Together these determine its coset modulo $Z$. Indeed restriction of the projection to $2M$ determines $4x\cdot M\bmod2$. The adjacency test for nonintegral squared distance reads
$$
   q(x)+q(y)+[\pi(x),\pi(y)]=1
$$
with pairing induced by $4x\cdot y\bmod2$. Each label has an affine space of lifts modulo $2O$ with directions $H=Z/2O$. For $i$ let $k_i$ be the rank of the differences to adjacent projections and $l_i$ the codimension of the affine span of its occupied lifts. Its occupied fraction in the coset of $Z$ is at most $2^{-k_i-l_i}$. Indeed a shift $2v$ with $v\in O$ between occupied sites must preserve squared distance modulo four to all adjacent labels because its change is even and the two allowed half-integer residues differ by one.

For adjacent labels $i,j$ take pairs of sites of each. Let $v,w\in Z$ be their two differences. The parity of the squared-distance change in the first pair is
$$
        \lambda(v)=|v|^2+2v\cdot(x-y)\bmod2 ,
$$
for $x,y$ of the two labels, and likewise $\lambda(w)$. The changes have fixed parities across the rectangle since $v\cdot w$ is integral. Each entry, after translation, takes a value zero or one modulo four. Thus the mixed difference is two modulo four iff both bits flip. Equivalently
$$
      v\cdot w+\lambda(v)\lambda(w)=0\bmod2 .
$$
This is bilinear on $H$, so $l_i+l_j$ is at least the rank of $B+\lambda\lambda^t$ where $B(v,w)=v\cdot w\bmod2$. In particular it is at least $\operatorname{rank} B-1$, and at least the rank on the subspace $2M/2O$ where the product is alternating and the linear form comes from pairing with the class $2x-2y$. There the modification preserves rank by a transvection.

Write $2^e n$ with $n$ odd for the determinant of $\sqrt2O$, $a$ for the rank of $2u\cdot v\bmod2$ on $O$, and $b$ for the rank of $B$ on $H$. Splitting off the $a$ unit block of the Gram matrix at two, the remaining block divided by two reduces to $B$ modulo two. Hence $e\ge (16-a)+(16-a-b)$. The mass per label $256/\operatorname{covol} Z=2^{16-a-e/2}/\sqrt n$ times $2^{-(l_i+l_j)/2}$ is at most $\sqrt{2/n}$. This recovers the first acceptance and rejection estimates of the [integer paper](../odd/integer/integer.pdf), with accepted sites now having integral squared distances. Further gains are required.

## Grids

When $\det(2M)$ is a power of four, $2M$ lies in an even unimodular lattice $L$. Work first with the labels $2x\bmod2L$ in the full nonsingular binary space, using the pairing on $L$ and the bit $|2x|^2/2\bmod2$. Here $H=L/2L$, the modified product has full rank sixteen, giving $l_i+l_j\ge16$ and a cost multiplier one as on the integer grids. Accepted sites then lie in $B=U/\sqrt2$ for another even unimodular lattice $U$, since the binary span of the accepted labels extends to a totally singular eight-space of $L/2L$.

The accepted sites in $B$ have an even subcollection on a translate of $L'$ between $2B$ and $B$. Each exterior $y$ with $2y\notin L'$ after translation supplies a character $4y\bmod2L'$ nonzero on at least 128 roots, except possibly for the checkerboard character trivial on all roots. It has even quadratic value since $|2y|^2$ is even. Along the detected directions $r$ the sine rotates by a quarter turn in steps of $2r$. Runs have length at most three, or two on labels incompatible with $y$. In the exceptional case $2y$ must be a half-integer vector in $e_1+D_{16}^+$, which can indeed have even squared norm. Exactly one of the two halves has fractional squared distances to $y$ and there the 240 half-turn roots have no opposite pairs. This charges all such directions at vacancies, to combine with [the slice estimates](../odd/layers/slice/slice.pdf) and the [weighted count](../anchor/large.pdf).
## A character bound on every even sublattice

For an even integral $L\subset M$ of full rank and a translate supporting some actual site, translate that site to zero. Write $4y\cdot x\bmod4$, $x\in L$, for the characters supplied by sites $y\in P$. As a group their span is $(\mathbb Z/4)^a\times(\mathbb Z/2)^b$. Then the occupied fraction of the translate is at most
$$
                        (5/8)^a(3/4)^b .
$$
Choose $a$ actual site characters independent modulo two. For $b$ further actual characters subtract combinations of those to leave $2\beta_j$ with the binary $\beta_j$ independent modulo the first $a$. Write $x=x_0+2v$ with $x_0$ representatives modulo $2L$ chosen so that the first $a$ characters take only values zero and one there. This is possible by adjusting by $2L$. Now after fixing $x_0$, the first $a$ characters on $v$ give independent uniform residues modulo four. They shift the squared distances to the first $a$ witnesses by these residues. Each permits two of the four when fractional, three when integral. The type is decided by one of the first $a$ binary values on $x_0$, giving $5/8$ on average. For a further witness, after fixing those residues on $v$, the squared distance modulo two is determined up to a free bit $\beta_j(x_0)$, since $|x_0|^2$ is even. A second free bit $\beta_j(v)$ toggles the distance by two. Thus it passes at most $3/4$ of the time (only $1/2$ if fractional). The coordinate choices allow all those averages independently.

Let $2r$ be the rank of the outer pairing $4x\cdot y\bmod2$ on $M$, $\nu=\nu_2(\det L)$, and $S=M\cap L^*$. We have
$$
                2r\le 2a+b+\lfloor\nu/2\rfloor .
$$
Indeed $M/S$ is the character group just measured. First restrict one side of the pairing to $M\cap \frac12 L^*$ at rank cost $a$, then the other to $S$ at cost $a+b$. The remaining pairing vanishes on the right for $S\cap \frac12 L$, since $2x\in L^*$ on the left. Hence its rank is at most the number of cyclic factors of order at least four in $S/L\subset L^*/L$, at most $\lfloor\nu/2\rfloor$. This gives a direct bound for mass on the even part of the accepted integer comparison, independent of the number of inner binary directions.

## A determinant shortcut

For an even rank-sixteen lattice of determinant between 65 and 77, a fraction above a third forces all root components $A_1$ and at least thirteen of them. The primitive closure of $A_1^j$ has code of length $j$ and minimum weight at least eight, dimension at most $j-11$ for $j=13,14,15$ by the binary Griesmer bound. Thus its discriminant is elementary of rank at least $22-j$. Extending to the full lattice using the remaining $16-j$ basis vectors leaves mod-two nullity at least six, contradicting the determinant. At $j=16$ the determinant must be a power of two. This improves the integer determinant comparison near 68 and 72.
## Determinant eight and price rounding

At determinant eight a fraction above $1/8$ permits only $A_1$ through $A_6$ and $D_4$ through $D_7$. In particular use the $10/82$ estimate for $E_6$. There must be at least 149 roots. The eight possible lists all fail.

* At full rank the determinant divided by eight must be a square, leaving only $A_1^3 D_6D_7$ of determinant 128. A nontrivial glue class avoiding new roots needs minimum squared norm at least four. A spinor on $D_7$ gives a noninteger sum, and a zero gives at most three. With the vector class on $D_7$ one needs all three $A_1$ nonzero and a $D_6$ spinor. There are only two such classes, fewer than the required three.
* In rank fifteen there are $A_1D_7^2$ and $A_2D_6D_7$, determinants 32 and 48. The root span is primitive. In the first the single kind of glue meeting the threshold uses two spinors, but its double has norm two. The second has no such class. A lift of a generator of the projected lattice has squared perpendicular component $1/4$ or $1/6$ respectively and may be reduced in its parallel component to the minimum in its dual class. The total must be even at least four, which is not on either list.
* $D_7^2$ of rank fourteen is primitive by the same argument. The perpendicular projection has determinant $1/2$. In a reduced basis the first squared length is at most $\sqrt{2/3}$, forcing both spinors and squared projected length $1/2$ by the even total at least four. Thus the second squared length is in $[1,9/8]$. The parallel dual class must again use two spinors, but then the total cannot be even.

For the price comparison in either binary selection let the unit $A$ be the corresponding dyadic multiple of the available mass (outer $A=2^{\nu_2(n)}/\sqrt n$ with $4\nmid n$, inner $A=1/\sqrt n$). Round $2^{\kappa_j-\kappa_i-1}$ down to a power of two. This preserves the upper cost $Ax$ on the accepted neighbors, or $2Ax$ in the constant case. Indeed one bounds each neighbor by a *power of two times* $A$ using its integer-valued $k+l$ before multiplying by the power-of-two number bound on the neighbors. The group bound only weakens upon rounding down. Use all sorted prices, including the condition that avoiding more than $t$ representatives leaves no accepted labels.

The experimental calculation with these estimates leaves only $n=1$ and the rounding boundary $n=257,r=0$ at the target. For $r=0$ a fractional pair means two outer parts fully incompatible, and the product of their masses is at most $A^2$ by multiplying the two span bounds. This disposes of the latter. Need an independent check and careful proof.
