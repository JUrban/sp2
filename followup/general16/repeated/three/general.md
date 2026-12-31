# December 31, 14:17 UTC · Removing the grid in the ternary theorem

Use the notation of the [two phase matrices](../index/index.pdf) with $3|x-y|^2$ even integral. Let $K=M\cap M^*$ for the generated lattice $M$. Then $3M\subseteq K$, and $K$ is even. The labels in $G=M/K$ form a nonsingular ternary space with $g^2=|G|$. Write $D=[M^*:K]=4^j n$ with $4\nmid n$ and set $a=2^j$. The rank $R$ of the ordinary product on $K$ modulo two is even and satisfies $R\ge16-2j$ by the determinant.

* Use mass $256\sqrt D/a$ times number density. The [same two-phase argument](thirds.pdf) gives upper mass $1+\sqrt3$ on labels occupied to fraction at most $a/256$. Again all higher labels are compatible by orthogonality in $K/2K$. The second moment bound $\sum A_y^2\,d\mu(y)\le4F/3$ retains the same constants. Check both factors of $a$.
* Complete the high labels to a maximal totally singular ternary subspace after translation. Its preimage $L$ is an even lattice of determinant $\Delta=D3^h$ where $0\le h\le2$. Outside $L$, a site is incompatible with all its points or has the compatible ones in a translate of an index-three sublattice. With $m=\lceil16/\sqrt{\Delta}\rceil$, the [rounded bound](../odd/integer/integer.pdf) gives
$$
      F\le U=\frac{256}{a3^{h/2}m},\qquad
      B_y\le Z=\frac{256}{3a3^{h/2}\lceil m/3\rceil}.
$$
* At total mass above $T=(4095/4096)\,16\sqrt n$ we need $F>T-11/4$. If $T>U$, $T-11/4>Z$ and $(T-U)(T-11/4-Z)^2>4U/3$, the second moment suffices. Large $\Delta$ need no arithmetic. The ratio $U/T$ is at most $256/(4095\sqrt{\Delta}/256)$, while $(11/4)/T$ is at most $704/4095$. Thus $\Delta\ge400$ is impossible.
* The numerical test below 400 leaves powers of four and $\Delta=8,9,12,29,32,36$. For 9 we have $D=1$ and [Corollary 5](thirds.pdf) applies. For powers of four embed $L$ in an even unimodular lattice $V$. Then $\sqrt3(M+V)$ is even integral since $3M\subseteq K\subseteq L$. Its discriminant is killed by three as it contains $\sqrt3 V$. The proof of the same corollary embeds this into an even unimodular lattice, recovering the grid.
* For 29,32,36 the occupied fraction of $L$ would exceed $1/4$. Then only $A_1,A_2$ components are possible, with at most 48 roots. The modular pair requires more. For 8 the occupied fraction exceeds $1/7$. At most 144 roots are possible with $A_1$ through $A_5$ and $D_4,D_5,D_6$. The lower bound exceeds 148. For 12 the occupied fraction exceeds $1/6$. Exclude $D_5$ too since there are at most eight mutually nonpositive roots in $D_5$. Nine would require three opposite pairs orthogonal to an equilateral triangle, which leaves only two coordinates. This leaves $A_1$ through $A_4$ and $D_4$, at most 96 roots instead of the required 116.

The two-grid proof already has slack $1/4096$ of the target. Thus any example above this threshold on the full ternary rule should have only even squared distances.
