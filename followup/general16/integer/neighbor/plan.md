# Can we transfer the overcount on a grid with polar rank two?

Work without a sign rule. Put $D=D_8$, $s=D+\mathbf1/2$, $v=D+e_1$, $c=D+\mathbf1/2+e_1$ and $0=D$. Put $K=(0,0)\cup(s,s)$ and
$$
 M=K^*=(0,0)\cup(s,s)\cup(0,s)\cup(s,0)\cup(v,v)\cup(c,c)\cup(v,c)\cup(c,v).
$$
All norms on $M$ are integers, yet products need only be half-integral. The form $2x\cdot y\bmod2$ has radical $K$ and rank two. Aim for occupied fraction at most $1/32$ since the covolume is $1/2$. This tests real mixing of the two odd residues. There are no unit vectors.

Each center sends 512 to itself, 16 to each of the 736 neighbors at squared distance two (roots) and 1 to each of the 4096 at three (outer points). Total 16384. At a vacancy there are $m$ occupied roots and $n$ occupied outer points. Root types are $A$ (even half word on one block), $B$ (a signed axis on each block) and $C$ (two signed axes on one block). Outer points have an odd half word and a signed axis on the other block. Try
$$
 16m+n-a+b/7\le512.
$$
Here $a$ counts unordered $A,B$ pairs. Their product must be $-1/2$ by separation. For $b$ count $C$ paired with an outer point whose half word lies on the same block as $C$ and matches exactly one of its signs. In both cases the difference has a signed axis and a half word in $c$ with one absolute entry $3/2$. Every such pair is counted twice as $a$ across receivers (the large entry specifies the $B$ position) and fourteen times as $b$ (the large entry and one of seven others specify $C$, and there are two orientations). Thus the charge cancels. An occupied receiver automatically has no such contributions.

Fix the block carrying the outer word. Write $h,d$ for numbers of $A,C$ there and $x$ for total $B$. Each possible odd word $w$ has weight $7+$ the number of $C$ with exactly one match. Discard any with two matches on a $C$ or within distance one from an $A$. Each has capacity two. On a given signed axis of the opposite block the words have minimum Hamming distance four. A $C$ using the axis blocks it, one $B$ prescribes one word bit and two such $B$ block it. Try first to bound the combined weighted count on both orientations by the sum of $7(256-16h-16d-8x+hx)$ over the two blocks. Compare the earlier [words argument](../../sparsegrid/transfer/words/words.pdf), on a different grid, when no $C$ occur.

For $x=0$ the two capacities per word appear sufficient. For fixed $C$ the neighborhoods of chosen $A$ are disjoint, giving a weighted maximum code problem on the even words. All nonempty $C$ up to signed coordinate permutations are unions of paths, cycles, paths with one or both end edges doubled, or components on two coordinates. Distinct supports through a coordinate have opposite signs there. Allow a second sign parity for full support. The preliminary enumeration passes. For $x>0$ combine word capacities and signed-axis restrictions. No claim for this grid until those inequalities and the multiplicities are fully verified.
