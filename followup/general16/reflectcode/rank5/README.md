# Reduction in binary rank five

**[New stretch argument](../singleline/README.md)**. The sharp bound now holds above $793/2048$ occupancy at every binary rank. The last six-site case would require at least 27 short lines in the four-set classes to attain or improve on the target density.

**Update.** The [two added translates theorem](../twoextra/README.md) resolves the second case below, with no restriction on the metric. Only the six-point affine basis with every four-set occurring as a short label remains. The [even ambient case](../primal/README.md) is solved for both.

[Five-translate paper](../five.pdf) · [Enumeration](cases.py) · [Output](cases.log)

Consider a Euclidean lattice $M$ in dimension sixteen with a surjective binary labeling $\pi:M\to V$. A code $C\subset V$ gives the sites $\pi^{-1}C$ at separation at least two. Write $S$ for the labels of nonzero vectors shorter than two. We have $S\cap(C+C)=\emptyset$. The desired volume per site is $|V|\operatorname{covol}(M)/|C|\ge16$.

**Reduction.** Assume the [lattice theorem](../../../solo16/single/README.md) and [five-translate theorem](../README.md). In rank at most five, up to affine changes of coordinates, only the following two cases still need proof.

* Six affinely independent labels. Identify $V$ with even subsets of six indices, under symmetric difference. The sums are the empty set and all pairs. We may suppose every four-set occurs in $S$.
* Seven nonzero elements of a three-dimensional subspace $H$ and two additional labels $b,c$ independent modulo $H$. Here $V=H\oplus\langle b,c\rangle$. Put $a=b+c$. The short labels lie in $\{b,c\}\cup(a+H\setminus\{a\})$, with the set difference taken after translation.

The same reduction works with any binary rank when $\dim\langle S\rangle\le5$. As in Theorem 2 of the five-translate paper, choose the most populated slice parallel to $\langle S\rangle$, translate it into that subspace and pull back by a projection. The new density is at least the old one.

## Proof

We may assume $C$ spans affinely in rank five by restricting the lattice to the preimage of the affine span after a translation. The lower ranks are covered by Theorem 2 of the five-translate paper. Write $m=|C|$. It suffices that $V\setminus S$ contain a subspace of size at least $m$, since its preimage is a packing lattice.

Choose an affine basis in $C$. Its differences identify $V$ with the even subsets of six indices. Explicitly send an even subset to the sum of the indexed basis points, whose affine independence gives injectivity. This accounts for all pairs. As soon as one four-set lies outside $S$, the even subsets of that four-set give a packing subspace of size eight. Every extra point produces such a difference. Indeed, relative to a fixed basis point its difference is either a four-set or the full set, and in the latter case changing the chosen basis point toggles two indices. This proves the reduction for $m\le8$.

For $m>16$ the sumset is all of $V$ by the pigeonhole principle. Take $9\le m\le16$. The three nonzero labels of a plane cannot all belong to $S$, since there would be at most one occupied label in each of eight cosets of the plane. If some linear functional is one throughout $S$, its kernel suffices. Otherwise there is a minimal odd relation among labels of $S$. To see this, try extending the map taking value one on these labels by linearity. Failure means that two expressions for the same vector have opposite parity. A shortest odd relation has no nonempty proper subrelation, since we could take the odd part. Its length is at most six by rank and cannot be one or three. It has length five.

Write $F=\{f_1,\ldots,f_5\}$ for the labels of this relation and $U$ for their span of dimension four. In either coset of $U$, translate an occupied point to zero. All further occupied labels in that slice must be edges $A_{ij}=f_i+f_j$, and no two can be disjoint, since the sum of disjoint edges is in $F$. All the edges either share a vertex or form a triangle. Thus each slice has at most five points. A slice of size five is a translate of $F$. A slice of size four is contained in such a translate or is a translate of $T=\{0,A_{12},A_{13},A_{23}\}$ after relabeling.

Translate so the larger slice is $F$. If the other is contained in $t+F$ for some $t\notin U$, its size is at least four. Thus $C+C$ contains all of $(F+F)\cup(t+F+F)$, since each pair has an endpoint among the four. The packing can be enlarged to the pullback of $F$ by projection along $t$. This case follows from the volume gap for five independent labels.

The only remaining case is $C=F\cup(t+T)$ with $t\notin U$. Put $b=f_4$, $c=f_5$, $a=b+c=f_1+f_2+f_3$, $H=\langle T,t+f_1\rangle$. The two labels $b,c$ are independent modulo $H$, as none of $b,c,a$ belongs to $T=H\cap U$. Now $C+a=(H\setminus\{0\})\cup\{b,c\}$. Taking pair sums gives exactly the excluded labels in the second case. This proves the reduction.

## Independent finite check

With standard Python and assertions enabled, run

~~~sh
python -ISB cases.py
~~~

After fixing an affine basis $\{0,e_1,\ldots,e_5\}$, the check tests every way of adding zero to five further labels. Every larger code contains one of the tested eleven-point codes. Among 2600 normalized nine-point choices, 2480 contain a hyperplane in the sumset, 60 project to the five-point case and 60 have the form seven plus two. These counts refer to normalized choices before identifying equivalent ones. The test only uses the complement of the sumset as the largest possible $S$.
