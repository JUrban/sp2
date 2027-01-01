# Tests of local scores and their averages

Four score tests exact on the reference configuration fail at individual places of other packings. We checked what happens on periodic completions. [An edit of just two sites](#one-extra-unit-at-arbitrarily-high-density) preserves one failure as the density tends to the proposed optimum. All distances are in units with minimum separation two.

[Integer checks](suite.py) · [Full results](suite.log) · [Denser example](fill.py) · [Log](fill.log) · [Changes without wrapping](defect.py) · [Log](defect.log)

| Packing and statistic | Level | Largest | Places over | Population | Mean |
|---|---:|---:|---:|---:|---:|
| [Weighted neighbors](../angular/soft/full/soft.pdf), per center |4320|4536|1|8417|$5227621264/18407979$|
| [Common contacts](../integer/edge/README.md), per directed contact |280|296|2|127488|$29735/332$|
| [Row score](../integer/sections/odd/excessrow.pdf), per center |768|790|1|775|$12402/25$|
| [Three short shells](../integer/sections/twolayer/plan.md), per vacancy |512|513|1|1048093|$15579648/1048093$|
| Same score after filling |512|513|1|1032253|$526514688/1032253$|

These means do not establish an inequality for other packings. For the last two rows the total is forced by double counting. The information is how the losses are distributed. The [sharp theorem for this grid](../integer/sections/twolayer/lift/deeper/README.md) already gives the requisite mean bound.

## One extra unit at arbitrarily high density

Put $H=\mathbb Z^8\cup(h+\mathbb Z^8)$ with $h=\mathbf1/2$. For a packing in $H^2$ score each grid position by counting occupied points at squares $0,1,2,3$ with respective weights $512,116,16,1$. Occupied points always have score 512. The total sent by one point is $512+32\cdot116+992\cdot16+12672=32768$. Thus a mean at most 512 implies density at most $1/16$.

**Proposition.** For every integer $m\ge1$ a packing of periods $2mD_8\times 2mD_8$ has exactly one vacancy per period scoring 513, all others at most 512, and relative density
$$
      1-\frac{61}{16384\,m^{16}}.
$$
For $m\ge3$ exactly 685157 vacancies per period score below 512 and their combined shortfall is 1998849. A nonperiodic packing of density exactly $1/16$ can have a vacancy scoring 513 as well.

**Proof.** Write $x\in H^2$ as its integral part plus one half word or zero in each block. Use coordinates numbered from 0 to 15. Start with the positions with exactly one half word whose integral parts have even coordinate sum and bitwise exclusive-or of the odd coordinate indices equal to 8. This is a translate of the corresponding subgroup with zero syndrome and both blocks of the same layer. Indeed a carry of a half word contributes eight ones with exclusive-or zero. The subgroup has index 64 by independence of the layer and binary checks. Within a layer a nonzero binary difference has weight at least four. A change of layer gives sixteen half-integers. This is an optimal packing on this grid with 16384 centers per $2D_8\times 2D_8$ period. All positions score 512, as one verifies on the 64 cosets by [fill.py](fill.py).

Insert $A=(e_1,e_1)$ and $B=(0,-h)$ using the first axis in each block. Their squared distance is five. Remove all original sites at distance less than two from either. The direct shell enumeration in [defect.py](defect.py) gives 32 removals per insertion, all at squared distance two from that insertion. Sixteen in each group have squared length three and sixteen have squared length five. The only overlap is $(e_1,e_1-h)$, of squared length three. At the origin, the 31 losses of weight one and the two gains of weight sixteen leave 513. Exactly the [483 local points](../integer/sections/twolayer/spill.py) occur at squared lengths below four.

To count every affected place without repetition, add every step of squared length below four to each of the 65 changed positions. The step lists come from zero, signed axes, signed pairs of axes or half words, and signed triples of axes on each block. Keep sums of squared lengths through three. Collect the signed weights by the resulting position. Doubled coordinates shifted by seven are in $[0,15]$, so the sixteen digits encoded in one 64-bit word distinguish them all. The only positive total is one at the origin. There are 685157 negative totals, with sum $-1-61\cdot32768$. This finite edit proves the nonperiodic assertion since it does not change the density.

For $m\ge2$ the translates of the changes are disjoint, since they are in balls of radius $\sqrt5$ and the shortest period has length $2m\sqrt2$. New sites on different translates have separation at least $2m\sqrt2-\sqrt5>2$. The total score change is the sum of the translates. Only the origins can see a gain, and each still does since all affected positions are within $\sqrt5+\sqrt3$ of the origin. For $m\ge3$ the affected regions are disjoint. For $m=1$ the direct quotient check in [fill.py](fill.py) counts every lift of every short displacement. It gives the same net removal and exactly one excess. The claim follows. $\square$

## Other periods and checks

* [The star](../angular/soft/annulus.py) uses the origin, 4320 contacts and 4096 points of square $16/3$. Score neighbors at square $4\le s<6$ by $128(6-s)(8-s)/s^5$. Use periods $(7/2)D_{16}$. In sixths, the absolute coordinate sums on the largest one, two and four positions are at most 12, 12 and 24 at every site. For a period $21d$ with $|d|^2=4$, one axial coordinate of a translated difference has magnitude at least $42-24=18$ or the sum on four coordinates has magnitude at least $84-48=36$. Either gives length at least 18. Larger periods are excluded by $21\sqrt6-2\sqrt{192}>\sqrt{216}$. For a root $d$, every difference $v$ with $|v-21d|^2<216$ has $v\cdot d\ge22$. The code checks all these possibilities, plus the full unshifted array. The extra 14400 directed near pairs across periods all have squared distance $9/2$.
* [The 296 example](../integer/edge/example.py) uses periods $2\mathbb Z^{16}$. A contact in the same class is a signed period axis. For different classes enumerate every nearest lift, including ties. In doubled coordinates two neighbors are a contact pair exactly for dot product eight. Exactly one undirected edge orbit has excess. All other edge orbits have at most 184 common contacts.
* [The row](../integer/sections/odd/check144.py) uses the threefold horizontal period in the second coordinate, all other horizontal periods two, and vertical periods four. At each vertical position take sixteen times its row size plus the sizes of rows at unit vertical steps. Weight this by the row size. The central row has size one. Other rows score at most 587 each. For the general averaged implication see [Proposition 2](../integer/sections/odd/rows16.pdf).

## Replay

Run here with Python 3.10+ and NumPy. Keep assertions enabled.

~~~sh
python3 -IB suite.py | diff -u suite.log -
python3 -B fill.py | diff -u fill.log -
python3 -B defect.py | diff -u defect.log -
~~~
