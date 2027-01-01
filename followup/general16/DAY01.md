# General sphere packing in dimension sixteen · closing report

Solo research from December 30, 2026 at 20:23 UTC through January 1, 2027 at 20:23 UTC. This report links to drafts and their finite checks. Independent mathematical review is still needed. The [first-day report](DAY31.md) and [notebook](NOTEBOOK.md) give the chronology.

## The unrestricted problem

**Open.** For unit balls the target is $\pi^8/(16\cdot8!)$, about 0.01470816439743. The best upper bound obtained in this sprint for arbitrary packings is

$$
\frac{4609219658636670308805105946}{206435604236101053770643090075}
 < 0.022327639050894 .
$$

That is about 1.518044 times Barnes–Wall. The [seven-page proof](tapered/tapered.pdf) and [replay guide](tapered/README.md) apply without a grid or a periodicity hypothesis. The argument assigns a disjoint region of volume greater than 10.5396277948267 within distance $\sqrt3$ of each center. A sharp average would be 16. The gain over the previous project bound 0.022423511124468 is about 0.43 percent.

## The reader's eighth note led to two outcomes

**Gluing works on larger overlaps.** Fix the Barnes–Wall lattice $B$ of minimum distance two and its reciprocal grid $G$. A label specifies one of the 256 cosets of $B$ in $G$. The sharp bound holds for every packing on any [eleven fixed labels](localize/phases/cover/eight/nomate/eleven.pdf). The local version allows completely different labels in different balls of one sufficiently large fixed radius. Globally all labels may occur.

* Up to eight labels in each ball works without further conditions.
* For nine or ten labels in a ball, the following condition suffices. At nine, every eight-subset must have an even or marked receiver. At ten, every nine-subset must have one. The choices can vary by subset and by ball. One can also always use a set with a common even receiver, of size up to 136.
* The tests are finite. In $G/B$, write $q(t)$ for squared norm modulo two. For a label set $T$ an even receiver is a $z$ with $q(z+t)=0$ throughout. A marked receiver is a $z$ outside $T$ with exactly one odd exception $h$ and with $z$ different from $h+t+u$ for distinct other labels $t,u$.
* For each such stable set through nine, simultaneous saturation forces $2B$ periods and even squared distances. This gives rigidity at periodic equality and expands the [approximate patch criterion](localize/glue/moving/moving.pdf) with freely changing orientations. The radii and approximation tolerance are existential.

The [eight-phase paper](localize/phases/cover/rigid/joint/joint8.pdf) collects every period constraint at one frequency. The [ten-label paper](localize/phases/cover/rigid/joint/more/mid9.pdf) gives a common Walsh calculation. Its extended check covers 721 residual classes, using 3,069,771,776 matrices. The last 2,880 frequencies required equations at individual outer positions. The [three-page addendum](localize/phases/cover/rigid/joint/more/marked9.pdf) handles the six singular cases. The key is that three sums of occupied roots on mutually odd phases cannot change by the same nonzero grid vector. See the [replay guide](localize/phases/cover/rigid/joint/more/README.md).

The final sufficient test admits over 97.244 percent of ten-element subsets. This is purely a fraction of subsets of a 256-element space. Dense packings might concentrate on the exceptions. There are 84 eight-label and 2,920 nine-label classes with neither kind of receiver. Their fixed-label density bounds are already known here. Their stability is open.

**A fixed pointwise test fails.** Two actual configurations rule out every fixed additive window on $G$ through squared radius four, including signed directional weights, under the stated normalization. The [six-page proof](localize/classstar/radius/scan/split/split.pdf) gives an overload factor of at least $12032/12017$. The [completion theorem](localize/classstar/radius/scan/frames/array16.pdf) proves exactly where the extra sixteen contacts first become possible in a family of examples. See also the [response to the reader](localize/READER8.md). These examples do not give packings denser than Barnes–Wall.

## Other advances worth checking

* The [four-point obstruction](angular/four/circle/README.md) gives a formal contact count of 5,000 at all degrees in the specified second-level moment relaxation. The [stronger version](angular/four/circle/across/README.md) passes additional projected cap inequalities while a binary consistency inequality detects the problem. This limits a kissing-number method. It neither constructs 5,000 actual contacts nor rules out every higher-order density proof.
* The [two-copy Fourier theorem](integer/sections/twolayer/lift/deeper/README.md) is sharp on two copies of the dual of $D_8$. Both odd residues can occur. The [individual-row counterexample](integer/sections/odd/excessrow.pdf) helps explain why averaging matters.
* In dimensions eight and twenty-four the [finite-range volume estimate](localize/window.pdf) obtains local stability from the sharp Fourier functions. In sixteen the [signed estimate](localize/signed/README.md) and [moving patches](localize/glue/moving/moving.pdf) charge simultaneous failures of two local tests.

## What still needs an idea

The Euclidean problem needs a net cost for centers that fail the signed threshold and admit no usable local grid. An averaged inequality must survive the actual overloads and the all-degree formal examples. On the grid, a more focused question is whether tight midpoint counts alone force periods on the unmarked overlaps. A proof for the entire grid would still leave the passage from arbitrary packings to that grid.

The research is on the local Git branch research/solo16, in followup/general16. The [priority file](QUESTIONS.md) and [full index](README.md) contain additional paths. No subagents or Lean were used in this two-day sprint.
