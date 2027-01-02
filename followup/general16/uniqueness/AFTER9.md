# Which level sees what?

**January 2 update.** A [shorter and stronger construction](torus/README.md) now obstructs the Cohn–de Laat–Salmon bounds through six points. The stronger test using arbitrary squares of pair counts remains open in Euclidean space.

January 1, 2027, after the ninth memo and the follow-up on higher moments.

**The unrestricted gap remains about 52 percent in this project.** No result here forces an arbitrary packing of high density to lie on a particular grid. Even the full reciprocal-grid problem remains open. On the grid the numbers eleven, nine and eight refer to different statements about a fixed list, changing lists and stability. The [full-grid estimate](../sparsegrid/marked/README.md) is a factor 1.029653 upper bound, conditional on being near the grid. It allows all 256 phases.

### What the pair method sees

A stationary packing with a typical center at zero has a positive pair measure on the other centers. The Fourier transform after adding the origin is positive, with an atom accounting for density. These conditions alone omit many tests. The [fixed-radius theorem](README.md) shows that in this dimension they permit **exactly the right local pair measure to any prescribed radius** and too much mass at zero frequency. This is stronger than seeing that a particular numerical optimizer has wrong short shells. The mechanism is the excessive simultaneous zero set forced on a candidate scalar Fourier kernel. The theorem leaves room for local transfers and methods with several variables.

### What an extra point changes

* [Theorem 1 of the new paper](lines/lines.pdf) proves that no such excess-density measure with agreement to radius four passes the triangle test. At a contact, positivity identifies it with its opposite. Now change the marked center and propagate to arbitrarily distant points.
* The [full triangle obstruction](cyclic/README.md) uses **different** short data. It already rules out sharpness of the Cohn–de Laat–Salmon three-point bound in dimension sixteen, even with no cutoff. It does not rule out every inequality using triangle counts. The [variance test](probe/README.md) is one example.
* [Theorems 2–3](lines/README.md) use the fourth point to obtain a linear error estimate and dispose of the need to prescribe local counts. They do not prove sharpness with unrestricted short distances.
* In the presence of the even support and equality in density, the [new theta-series result](lines/shear/README.md) forces every triangle count. Even the counts at each individual site of a periodic even optimum are universal. A four-point count distinguishes the lattice property. This is one reason to look at the unmarked moment matrix indexed by pairs as well as positivity with marks.

The [four-point obstruction at 5000](../angular/four/circle/README.md) concerns points on a **single kissing sphere**. It does not settle four-point bounds on ordinary Euclidean packings. Conversely, the two new papers do not show that the extra information about contacts suffices for arbitrary packings. A proof via these methods would need a reason to exclude substantial off-shell mass at high density.

### Local tests and review

The [pointwise obstruction](../localize/classstar/radius/scan/split/README.md) concerns fixed additive probes on the grid through radius two. It places no limit on what finite-range redistribution can prove, or even what other nonlinear windows of that size can do. For comparison, the [finite-range result in dimensions 8 and 24](../localize/README.md) does achieve equality.

Independent human review would be especially useful. The [signed theorem](../localize/signed/README.md), [gluing](../localize/glue/README.md) and [seven-phase proof](../localize/phases/cover/README.md) all have separate guides. For the theory question, start with [the arithmetic-free parts of the contact-line proof](lines/README.md) and [the first differing shell argument](lines/shear/shear.pdf#page=2). For the claim of nonsharpness at the three-point level see the [review sheet](REVIEW.md).
