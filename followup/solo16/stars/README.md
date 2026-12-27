# Integral kissing configurations in dimension sixteen

Read the [proof draft](stars.pdf) or [TeX source](stars.tex). This paper studies what can occur around a ball in a packing and which of those arrangements can persist throughout space. All balls have radius one. A star is the set of vectors to the centers of the balls touching a given ball. A full center here means one whose star has 4320 points with integral mutual inner products.

These are proposed theorems for review. The unrestricted 16-dimensional kissing number and sphere packing problems remain open.

## Results

* **Theorems 1 and 2.** An integral star has at most 4320 points. At equality it is an antipodal spherical 7-design and is infinitesimally jammed. All equality cases arise in two constructions. In the first one, a Steiner quadruple system on 16 coordinates and an even extended perfect binary code may be chosen independently. The second uses a relation on pairs of $E_8$ roots with orthogonal frames as rows and columns. Isometries can give repeated descriptions.
* **Theorem 3.** A packing with full centers everywhere has all squared distances even. It is periodic and has density $\pi^8/(16\cdot8!)$. No test of longer distances is assumed.
* **Theorems 4 and 5.** At least 273,426,771,252,759,742,800 pairwise nonisometric integral stars of size 4320 force a center that is not full within distance **four** (two ball diameters). More generally, if every center within distance $\sqrt{22}$ of an occupied site is full, the entire patch agrees with a unique globally full packing. When the central star generates a unimodular lattice, distance four suffices. This includes both counted families. The whole patch lies in the integer span of the centers through squared radius eight. Section 9 proves this using a root frame, the code covering property and a count in a quadruple system. When the central span is unimodular, evenness follows immediately. In the general case it proves evenness of that span using twenty integer polynomials, a divisibility condition and a mixed-moment obstruction to eight exceptional lines. Section 9.4 gives a separate proof for $2\sqrt{12}$ without these tests.
* **Theorem 6.** Among globally full packings, the patch through squared radius eight about one center determines the entire packing. The threshold is sharp. Sixteen pairwise nonisometric examples have *identical* neighborhoods at squared radii four and six. Section 10 gives a finite test for which stars can extend.
* **Theorem 7.** Fix 3840 mixed contacts in the second construction as in Section 11. The choices of the remaining 480 contacts give exactly 4489 congruence classes of stars. Only 256 can extend to a packing with every center full. The 210 unique, 45 double and one sixteenfold completion counts refer to fixed coordinates. This proof uses no published enumeration tables. The other 4233 classes force a center that is not full within two ball diameters.
* **Theorem 8.** In any packing, mark every center whose neighborhood through distance $\sqrt{12}$ agrees with some globally full packing. Each marked center receives a disjoint region of volume 16 inside distance $\sqrt{3}$. These regions include the corresponding unit balls and avoid the other balls up to boundaries. In particular the marked centers alone have upper ball density at most the Barnes–Wall density $\Delta$. If the limiting upper fraction of unmarked centers is at most $\epsilon$, the entire upper density is at most $\Delta/(1-(1-\Delta)\epsilon)$. The proof uses a compatibility lemma on the intersection of two balls and needs no enumeration tables.

For the contact bound, Theorem 1 permits the interval $[-4,-2]$ in addition to the discrete products $-1,0,1,2$. The [companion calculation](../annulus/partners/README.md) extends that interval to $[-4,-1.93]$ with the same equality conclusion.

## Checks

From this directory run the following using Python 3.10 or later with assertions enabled. All six scripts use only the standard library.

~~~sh
python -B check.py
python -B counts.py
python -B switch.py
python -B pure.py
python -B radius.py
python -B audit.py
~~~

* [check.py](check.py) recomputes the zonal coefficients, the line counts and the polarization comparisons, including a separate enumeration of feasible height histograms and the squared-length-fourteen case, the radius four inequalities and the arithmetic for moving the ball in Section 9, as well as the volume weights and bisector comparisons in Section 12. See [check.log](check.log).
* [radius.py](radius.py) checks the finite exclusions in Section 9.3 using [twenty integer vectors](cuts.json). See [radius.log](radius.log). The solver that suggested the polynomials is unnecessary for verification.
* [audit.py](audit.py) checks all 235 steps of [the transcript](transcript.json) with a separate height enumeration, contraction formula and positive quadrant substitution. It also checks the exceptional case in Section 9.3. See [audit.log](audit.log). Regenerate the transcript with `python -B radius.py --emit 2>transcript.json`.
* [counts.py](counts.py) checks the count using published table entries. See [counts.log](counts.log). The inputs come from [Kaski, Östergård and Pottonen](https://pottonen.kapsi.fi/sqs16.pdf), [Östergård and Pottonen, Table I and Sections IV–V](https://arxiv.org/pdf/0806.2513) and [Östergård, Pottonen and Phelps, Table XI](https://arxiv.org/pdf/0903.2749). The script does not repeat those classifications.
* [switch.py](switch.py) checks the 16 arrays, the quotient span and all 322,560 affine permutations in both orders of the two factors. See [switch.log](switch.log).
* [pure.py](pure.py) generates the 270 choices on each side, tests the forced columns and elementary shears, and checks all 316 resulting arrays in the given coordinates. See [pure.log](pure.log).

The scripts check specific finite calculations. The deductions connecting them require mathematical review. For comparison, [Takhanov](https://arxiv.org/abs/2611.00927) counted 4,072,728,621 isometry classes in a family of infinitesimally jammed 4320-point configurations. The large bound here is a lower bound with a further obstruction to extension. We do not assume the families disjoint.
