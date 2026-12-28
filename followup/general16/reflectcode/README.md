# Five translates with reflection symmetry

**[Counting short lines](sumfree/counting/README.md)**. The sharp bound holds above quarter occupancy when the short labels span at most nine dimensions in the full parity quotient. In this range the case with an odd relation has volume per site above 16.08. The new paper also gives geometric bounds without prescribed periods.

**[New stretch argument](singleline/README.md)**. The sharp bound now holds above $793/2048$ occupancy at every binary rank. The last six-site case would require at least 27 short lines in the four-set classes to attain or improve on the target density.

[Ten-page proof](five.pdf) · [LaTeX](five.tex) · [Integer witness](five.json) · [Verification log](verify.log) · [Lattice theorem](../../solo16/single/README.md)

**[An all-rank criterion and classification](folded/README.md)** uses the eigenvalues of a folded cube and the new covolume estimate of 6.4382. It also improves the six-translate result for ten directions in one slice to a cutoff of 2.003.

**Further results.** The [rank-five reduction](rank5/README.md) and [two added translates](twoextra/README.md) leave a single case in binary rank five. Read [even examples](primal/README.md), [ten short directions](ten/README.md), [thirteen exact directions](layers/README.md), [triangle-free lattices](sumfree/README.md), [distorted frames](frame/README.md), [contact moments](../stretch/README.md) and [perfection and nonintegral minima](perfect/README.md) for what is known there and in higher ranks. At equality the [subspace theorem](sandwich/README.md) applies, but [a sequence in rank six](limit/README.md) rules out a uniform margin from that criterion alone.

A reader suggested studying packings invariant under reflection about every site. With a site at the origin the integer span $M$ of the sites is discrete, and the periods include $2M$. In full rank the sites occupy a binary code $C$ in $V=M/\Lambda$, where $\Lambda$ is the period lattice. We also allow a chosen period sublattice containing $2M$.

The two conclusions use different inputs.

* **Strict gap independent of the lattice theorem.** When $V$ has rank four and the code consists of an affine basis, volume per site exceeds **16.03** at separation two. No arithmetic condition on the metric is needed. This is the first code size for which the elementary reduction by taking a large packing sublattice in the difference set fails. The proof uses a more detailed analysis of what happens to half-sums and half-differences.
* **Sharp upper bound using the [lattice proof](../../solo16/single/single.pdf).** The Barnes–Wall density $\pi^8/(16\cdot8!)$ is an upper bound if there are at most five sites per primitive cell, if $\dim V\le4$, or if the labels of the nonzero vectors of $M$ of length below two span dimension at most four. Here each condition suffices on its own within the reflection-symmetric class. The proof does not give a uniqueness statement for these unions.

This is a computer-assisted research draft. Independent review of both the mathematical reductions and the arithmetic is needed. The general packing problem and the unrestricted binary-code case remain open.

## Verification

Place [count.py](count.py), [core.py](core.py), [verify.py](verify.py) and [five.json](five.json) together. With Python 3.12, NumPy and python-flint, run in that directory with assertions enabled.

~~~sh
python -B verify.py
~~~

The last line is `All five-translate arithmetic tests passed.` The exact objective gives volume above $16.0315294609$. The file has SHA-256 digest `2f6d46a6f405bbfc2d1613e6bea89a331945ee84a4820828c2e45ed3008e4c0b`. The [standalone one-variable tests](radial.log) need just standard Python with the files in the same directory.

~~~sh
python -SB core.py
~~~

The four pair domains are numbered 0 through 3. The three triangle domains are numbered 4 through 6. To repeat only the three-edge test run the following command.

~~~sh
python -B verify.py five.json 5
~~~

Section 5 of the paper describes a shortcut for the band of lengths in that test. The [longer replay](subdivision.log) passed on the same input without the shortcut, with 288824 terminal boxes. It used the same Bernstein construction. The two runs are not independent mathematical reviews.

## How we found it

[Initial reduction](plan.md) · [Parity classes and cube geometry](cube.md) · [Counting three simultaneous companions](collision.md) · [Numerical searches](search/README.md)

The estimate for three simultaneous companions was decisive. A long line with a particular label can combine with three short lines at neighboring cube vertices. A costly instance of this event determines three short lines carrying excluded labels. The angle restriction among all such excluded lines bounds their number by 48. A second rank argument projects away the three recovered directions and leaves at most 31 long lines per signed triple. The cap of 276148 counts the costly events over the entire ambient lattice and all ten edge labels. It permits a higher price on pairs of contacts which would otherwise consume one third of the weight of the long output.

The unrestricted problem allows arbitrary numbers of translates with arbitrary offsets. The proof uses the exponent-two quotient essentially. A direct extrapolation with six independent translates on a sampled grid gave a volume estimate around 13.9, short of 16.
