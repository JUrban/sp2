# The last partition into three blocks

[Five-page paper](last.pdf) · [LaTeX](last.tex) · [Initial plan](plan.md) · [Earlier partitions](../README.md)

Consider centers with separation at least two and periods $2\mathbb Z^{16}$. Split the sixteen coordinates into blocks of lengths four, four and eight. After a common translation, each block of each center is either integral or integral plus one half in every coordinate. Choices can depend on both block and center.

**Theorem.** There are at most 4096 centers per period cell. Equivalently the packing density is at most $\pi^8/(16\cdot8!)$. At equality all squared distances are even. Lattice and nonlattice packings attain the bound. Together with [the first paper](../blocks.pdf) this covers **all 21 partitions into three blocks** and every partition into fewer blocks. The assumptions on periods and coordinates are still needed here. Independent mathematical review would be valuable.

**How the proof works.** The pair relaxation gave about 4194.57. Suppose there are 4096 words and join pairs with odd cost. A three-point certificate bounds the mean degree by 0.82037. Six binary coordinates suffice to determine the parity of all costs. The graph therefore has at most 32 nontrivial components, and more than 2048 good words with only even costs. After translating labels, their span is a totally singular plane or three-space in six dimensions. A separate pair test on 105 planes then proves that the graph has no edges and that a larger code is impossible. The proof uses no earlier lattice or uniqueness theorem.

## Verification

Run the following from this directory with assertions enabled. The first two commands use standard Python with python-flint for matrix multiplication. The last is a second implementation using NumPy and python-flint. No solver is required.

~~~sh
python -ISB parity.py
python -B verify.py
python -B cross.py
~~~

For an alternative with only the Python standard library use the first command and the following in place of the second.

~~~sh
python -SB verify.py witness.json.xz slow
~~~

* [Pair functions](parity.json) · [Verifier](parity.py) · [Log](parity.log). Twenty-two integer functions cover the 105 planes.
* [Three-point certificate](witness.json.xz) · [Verifier](verify.py) · [Log](verify.log). The XZ file decompresses to JSON. The checker uses sums of squares, counts the intersections of binary supports and takes two maxima rounded upwards.
* [Independent computation](cross.py) · [Log](cross.log). It evaluates the test functions on actual letters, contracts along each of three axes, symmetrizes explicitly over all six permutations and takes both maxima as rational numbers. The pair polynomials are computed with Walsh characters. All certificate operations are exact.

SHA-256 digests of the two inputs follow.

~~~text
44fd9067241921b2cfda4d41acecbe35ba1895ba5da17fe65ee916ebe990c1d1  witness.json.xz
d8b93c948c145fb9e64175d332b0eb7c9a3c4fd448feafd011491fe303ef5e3f  parity.json
~~~

The [optional discovery code](search/README.md) includes the direct check on a 4096-word example. It is separate from the proof.
