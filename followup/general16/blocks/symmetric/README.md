# Four coordinate blocks

[Four equal blocks](symmetric.pdf) · [LaTeX](symmetric.tex) · [Twenty-six unequal partitions](splits.pdf) · [LaTeX](splits.tex) · [Three blocks](../README.md)

Assume separation two and periods $2\mathbb Z^{16}$. Fix a partition into four blocks. Up to one common translation, each block of each site is either integral or integral plus one half in all coordinates. This choice may vary from one site to another.

**Update.** The [remaining seven cases](../mixed/README.md) have since been settled, completing the four-block theorem.

**Result here.** For **27 of 34** unordered partitions into four blocks, including $(4,4,4,4)$, the largest number of words in a period cell is 4096. The maximal density is $\pi^8/(16\cdot8!)$. At equality all squared distances are even. The two arguments leave $(1,3,4,8)$, $(1,3,5,7)$, $(1,4,4,7)$, $(2,2,4,8)$, $(2,2,6,6)$, $(2,4,4,6)$ and $(3,4,4,5)$ open. General packings and the full half-step grid remain open. The papers are research drafts for review.

* **Four equal blocks.** The pair program gives about 4331.84. A three-point test indexed by small tableaux limits the mean number of odd costs to 0.385 at 4096 sites. Isolated words in the graph of odd costs then determine a totally singular binary space. A separate pair calculation covers 3,600 subspaces. This uses the method and one-block definitions from the [three-block paper](../last/last.pdf).
* **Twenty-six unequal partitions.** Pair functions suffice for the count. Two exceptional changes of sector are ruled out by puncturing. For $(2,2,2,10)$ a separate equality argument uses Fourier support in a binary ten-cube to recover parity from a local neighbor rule. This uses the [earlier results on three blocks](../README.md).

## Reproduction

Run these commands from this directory, preserving the adjacent [last directory](../last). The first group requires only the Python standard library. The second uses NumPy and python-flint. Assertions must be enabled.

~~~sh
python -ISB pairs4.py
python -SB splits.py
python -SB verify4.py witness.json.xz slow
~~~

~~~sh
python -B verify4.py
python -B audit4.py
python -B auditpair.py
python -B checkmore.py
~~~

| Test | Main calculation | Independent calculation |
|---|---|---|
| Four equal blocks, three points | [Expansion](verify4.py) · [Log](verify4.log) | [Alternating tensors](audit4.py) · [Log](audit4.log) |
| Singular subspaces | [Pairs](pairs4.py) · [Log](pairs4.log) | [Ordered bases](auditpair.py) · [Log](auditpair.log) |
| Unequal partitions | [Krawtchouk sums](splits.py) · [Log](splits.log) | [Walsh sums](checkmore.py) · [Log](checkmore.log) |

SHA-256 digests of the [three-point witness](witness.json.xz), [subspace tests](table4.json) and [26 pair functions](splits.json) follow. Neither implementation requires a numerical optimizer.

~~~text
7cddbcb3b2f719d01071c6aa02b1e553a9e83a8d2393a8b2c831f2979b72ae14  witness.json.xz
94d1859851dc58a398c6d04450434af14d0b9318ef8a66520dad0bd16e751064  table4.json
f8aac6a826d5da42bc8ad3589c09bb6bfb314dd7e252796937bd79f56725c625  splits.json
~~~

See [the optional search](search/README.md) for the numerical development, including a symmetric power implementation that can also take all sixteen blocks of length one.
