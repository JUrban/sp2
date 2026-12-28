# Half steps in coordinate blocks

[Proof](blocks.pdf) · [LaTeX](blocks.tex) · [Plan and search](plan.md)

In dimension 16 assume separation two and periods $2\mathbb Z^{16}$. Split the coordinates into one, two or three blocks. After a common translation, each block of each center may be integral or half-integral with the same fractional part throughout that block. Different centers may make different choices.

For **every partition into at most three blocks** the maximum number of points per period cell is 4096. All squared distances are even at equality. The [last partition](last/last.pdf) uses a three-point test followed by an argument with six parity bits. See its [proof guide and exact checks](last/README.md).

The [first paper](blocks.pdf) covers every partition except $(4,4,8)$, including 20 of the 21 partitions with exactly three nonempty blocks. In those cases it also proves that at most four patterns of fractional parts occur at equality. The proof of evenness uses an elementary connectivity argument in the binary twelve-cube. The unrestricted problem remains open.

## Check the tables

Run both commands from this directory. They need only Python with assertions enabled.

~~~sh
python3 -ISB check.py
python3 -ISB cross.py
~~~

Both programs start from the same 22 functions in [tables.json](tables.json). The [first verification](check.log) uses binomial sums. The [second](cross.log) works directly with functions on binary words and the Walsh transform. See the proof for the deductions from the computed inequalities. The optional [search script](find.py) uses SciPy, NumPy and python-flint. Use `python3 find.py /tmp/new-tables.json` for a new search.
## Four blocks

[The next two papers](symmetric/README.md) give sharp size and even distances at equality for 27 of the 34 four-block partitions. The [final two papers](mixed/README.md) cover the other seven. See [Corollary 2](mixed/mixed.pdf) for **every partition into at most four blocks**. The first 27 include four equal blocks by an integer certificate using alternating tensors, and a ten-cube argument in the case of blocks of lengths two, two, two and ten.
