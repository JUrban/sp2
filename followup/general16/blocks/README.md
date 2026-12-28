# Half steps in coordinate blocks

[Proof](blocks.pdf) · [LaTeX](blocks.tex) · [Plan and search](plan.md)

In dimension 16 assume separation two and periods $2\mathbb Z^{16}$. Split the coordinates into one, two or three blocks. After a common translation, each block of each center may be integral or half-integral with the same fractional part throughout that block. Different centers may make different choices.

For **all partitions except $(4,4,8)$** the maximum number of points per period cell is 4096. At equality the squared distances are even and at most four patterns of fractional parts occur. This includes 20 of the 21 partitions with exactly three nonempty blocks. The proof of evenness uses an elementary connectivity argument in the binary twelve-cube. The exceptional partition and general packings are open here.

## Check the tables

Run both commands from this directory. They need only Python with assertions enabled.

~~~sh
python3 -ISB check.py
python3 -ISB cross.py
~~~

Both programs start from the same 22 functions in [tables.json](tables.json). The [first verification](check.log) uses binomial sums. The [second](cross.log) works directly with functions on binary words and the Walsh transform. See the proof for the deductions from the computed inequalities. The optional [search script](find.py) uses SciPy, NumPy and python-flint. Use `python3 find.py /tmp/new-tables.json` for a new search.
