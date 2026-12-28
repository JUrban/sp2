# Partners in the first unresolved period cell

[Short proof](partner.pdf) · [TeX](partner.tex) · [Exact check](pair.py) · [Log](pair.log)

For the 2025 choices of type 3a in the [period classification](../periods/README.md), the number of occupied sites is at most **526,196**. The best scalar Fourier test gives 529,047. The construction has size 524,288. This result leaves a gap.

Take one distinguished translation of order two. Separate the sites that have a partner at this displacement from the sites that stand alone. This allows different signs in the three interactions between the two kinds of sites. A matrix with two rows and columns suffices.

## Verification

Run `python -B pair.py` in this directory with NumPy and SymPy, keeping the sibling directories `periods/` and `four/` in place. Allow 6 GB of free RAM. The files [single](single.txt), [cross](cross.txt) and [paired](paired.txt) use the compressed format in the period paper. The script checks the physical signs, transforms each entire array, compares all 134,217,728 matrices with a list of representatives and checks the determinants in unbounded integers.

## Discovery

The optimal dual test on 3a has unusually high overlap, about 0.699 relative to the origin, at a nonzero translation fixed under the stabilizer used in the search. Marking this translation was motivated by the successful antipodal mark in the [second-shell problem](../star/README.md). Optimization first used a second-order cone for each two-by-two matrix in the orbit table. Restricting the support to clearly nonzero entries and solving again improved numerical conditioning. Round the values at individual points in units of $2^{-52}$ and increase the diagonal by a small amount. The last step takes a binary search for the strongest integer coefficient at frequency zero for the resulting input. The verified inequalities are independent of these search choices.
