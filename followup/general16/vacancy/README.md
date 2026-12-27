# Vacancies in ambient lattices in dimension sixteen

This folder contains the arithmetic for a local volume comparison in either $D_{16}^+$ or $E_8\oplus E_8$. A set of packing centers occupies a subset of the lattice, with squared separation at least four. A vacant lattice site may have $k$ occupied root neighbors. At $1\le k<32$ the part of its unit-volume Voronoi cell within distance $\sqrt3$ of those neighbors has volume strictly above $k/32+1/100$ even after removing unit balls of any additional centers of the packing in the lattice.

## Checks

From this directory use Python 3 and a C++17 compiler with unsigned 128-bit integer support. The Python scripts need only the standard library and require assertions enabled.

~~~sh
python3 check.py
python3 independent.py
~~~

[check.py](check.py) runs [tail.cc](tail.cc) with 64 bins per coordinate and checks the Gaussian comparison, modular projections and vacancy margins by rational arithmetic. The C++ program counts complete and partial **ordered** bin tuples of sizes up to sixteen. All terms are nonnegative and total counts for any number of assigned positions are at most $64^{16}=2^{96}$. The largest row index for either cost is $19\cdot64$. The [other implementation](independent.py) computes the same two probability inequalities on a 72-bin grid. It rounds each coordinate cost separately, chooses labels in the opposite order and uses coefficients stored as digits of arbitrary-precision integers. It makes no calls to the first program. These calculations are internal checks of the numerical steps, and the geometric reductions require proof separately. See [check.log](check.log) and [independent.log](independent.log).
