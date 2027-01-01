# Can missing contacts carry the new ones?

This is a test of the [contact proof on the reciprocal grid](../../../sparsegrid/kiss/README.md) on $M=(E_8\oplus E_8)/\sqrt2$. Take the extended Hamming construction $L\subset M$ from the [outer-shell census](../README.md) and its 4320 contacts at the origin. Test the other candidates $q\in M$ with $|q|^2=4$. Each $p\in L$ with $|p|^2=4$ and $0<|q-p|^2<4$ becomes unavailable. Put weights $29,8,1$ on such incidences at squared separations $1,2,3$.

The [enumeration](anchor.log) gives weight at least 64 for every external contact. There are exactly 7926240 contact candidates in the grid, of which 4320 are original contacts. After the shell sizes the columns are the smaller of the two squared norms of the blocks of $q$, then the three populations through squared radius three in $q+L$, then the number of unavailable contacts at each separation, the number of these lying in just one coordinate block, the total weight and the multiplicity. For the enumeration one only needs vectors $v$ through squared length three in $q+L$. The test for $q-v$ to be an original contact is $2q\cdot v=|v|^2$.

**A single missing position can be charged more than 64.** The [other test](test.log) gives one such position $p$ followed by eight displacements $v_i$ giving a charge of eight each and one more giving a unit charge. Divide the printed coordinates by two. They belong to the two scaled E8 factors in the half-position description. The eight are perpendicular and have squared length two. The last has squared length three and product at most one half with every one of the eight. Adding the nine displacements to $p$ therefore gives a permissible contact set. All nine contacts lie on the two mixed shells with both squared block lengths two. This rules out this particular pointwise bound, leaving open transfers between missing positions.

From this directory with a C++20 compiler, run

~~~sh
for f in anchor test
do
  g++ -std=c++20 -O3 -march=native "$f.cc" -o "/tmp/d16-$f"
  "/tmp/d16-$f" | diff -u "$f.log" -
done
~~~
