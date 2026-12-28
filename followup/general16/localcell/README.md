# A smaller Voronoi cell in dimension sixteen

[Four-page proof](localcell.pdf) · [LaTeX](localcell.tex) · [Plan](plan.md) · [Sharp insertion radius](insert/README.md) · [Simultaneous assignment](together/README.md)

A periodic saturated packing of unit balls can have an individual Voronoi cell of volume **less than 15.9999922241** even with the two innermost Barnes–Wall shells intact. An explicit finite core has 127201 centers. There is also a necessary condition on any local neighbor weight $h$ supported below $\sqrt{12}$ that is to attain its maximum at Barnes–Wall. For all $r\ge1+\sqrt3$ it must satisfy $16 h(r)\le135 h(\sqrt8)$.

The proof is elementary. In particular it uses no classification of Voronoi cells, no approximations to solid angles and no numerical polytope volumes. The construction leaves open a volume bound on average. Large cells elsewhere could pay for the small one.

## Independent checks

The three shells of nonzero sites are specified by [coords.py](coords.py). It counts them in integer coordinates, rotates the second shell into the third up to scale, checks moments and gives a rational lower bound on the volume removed. The [pair checker](pairs.cc) takes the coordinate file and tests every one of the **8,089,856,400** unordered pairs by integer arithmetic in $\mathbb Q(\sqrt3)$. The shell labels 0, 1, 2 in the output denote $S,T,c_0W$, respectively. The 14,745,600 mixed contacts between the last two shells are an example of interactions relevant for an average.

From this directory use Python 3.10 or later, GCC with OpenMP and a temporary directory.

~~~sh
tmp=$(mktemp -d)
python -B coords.py "$tmp/points" > "$tmp/coords.log"
diff -u coords.log "$tmp/coords.log"
g++ -std=c++17 -O3 -march=native -fopenmp pairs.cc -o "$tmp/pairs"
OMP_NUM_THREADS=8 "$tmp/pairs" "$tmp/points" > "$tmp/pairs.log"
diff -u pairs.log "$tmp/pairs.log"
~~~

The logs [coords](coords.log) and [pairs](pairs.log) check the core construction. The fourth and fifth shell weight comparison is proved directly in Section 5. No computer calculation is needed for either theorem.
