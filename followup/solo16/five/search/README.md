# How the integers were found

The proofs need only the JSON files and exact verifiers. These optional floating-point searches use the software of ../../kissing/search, together with the adjacent even_probe.py, bridge_search.py and bridge.json two directories above. From this directory use

~~~sh
export PYTHONPATH="$(cd ../.. && pwd):$(cd ../../kissing/search && pwd)"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
(cd ../../kissing/search && g++ -std=c++20 -O3 -march=native -ffast-math -fPIC -shared kd_fast.cc -o kd_fast.so)
g++ -std=c++20 -O3 -march=native -ffast-math -fPIC -shared kdj_fast.cc -o kdj_fast.so
python -B gen_probe.py 90
cmp coef90/gen15.json ../generate.json
IT=4 python -B kdj5.py 5 1100 2100 3 8 7 no near.npz
IT=14 POWER=6 python -B kdj5.py 5 2101 2160 4 10 8 cost far.npz
python -B kdjget.py near.npz far.npz remake.json
cmp remake.json ../joint.json
python -B ../angles.py remake.json
python -B ../radial.py remake.json
~~~

Both sampled solutions are saved as js6.npz and jt8mid.npz, respectively. They can be used in place of near.npz and far.npz in the conversion command. On the machine used for this work the full search reproduced the same joint.json byte for byte. Answers may differ on other systems. The solver warns of possible inaccuracy. An early version of the second record missed a narrow peak near 1.496 at multiplicity 35. The conversion compensates with extra margins in U, lambda and rho, which the exact checks test from scratch.

The SDP searches for the five angular matrices, the scalar harmonic coefficients, the pair costs, and a nonnegative combination of four radial functions suggested by an earlier theorem with a larger gap. The radial functions are normalized by their value on the shortest shell. Each iteration adds local maxima that come close to violating the sampled inequalities and occasionally drops inactive rows. Tagged arguments of absolute value 2 in the optimizer stand for contacts. The polynomial on untagged arguments uses half the inner product in the angular kernel, and the full absolute inner product in the radial tests. In the pair sample, the last column picks the side of the discontinuity at one.
