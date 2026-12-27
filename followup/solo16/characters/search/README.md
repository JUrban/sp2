# Replaying the 4.85 search

The certificate checks require none of the files in this directory. This is the numerical search behind the two coupled records. The environment and dependencies are the same as in ../../five/search. Run in this directory.

~~~sh
python -B export.py lower.npz upper.npz remake.json 6e-10,1.1e-6,1.e-7 4.e-10,4.e-7,1.e-7
cmp remake.json ../joint.json
python -B ../angles.py remake.json
python -B ../radial.py remake.json
~~~

For a fresh optimization use

~~~sh
top=$(cd ../.. && pwd)
export PYTHONPATH="$top:$top/five/search:$top/kissing/search"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
(cd ../../kissing/search && g++ -std=c++20 -O3 -march=native -ffast-math -fPIC -shared kd_fast.cc -o kd_fast.so)
(cd ../../five/search && g++ -std=c++20 -O3 -march=native -ffast-math -fPIC -shared kdj_fast.cc -o kdj_fast.so)
export IT=15 POWER=6 XI=1 PRICE=10 GUARD=2.e-7
IT=16 python -B coupled.py 4.85 1100 2020 4 10 8 no la.npz
python -B coupled.py 4.85 2021 2160 4 10 8 cost ha.npz
python -B export.py la.npz ha.npz from_search.json 6e-10,1.1e-6,1.e-7 4.e-10,4.e-7,1.e-7
python -B ../angles.py from_search.json
python -B ../radial.py from_search.json
~~~

The search starts with the 58 columns of pool.npy. The first four are normalized earlier tests. The others are radial proposals from exploratory runs on cutoffs between 4.85 and 4.99. Each column has 50 coefficients in the normalized Laguerre basis. During the search a linear program generates additional columns, using the dual weights of the sampled angular and radial problem. Floating-point solver output can depend on hardware and numerical libraries. It does not enter the proof. Only the final rounded linear combination needs to satisfy the ray signs. The extra three numbers for each record in export.py give the angular margin, pair margin and allowance margin respectively.

For the two generation certificates, use the gen_probe.py script in ../../five/search with arguments 95 and 65, changing the covolume parameter D to $158/5$ and $237/5$ respectively, or keep the original $159/5$ and $477/10$ as used in the search. Use degree 31. The verification applies the slightly smaller covolumes in either case.
