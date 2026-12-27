# Center and midpoint search

[Criterion and derivation](criterion.md) · [Search](gapfit.py) · [Normal equations](soclin.py) · [Scan](gapscan.cc) and [refinement at small radii](gapsep.py). The script adds a matrix Fourier test to the old angular kernels. It uses Lorentz cones of dimension three for sampled values of the matrix positivity condition. The scan is only a way of suggesting additional constraints.

## Initial tests

Here $T=1.61$, $R$ is the upper cutoff on the marked edges, $k$ the Gaussian parameter for the midpoint field, $d_B,d_C$ the degrees and $l$ the power of the edge weight. Use the relaxed sign cutoff with $\epsilon=.05$, the tangent $m=3655$, $\rho=3.53665$ and the degree-77 center polynomial. For this value of $\rho$ the score must be less than **0.0224549206349206** for the test to be useful. Every trial below misses. The ordinary center-only [radial replacement](../radial/README.md) already does better than the fits here.

| $R$ | $k$ | $d_B$ | $d_C$ | $l$ | Final sampled objective |
|---:|---:|---:|---:|---:|---:|
| 1.020 | 10 | 43 | 43 | 2 | 0.022455184906 |
| 1.045 | 12 | 49 | 49 | 2 | 0.022455195393 |
| 1.080 | 8 | 45 | 45 | 2 | 0.022455205763 |
| 1.110 | 10 | 43 | 43 | 2 | 0.022455201828 |
| 1.200 | 12 | 47 | 47 | 2 | 0.022455198167 |
| 1.280 | 8 | 43 | 43 | 2 | 0.022455210301 |
| 1.100 | 16 | 41 | 43 | 2 | 0.022455190004 |
| 1.055 | 8 | 43 | 43 | 1 | 0.022455204706 |
| 1.150 | 7 | 47 | 47 | 3 | 0.022455213895 |

A diagnostic on the dual variables of an earlier model looked promising, especially for $R$ near 1. In that calculation the distribution of triangles is fixed and need not even have the right incidences on extremely narrow annuli. On reoptimizing, the new Fourier coefficients usually shrink considerably. Other choices could still help, in particular marks that retain the directions of the edges.

## Repeating a test

Use the [earlier numerical dependencies](../../solo16/universal/README.md). From this directory one can build everything in a temporary directory.

~~~sh
p=$(cd ../../solo16 && pwd)
s=$p/universal/search
v=$(mktemp -d)
cp "$s"/{weightcap.py,general.py,global.cc,weight.cc,weightkink.py,blkcvx.py,gpeaks.py} ./*.py gapscan.cc "$v"
cd "$v"
export PYTHONPATH=$p OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
g++ -O3 -march=native -ffast-math -fPIC -shared gapscan.cc -o gapscan.so
INIT=$p/universal/weighted9/fit EPS=.008 SUB=15 CULL=900 DENSE=32 ABS=2.e-7 IT=18 \
    python -B gapfit.py 1.02 10 43 43 try
~~~

Change the four numerical arguments and set `POW` as in the table for the other rows. A single iteration from the saved initial grid reproduced the first numerical result on the development machine. With a different environment floating-point effects may change which cuts are added.
