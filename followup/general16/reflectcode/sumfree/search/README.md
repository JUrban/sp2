# Searching for the triangle-free lattice inequality

Use NumPy, SciPy, CVXPY and CVXOPT, plus a C++ compiler. Run in this directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../../../../solo16:../../../../solo16/translates/search
g++ -ffast-math -O3 -march=native -fPIC -shared more.cc -o more.so
INIT=wh6 DENSE=51 REFINE=13 IT=18 ST=1.8e-6 TP=5.e-9 TR=1.7e-7 AB=2.e-7 python -Bu more.py .25 1.5 6 4 6 49 20 4 wr6 >wr6.log 2>&1
python -B export.py wr6.npz second.json
cmp ../cover.json second.json
~~~

The first two parameters after the filename are $1/4,3/2$, the endpoints of the input range for squared length divided by four. They are followed by the two radial basis sizes, half angular degree, Laguerre degree, Gaussian parameter, initial mesh size and output prefix. The initial sampling locations in [wh6.npz](wh6.npz) were collected in exploratory runs. Only these grids are read by this command. Every iteration solves a semidefinite program and adds sampled violations for the fourteen types of inequalities plus the extra triangle region. The [log](wr6.log) reports the estimate of covolume and the worst errors.

The C++ evaluator and the optimization code are used only for discovery. A fresh search here gave the same integers from the same grids. Optimizer results may differ on other systems. Verification starts with [the integers](../cover.json) and needs neither compiler nor optimization software.
