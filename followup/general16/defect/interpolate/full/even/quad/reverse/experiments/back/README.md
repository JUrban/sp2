# Can the shared-contact test close by ordinary moment bounds?

05:53 UTC. It seems unlikely on its own. Run a sampled version of the [earlier four-center relaxation](../../../../../../../../../solo16/four/edge_moments.py) with allowed squared distances $4,[6,8],[10,12],\ldots$. The objective counts the number of ordered contacts plus the values of $G_C$ on ordered noncontacts through a small cutoff, normalized by 4320. Use the even polynomial cap bound from [shared contacts](../../pay/README.md) and a spherical degree-three bound on the number of shared contacts of pairs in $(6,8)$.

In the full repository run the following from here, using one BLAS thread, NumPy, SciPy, mpmath, CVXPY and Clarabel. No other local modules on the search path are needed.

~~~sh
python back.py 7 1 17 7 1 -1 1
python back.py 7 1 17 7 1 0 1
python back.py 7 1 17 7 1 1 1
python back.py 8 1 17 6 1 -1 1
python back.py 8 2 17 -1 1 1 1
~~~

The three tests at cutoff seven, on the integer grid, report objectives between 1.039 and 1.042. The first puts about 50 shared contacts at pairs of squared distance seven, with mean cap size just under eight on the contact sphere. All three are well above the target. At cutoff eight the finer mesh with the edge constraints disabled reaches about 1.064, with almost all the fractional weight at squared distance 6.5 and roughly 86 shared contacts there. These are exploratory optima of finite programs. No dual or primal was certified and the relaxation neither proves a packing bound nor produces an example. The grid signs are simpler than the full continuous problem. In particular at the first resolution every fractional inner product in a star belongs to $\{1/2,-3/2,-7/2\}$, all equal modulo two. This suggests an arithmetic test of the star itself.
