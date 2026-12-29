# Can the contact count pay for the next shell?

Exploratory computations from 29 December 2026. **No bounds or obstructions are certified here.** Some semidefinite solves terminate with a precision warning. The [proved 4320 ceiling](../contacts.pdf) is independent of this folder.

Let $G=L^*$ and count neighbors at squared distance $j$ by $n_j$. In the finite model with periods $4G$, consider the target inequality
$$
     \mathrm{mean}(n_4+n_5/16)\le 4320.
$$
The Fourier trial in [fourtest.py](fourtest.py) suggests this would suffice for the sharp density bound. Normalize the physical test function to sum to one on each coset of $L$. Its proposed coefficients on the shells of squared lengths 0, 2, 3, 4 and 5 are
$$
   1-t,\quad (1-8t/9)/32,\quad (1-b)/512,\quad t/4320,\quad b/18432
$$
with $t=25/32$ and $b=5/24$. This gives the proposed relative weight $1/16$ for the last shell. The 60-orbit calculation reaches 256, compared with about 247.44 when the test can use only the ceiling on $n_4$. This is a finite Fourier experiment. The infinite grid would require all characters.

The other experiments ask whether positivity around one center forces such a count. The three orbits at squared lengths four and five have sizes 4320, 518400, 2211840. We used 698 orbits on ordered pairs, with simultaneous symmetry reduction of the positivity constraints. [model.py](model.py) and [globalmodel.py](globalmodel.py) try coefficient $1/12$. The latter uses additional triangle identifications. It still returns about 4557 with local caps, above 4320. For the finite group, [test4.py](test4.py) instead maximizes density, mixing the three local orbits with the finite Fourier constraints and testing positivity also at an unoccupied root. The last two ratios to target are about 1.0300 and 1.0283. Even enforcing saturation of all the local caps in the last trial, the candidate still has about 2508 neighbors on the fifth shell.

Reproduce with NumPy, SciPy, SymPy, CVXPY, Clarabel and GCC with OpenMP. Run [replay.sh](replay.sh) by its absolute path from an empty scratch directory. The script imports the [earlier orbit generators](../../transfer/search/) and the [finite group code](../../four/). See [sample output](trial.log). Subsequent work should first check whether a real star behaves this way, and look for the extra restrictions imposed by a star at a nearby center.
