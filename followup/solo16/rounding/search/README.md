# Replaying the weighted searches

Use a writable copy of the archive. From this directory the four searches and the shift calculation can be run with

~~~sh
bash replay.sh
PYTHONPATH=$(cd ../.. && pwd) python -B remake_shift.py
cmp remade-shift.json ../shift.json
~~~

The cyclic optimizer needs the software in [the earlier search guide](../../cyclic/search/README.md) and uses the same floating-point maximum finder. The shifted calculation uses SciPy's HiGHS linear programming solver. The search script accepts individual test numbers. In order 1, 3, 6, 9 they produce n, r, z and e. The first three suffice for the shorter version of the argument.

Each grid contains a starting set of points in the univariate and pair tests. These came from numerical fits on the same kind of problem with the ramp endpoint at 1.19. Each solution gives the final floating-point coefficients. The script re-exports these to the integer file and solves the optimization again from the starting points. Both methods reproduced the four files exactly in the development environment. The shift calculation also gave an exact file match. The solver searches are hardware and library dependent. Only the exact certificate check is used in the proof.

The other three univariate lists are the earlier records in characters/index2.json, characters/index3.json and even.json. They are used directly, with exact comparisons checked afresh.
