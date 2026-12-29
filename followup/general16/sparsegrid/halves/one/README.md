# One forbidden distance on the reciprocal Barnes–Wall grid

[Ten-page proof](one.pdf) · [Source](one.tex) · [Plan](plan.md) · [Exact check](check.cpp) · [Log](check.log)

**Theorem.** Unit balls with centers on the reciprocal of the minimum-length-two Barnes–Wall lattice have upper number density at most $1/16$ if no two centers are at squared distance five. There is no periodicity assumption. Barnes–Wall itself attains the bound. The [earlier result](../README.md) also excluded squared distance seven in certain neighborhoods. The present theorem allows it everywhere. The full reciprocal grid without this last exclusion at five is open here, as is the unrestricted packing problem.

The [new signed axis count](../axis/README.md) removes the restriction on distances among the outer points. It reduces the maximum charge in the finite version below to 102. Both verifications remain available.

* [Page 2](one.pdf#page=2) gives the finite-window version with a price of 438 per pair at squared distance five, in units of 131072 per site. In particular a vanishing density of such pairs suffices.
* [Pages 3–4](one.pdf#page=3) put the last exceptional family in two blocks of eight coordinates. Assign each outer point to the block where its squared projection norm is two. In each block the count of these outer points plus sixteen per inner point is at most 256. The other projection has unit length, limiting multiplicity to two.
* [Pages 5–7](one.pdf#page=5) bound both the signed first moments and a count of negative products using the same loss in a capacity inequality. The [preliminary four-root calculation](../rank4/notes.md) suggested these extra rows. That certificate is superseded and is independent of this replay.
* [Pages 7–10](one.pdf#page=7) reduce the cases to 2086 certificates, with 60228 positive integer multipliers in total. The only required inputs besides the verifier are the [matrices](frames.txt), [seven bases](bases.txt) and [compressed records](witness.xz).

Run from this directory with a C++20 compiler and xz.

```bash
set -eo pipefail
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Werror check.cpp -o /tmp/projected16
xz -dc witness.xz | /tmp/projected16 | diff - check.log
```

The same run passed with `-D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all`. The digest of the decompressed bytes is SHA-256 `af3b72c32b56ec96d0a5ea2057ba55b08f0ce2ff8f256ae62cb2128cd0c9db1b`.

[Optional refit](find.py) uses SciPy and NumPy to regenerate multipliers from the root lists in the records. It reads no saved multipliers into the optimizer. Different solver versions can choose different multipliers. To test a refit, run

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B find.py > /tmp/projected16.txt
/tmp/projected16 < /tmp/projected16.txt
```
