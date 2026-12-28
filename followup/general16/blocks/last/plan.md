# The exceptional partition into blocks of lengths four, four and eight

The [earlier result](../README.md) leaves this case open. The alphabet of each block is two copies of the binary cube. Its cost is Hamming distance in one copy or a quarter of the block length between copies. Total cost adds. A code is a set of words with total cost at least four on distinct pairs.

## Search on December 28

* The pair program gives about 4194.57. The [known example](search/known.py) has size 4096. Replacing the order of the bit coordinates in one of its two sectors gives examples which are not lattices.
* At a fixed occupied origin, let $p(s,t,u)$ be the conditional probability of occupancy at a further pair with types $s,t$ from the origin and mutual type $u$. Use a uniform random isometry from the product of the wreath products. The conditional occupancy at just one point of type $u$ is $x(u)$. The matrices with entries $p$ and $x(u)-p$ are positive semidefinite by conditioning on the origin being occupied or vacant. The three types can be permuted. A normalized tensor transformation in [scheme.py](search/scheme.py) puts the matrices into blocks of order at most 360. Neither the completeness of the transformation nor an exact evaluation of the optimizer is needed for a proof by test matrices.
* [drl.py](search/drl.py) uses a projection method with different scales for the two matrices. [known.log](search/known.log) records the check on a 4096-site construction. [repair.py](search/repair.py) tests a set of dual matrices, using the fixed-size identities on the conditional triple counts together with the pair Fourier inequalities. Some trials now give a numerical contradiction at 4097, needing a separate integer check.
* The equality target suggests a stronger test. At size 4096, try to prove that the average number of other sites at odd cost is below a small constant. Record each site's three fractional parts and three block parities as a vector over the binary field. Odd cost is a quadratic function of the label difference. The sites which see only even costs should then occupy several labels, forcing the differences into a lower-dimensional space. Test the pair inequalities again on this restricted set.

All files here are exploratory at this stage. The numerical estimates do not prove bounds.
