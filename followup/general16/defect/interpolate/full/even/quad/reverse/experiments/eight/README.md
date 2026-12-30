# What if every cap is saturated?

06:42 UTC. Explorations. On one contact sphere in the complementary bands suppose every vertex has eight incident long chords. All the products on them must then be $-3$. For fixed $u$ let the endpoints be $v_i$. The eight vectors $e_i=u+v_i$ are orthogonal with squared norm two and sum $2u$. In particular the matrix of the graph of long chords acts on each coordinate of the points by $-6$.

For a further vector $z$ in the star write $t=u\cdot z$ and $t_i=v_i\cdot z$. Then
\[
           \sum_i t_i=-6t,\qquad \sum_i t_i^2\le 8+4t^2.
\]
Use the possible unordered tuples on the integer squared distance grid as local distributions, and require that on changing ends of an oriented long chord the two-point distribution of $t,t_i$ be reversed. In the stronger test impose the same tuple counts on the appropriate rows of the spherical three-point SDP, with equality of all triangle counts under permutations. This forces the individual projections at eight-member caps to be realizable on the chosen grid, with their multiplicities. It does not impose simultaneous realizability across distinct caps.

The LP in [eight.py](eight.py) reaches about 4553 on the integer grid. Even at $n=4510$, adding the [SDP tests](eight_sdp.py) returns numerical solutions, all with accuracy warnings. Both in this experiment and in the LP nearly all the weight on nonintegral products can lie at $+1/2$. This gives the next test. In the case with only $+1/2$, the graph of odd pairs in the [binary calculation](../../rank/README.md) has the property that every complete bipartite subgraph has constant cross products. The affine direction spaces on its two sides are orthogonal.

One further observation concerns two consecutive caps about $u,v$ with $u\cdot v=-3$. Compare the frames of $u$ and the negatives of the frame vectors of $v$. Remove the common axis $u+v$. The remaining $7$ by $7$ matrix of products has row and column sums two and operator norm at most two. The entries are $-1-t$ with $t$ a product between the other cap endpoints. An entry $b$ satisfies $b^2+(2-b)^2/6\le4$, hence $b\ge-10/7$. Thus no $t=1/2$ occurs even at distance three in the graph of long chords. With that as the only possible fractional value, [frames.py](frames.py) enumerates transition matrices up to permutations, after removing each row and column containing a two (its other entries are zero). The code uses floating-point eigenvalue tests. This is a diagnostic.

Run here with NumPy, SciPy, CVXPY and Clarabel, using one BLAS thread.

~~~sh
python eight.py
python frames.py
for n in 4330 4510; do
  for k in 0 1; do
    python eight_sdp.py "$n" "$k" 10
  done
done
~~~

See [LP output](tuples.log) and [frame counts](frames.log). For the SDP use the logs named by the target size and a bit for allowing squared chord length eleven, for example [4510 with both fractions](a4510.1.log). These computations give neither examples nor proofs of impossibility.
