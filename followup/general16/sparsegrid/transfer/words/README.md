# Counting a pair from more than one site

[Research draft](words.pdf) · [TeX](words.tex) · [Original plan](plan.md) · [Earlier transfer proof](../transfer.pdf)

Let $P$ and $Y$ be the occupied sites at squared distances two and three from a site of the reciprocal Barnes–Wall grid. Let $a$ count unordered pairs within $P$ at squared distance five and $b$ count pairs across the shells at squared distance five or seven. The sharp transfer inequality is
$$
                 16|P|+|Y|-a+b/32\le512.
$$

* [Theorem 1](words.pdf#page=1) proves it for **at most two inner points** if the outer points have even squared distances to each other. No restrictions beyond separation are needed on the distances involving the inner points. The outer points can come from eight different cosets. Two inner points are already enough to exceed 512 before the correction.
* [The block argument](words.pdf#page=4) is for arbitrary numbers of full half words and integer roots crossing the two blocks. It includes every case with even squared distances involving the outer points and outer labels of affine dimension three. The two restrictions on repeated words, coming from both the word and its signed axis, give exactly the right allowance for shared exclusions.
* [The word argument](words.pdf#page=6) covers arbitrary half roots in this block system if all squared distances involving an outer point are even. For this part one must account for three or more marks demanding the two places at a word. An auxiliary label fixes a common coordinate on the other block.
* [Corollary 2](words.pdf#page=2) gives sharp density if the local cases apply at every site, allowing exceptions of zero density. The general upper bound on this grid is open.

## Verification

Run the following commands in this directory with C++20 and xz.

~~~bash
bash replay.sh
SANITIZE=1 bash replay.sh
~~~

Both replays compare with [check.log](check.log). The [integer program](check.cpp) reduces a split half root and a possible second root to 23 cases. It evaluates [the tables](prices.xz) by 213 weighted clique searches. The proof and table format are on [pages 8–10](words.pdf#page=8).

## Optional numerical search

The [refit](refit.py) optimizes the prices by linear programming. Start with cliques from affine partitions, then generate violated inequalities by the [floating-point clique routine](cw.cpp). This needs NumPy and SciPy. It is separate from the proof. A fresh run regenerated the exact tables in this environment. A different optimizer version may return other prices. Recheck all prices in integer arithmetic before use.

~~~bash
tmp=$(mktemp -d)
cp refit.py cw.cpp check.cpp "$tmp/"
cd "$tmp"
g++ -std=c++20 -O3 -march=native -shared -fPIC cw.cpp -o cw.so
g++ -std=c++20 -O3 -march=native check.cpp -o check
OPENBLAS_NUM_THREADS=1 python3 -B refit.py > prices
./check < prices
~~~
