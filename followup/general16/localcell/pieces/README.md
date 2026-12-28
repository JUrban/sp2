# Joining pieces of a lattice

[Nine-page proof](pieces.pdf) · [LaTeX](pieces.tex) · [Original plan](plan.md) · [Contact recovery](../contacts/README.md)

**Theorem 1.** Take arbitrary subsets of arbitrary copies of the Barnes–Wall lattice of minimum distance two. Each copy can have a different position and orientation. If every pair of sites from different pieces is at squared distance at least **6.8**, the number density is at most $1/16$. For a periodic union equality forces Barnes–Wall. No lower bound on the number of contacts at any site is needed.

Equivalently, join sites at squared distances less than 6.8. Each component must be contained in some model lattice. This is still a structural restriction. It applies for example to mutually separated grains with arbitrary vacancies and with unrelated orientations. Using the covering radius alone would require a squared separation of twelve.

For any finite union with $n$ sites, enlarge every ball to radius $\sqrt3$. The volume of their union is at least

$$16n+\frac{0.59}{4320}b,$$

where $b$ is the total number of missing model contacts summed over the sites. In particular arbitrary other sites can be added to this finite test in an ambient packing. They can consume the surplus at a cost of sixteen per added site. In a periodic or large-window estimate this gives the sharp upper density bound whenever the exceptional number of sites is at most $0.59 b/(16\cdot4320)$, allowing a term negligible relative to the window volume.

## Where the volume comes from

At each point of space split its weight equally between the pieces present in a ball of squared radius 1.992. If there are two, each must have only one site present. If there are none, use the nearest actual site out to radius $\sqrt3$. The reference weights for one lattice piece give sixteen per site exactly. At a point with several model sites nearby there is a gain for vacancies. If a piece loses elsewhere to another piece, a positive fraction of a distribution of its lattice sites have to be absent. Paths of contacts bound these losses using the same count of vacancies. A second-moment calculation shows the gain exceeds the loss.

## Reproduce the arithmetic

From this directory run with assertions enabled.

~~~sh
python3 -ISB check.py
python3 -B audit.py
~~~

[check.py](check.py) uses standard Python integer and rational arithmetic. It checks the shell counts and lens volume series and prints the 55 intermediate bounds in [check.log](check.log). [audit.py](audit.py) uses the other coordinate description of the lattice, interval arithmetic with python-flint and a sine integral recurrence. It evaluates the sum without the last upward rounding on each empty-region estimate. [Output](audit.log). Both implementations give a surplus greater than 0.59835 before rounding down to 0.59.

The geometric proof is in the paper. Review in particular the averaging over contact paths, the distinction between counts in a piece and in the entire lattice, the two types of possible losses and the integral over the model cell. The earlier quadratic interpolation proposal in the [plan](plan.md) was unnecessary for this result and is still unproved.
