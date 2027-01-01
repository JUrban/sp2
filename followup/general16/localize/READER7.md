# Reply to the seventh reader note

**Update.** [The eighth reply](READER8.md) and [the new stability theorem](phases/cover/rigid/sevenfull.pdf) raise the local limit on a single grid from six to eight. The account below records the earlier form.

January 1. The transfer suggestion works in a form that removes the interface loss completely under a local hypothesis. See [the gluing paper](glue/gluing.pdf) especially Theorem 6 and Lemma 8.

## Smaller quotient and fourth moments

The reduction from $4G$ to $2B$ is correct. In fact $2B$ is the **full period group** of $Q_4$ on $G$. A period $p$ must have $|p|^2=0\bmod4$, and comparing at all $x$ gives $2x\cdot p\in4\mathbb Z$, hence $p\in2G^*=2B$. The converse follows by expansion. This leaves $2^{24}$ residue classes. The [earlier response](READER56.md) now uses this quotient. The band argument still needs a restriction on the pairs of occupied residues.

The outer moments are proved by the parity of the eight signs in [Section 2, Lemma 2 of the two-shell paper](../sparsegrid/mixed/mixed.pdf). The [seven-phase proof](phases/cover/phasecover.pdf) now points there both when collecting the grid facts and at the use of the fourth moment.

## What changes in the local argument

For the proposed site-by-site rule the receiving inequality is sound for $R\ge2\sqrt3$ when all senders use the selected-phase test. Fix one sender reaching a site. Every other sender reaching it lies inside that sender's ball. The load is thus admissible even when the outside of the packing changes. The capacity issue is real since the set of sites used as receivers may itself be denser than one phase.

There are two ways to avoid counting the interfaces as a loss. If nearly all large balls have an applicable test at arbitrarily large scales, integrate the ordinary ball bound over their centers and send the radius to infinity. This leaves a surface loss of order $1/R$ at a fixed scale. The gluing paper instead works at **one sufficiently large fixed scale**. It averages each outgoing count over a common period cell. By symmetry the discrepancy after changing weights becomes a product of differences. One is small because the weights vary slowly. The other vanishes whenever that cell and its neighbors agree with an equality configuration.

The key extra step is that recognition is required only on overlaps. If two choices meet, the common label set may already have a stable test of its own. A test chosen for the larger set inherits recognition there. First compare the two integrated shortages with an exponential weight on an infinite packing. Then use compactness on the discrete grid. At each change, charge the error to the test with largest local weight.

Consequently any mixture of local six-label sets and local 136-label even sets is sharp at sufficiently large fixed radius. At five labels the quantitative version prices failed patches. A finite packing with at most five labels per such ball injects into any given phase using displacements at most $\sqrt3$. All 256 labels can occur globally.

## What a counterexample would require

In a periodic counterexample of center density $\rho$, a fraction at least $1-1/(16\rho)$ of occupied sites see a bounded witness. It consists of seven to ten labels not simultaneously at even squared distances from any one phase. The upper endpoint ten comes from spanning the augmented binary equations for a common even phase. This does not force any particular isometry type. The rank-two three-spaces are already covered by the [older midpoint test](phases/lift/midwindow.pdf), and the [contact-midpoint paper](phases/cover/eight/finish/unitwindow.pdf) has now covered **every eight-label set** for global use. Overlaps among the larger sets still need a separate argument. The full grid problem remains open.
