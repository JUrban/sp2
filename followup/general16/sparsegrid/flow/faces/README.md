# Which contacts can account for an excess?

[Six-page proof](faces.pdf) · [LaTeX](faces.tex) · [Plan](plan.md) · [Companion proof](../flow.pdf)

Let $L$ be the integer lifts of the extended Hamming code of length sixteen and take any $X\subset L$ with squared separation eight. Divide coordinates by $\sqrt2$ to obtain unit ball packings. The new sharp bounds require no periods.

* [Theorem 1](faces.pdf#page=1) gives **1152 out of 2048** parity words on which arbitrary occupation is allowed with upper number density $1/16$ in unit ball coordinates. The list includes all 928 in the earlier result. Page 2 gives $4^7$ choices for a fixed direction, before translating.
* [Theorem 3](faces.pdf#page=2) gives the bound allowing **all** parity words if certain contacts are absent or have zero density. There are 120 choices of the test. For a fixed test the exceptional pair must use complementary nonconstant derivatives of the parity words and opposite values of one binary sum. Every violating pair in the proof is a contact.
* [Equation (5.1)](faces.pdf#page=5) uses the sum over all tests. It bounds possible excess in terms of just three types of contacts. We have no proof of a compensating loss for arbitrary populations of these contacts, and the general problem on $L$ is open.

## Verification

Run the [companion checks](../README.md) once for the case where a pair of indices is omitted. For the two additional orientations, from this directory on Linux with GCC, Python 3.10+ and NumPy, run

~~~sh
g++ -std=c++20 -O3 -march=native cases.cc -o /tmp/planes
seq 0 36 | xargs -P 6 -n 1 /tmp/planes | sort -n > /tmp/planes.log
diff -u check.log /tmp/planes.log
gcc -std=c17 -O3 -march=native ../link/clique.c -o /tmp/candidate
python3 -B audit.py /tmp/candidate 6
python3 -ISB test.py
~~~

Running the first check with no arguments uses one thread and prints all cases and then the total. The [first log](check.log) gives the job, orientation, two supports, opposed signs, least product, candidate count and recursive calls. The [second check](audit.py) chooses different representatives. Its [log](audit.log) agrees on every group size and the multiset of candidate counts. Its graph search is the [C program](../link/clique.c) also used in the companion audit. The [arithmetic checks](test.py) verify the parity counts, contacts, multiplicities and a 32-point obstruction to the unconditional local bound. Compare the [log](test.log).
