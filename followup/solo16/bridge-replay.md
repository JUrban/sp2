# Verifying the lattice theorem beyond 16/3

Read [bridge.pdf](bridge.pdf). Its appendix contains all four joint test lists and the even-lattice list. The argument concerns lattices with nonzero squared lengths equal to 4 or **strictly greater** than 16/3. It proves that the covolume is at least 16, with equality only at Barnes–Wall up to isometry. It leaves unrestricted optimality open.

From this directory use ordinary Python 3.9+ with assertions enabled. All arithmetic in these checks uses standard-library integers and fractions.

~~~sh
python -B bridge_check.py
python -B bridge_graph.py
python -B angle_fourier.py
~~~

The first program checks the four sets of coefficients in bridge.json on the full infinite rays and continuous intervals. The second covers the comparisons in the graph and rounding steps. The third includes the final even-lattice test as well as a separate contact certificate from the earlier work. The paper states the mathematical steps joining these checks together. The programs do not formally check the proof.

For independent verification of the Fourier and interval bounds install SymPy and python-flint. Run the two commands below.

~~~sh
python -B bridge_cross.py
python -B even_cross.py --paper
~~~

The alternate implementation uses a Laguerre recurrence, Sturm root counts, and interval Taylor expansions centered on subintervals. The even-lattice verifier with the paper option reads the same even list from certificate16.py. The independent computation covers the numerical tests, and independent mathematical review would be valuable.

The PDF can be rebuilt with two or three runs of pdflatex on bridge.tex. The coefficient lists are embedded in the source.

## Discovery

The numerical search requires NumPy and SciPy. It proposes one set of coefficients per run. It is unnecessary for verification. The JSON inputs to the primary checker use the four names below as keys and the corresponding proposals as values.

~~~sh
for mode in lines energy defects excess
do
    python -B bridge_search.py "proposed-$mode.json" "$mode" --degree 49
done
~~~

The initial sampling missed a narrow angular violation near 1.332. Refining with clustered nodes fixed it. The exact verifiers test entire intervals and need no mesh information.
