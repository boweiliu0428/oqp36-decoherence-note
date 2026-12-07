# Tensor powers force strong positivity of decoherence functionals

[Read the note (PDF)](oqp36-note.pdf) · [LaTeX source](oqp36-note.tex)

Bowei Liu. First draft November 29, 2026. Revised December 7, 2026.

In a finite joint measurement framework, a decoherence functional with a negative eigenvalue assigns negative weight to some event in a finite tensor power. The proof combines the self-composition lemma of Dowker and Wilkes with the diagonalization argument of Boës and Navascués. Zayn Blore independently reached the same conclusion around the same time and formalized it in Lean. [Blore’s Lean proof](https://github.com/zblore/oqp36-lean) · [Palomar verification record](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-03-000053).

The note gives a two-binary-experiment example for which every one-copy event has nonnegative weight. It derives the exact two-copy minimum of **−3/2** and exhibits a two-history event of weight **−15/128** in four copies.

## Reproduce the example

Run `python3 check_example.py` with Python 3.10 or later. It uses the standard library, represents each entry of the scaled matrix by two integers, and checks all 65,536 two-copy events. For the separate seeded numerical test, run `python3 check_random.py` with NumPy and SciPy installed.

The finite statement to formalize for this example is that every two-copy event has weight at least −3/2, with equality for the eight histories of even total bit parity. The final section of the PDF gives a proof by four independent blocks.

AI tools assisted with drafting and computational checks.
