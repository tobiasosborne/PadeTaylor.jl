# A spectral theory of universality

This is a self-contained research note with exploratory calculations. The PDF
contains the hypotheses, index conventions, argument and citations. No claim
of priority or computer-assisted proof is intended. All numerical checks are
independent of the PadeTaylor source tree.

## Reading the results

- `edge-poles.csv` compares the Airy operator eigenvalue calculation with
  direct contour integration of Painlevé II at three energy thresholds.
  `edge-curves.csv` supplies the six plotted branches on the finite window.
- `equal.csv` and `unequal.csv` contain the lattice results for three arcs
  of lengths in ratios 1 to 1 to 1 and 1 to 2 to 3, respectively.
  N is the total number of spins. W4 is the unnormalized four-copy overlap.
  R20, R30, R21 and R31 are the normalized (m,b) overlaps in the note.
  To recover the unnormalized 4m-copy overlap multiply R by W4 raised to m.
  The final columns give retained ranks and a sampled projection diagnostic.
- `alt-rank.csv` changes the projection settings on four equal-cut systems.
- `fits-equal.csv` and `fits-unequal.csv` vary the polynomial degree, number
  of largest sizes used, and the assumed exponent p in x = N^(-p).
  `fit-curve.csv` tabulates the displayed cubic from the six largest equal-cut
  sizes. `analysis.log` records predictions, held-out size checks and fitted
  common exponents. The continuum estimate is an extrapolation.
- `edge.py` and `ising.py` include checks that fail on disagreement. The
  complex-tensor contraction check is independent of the Ising chain.
  `covers.py` contains the exact parity sign decomposition.

## Reproduce

Use an extracted copy of this directory. The scripts write named outputs
in the current directory and overwrite any results with the same names.
The reference run used Linux x86-64, Python 3.12.3, NumPy 1.26.4,
SciPy 1.11.4 and mpmath 1.3.0. No external data or Julia packages are used.
If needed, install the versions in `requirements.txt` in a fresh environment.

```sh
export OPENBLAS_NUM_THREADS=3
python3 edge.py
python3 measure.py
python3 measure.py --full
python3 analyse.py
```

The default measurement command runs independent validations and small
chains only. The full command repeats them and generates the larger data.
It needs a few GB of working memory. Run times and last digits depend on
the BLAS implementation. There is no reason to form a full many-spin
wave function at the larger sizes. Only the small independent checks do so.

To rebuild the PDF, run the following command twice with a TeX Live
installation including newtx, sourcesanspro, tikz, pgfplots and booktabs.

```sh
pdflatex -interaction=nonstopmode -halt-on-error universality.tex
```

## Interpretation

The identity for a finite tensor uses the ordinary spin partial transpose.
The thermal limit also assumes the lattice-to-CFT matching and regulator
cancellations discussed in the PDF. The calculation does not test the entire
spectrum, arbitrary CFTs or the full inverse programme. A tiny change on
varying the numerical projection cannot bound uncertainty in a continuum
extrapolation. The raw series and sensitivity tables are included for that reason.
