# Corners in the cost of moving two elastic rods

[32-page note](proof.pdf) · [Text](proof.md) · [Checks and scope](audit.md)

Section 4 states the open nonvanishing problem. Sections 1–6 give the force model, the one-sided derivative formulas and the exact corner set up to the start of the open range. Sections 7–12 give a sum rule, an electrical interpretation, two exceptional families and the profile of later jumps. Section 13 illustrates the remaining obstruction.

## Reproduction

Python 3.12.3 was used. The exact checker uses the standard library. The optional generator uses mpmath 1.3.0. The diagnostics and figures use NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2.

~~~sh
python -B verify.py
export OPENBLAS_NUM_THREADS=1
python -B moments.py
python -B currents.py
python -B profile.py
python -B plots.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

- [verify.py](verify.py) checks all 14 records in [strip.json](strip.json) and rejects four modified examples. The ratios are certified through ten decimal places in [verified.txt](verified.txt). Running [generate.py](generate.py) separately recreates and overwrites the certificate.
- [moments.py](moments.py) solves force minimization on rational time grids. [Binned results](moments.txt).
- [currents.py](currents.py) uses a grounded graph Laplacian on finite subgraphs for an independent comparison. [Network results](currents.txt).
- [profile.py](profile.py) compares quadrature of the limiting Fourier formula with a discretized convolution and estimates scaled ratios on later networks. [Comparisons](profile.txt).
- [plots.py](plots.py) produces [the cost plot](cost.pdf) and [the jump profile](profile.pdf).
- [Selected technical excerpts](development.jsonl) include exploratory calculations and later proof steps. Use the final scripts for the certificate format.

Only the integer residual check is required to validate the finite table of examples. The analytic assertions in the note require review of the arguments, independently of those numerical examples.
