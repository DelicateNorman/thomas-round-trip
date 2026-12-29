# Maximizing Thomas rotation on a round trip

[26-page note](proof.pdf) · [Source](proof.md) · [Checks and limitations](audit.md) · [Selected technical records](development.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

The open question concerns uniqueness up to rotation for every prescribed proper duration. Section 1 defines the accumulated signed angle. Sections 2–4 give necessary conditions and an equivalent finite-dimensional problem. Section 5 proves uniqueness for all sufficiently short durations. Sections 6–9 prove uniqueness for all sufficiently long durations and compute the first corrections to the maximum. Section 10 gives context and numerical checks.

## Reproduction

Tested with Python 3.12.3, python-flint 0.9.0, mpmath 1.3.0, gmpy2 2.3.2, NumPy 2.5.5 and SciPy 1.18.1. Run in this folder.

~~~sh
python -B verify.py
python -B excursions.py
python -B high.py
~~~

- [verify.py](verify.py) encloses the short-time constant by monotonicity and interval signs. It checks rejection of five faulty inputs and compares with direct quadrature. See [verified.txt](verified.txt).
- [excursions.py](excursions.py) estimates candidates in scaled variables, then evaluates the original quartic directly with two quadrature orders. It produces the numerical rows of Section 10. See [excursions.txt](excursions.txt).
- [high.py](high.py) independently solves for the same type of candidate using a logistic substitution and two uniform meshes for each amplitude. See [high.txt](high.txt).
- The last two programs give numerical diagnostics. They make no certification of a global optimum.

The [layout](layout.tex) uses Pandoc and TeX Live.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~
