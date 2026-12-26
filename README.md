# PC-11429 · A persistent memory of one extra turn

[Paper](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Reference output](check_output.txt)

The gate and corner observation rule is the section in Aimino and Liverani, equations (2.3)–(2.4). With sufficiently small gate half-width there is a critical central radius at which a single earlier turn changes the limiting continuation probability of an alternating string from $\lambda$ to $\lambda^2$. All finite histories used have positive probability. The comparison disproves the proposed uniform bound in general. Positive estimates are proved for the alternating suffix under additional hypotheses.

## Checks

Use Python 3 with assertions enabled and mpmath. The reference run used Python 3.12.3 and mpmath 1.3.0.

~~~sh
python3 -I submission/check.py
~~~

The check uses a different parametrization from the proof. It eliminates intermediate gates and solves for all reflection angles by stationary path length, then tests the actual reflected directions. Explicit reverse rays locate the two grazing constraints. High-precision quadrature compares conditional probabilities to the two predicted limits. These calculations are numerical tests. The proof of the theorem, including existence of the critical parameter, is analytic.

For typesetting with Pandoc and pdfLaTeX use

~~~sh
cd submission
pandoc proof.md -s --number-sections -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.tex
pdflatex -halt-on-error proof.tex
pdflatex -halt-on-error proof.tex
~~~

[Selected timestamped operations](trace/actions.jsonl) document the development and verification steps. This is a partial action log.
