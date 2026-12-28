# Patterned spacing in a domino cascade

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) — equal contributions.

[Note](proof.pdf) · [Markdown](proof.md) · [Selected development records](development.jsonl)

Is the dimensionless travel time C in Section 1 at least one for every admissible periodic gap profile? This is a question about the developed wave in a rigid **pin-on-rail** chain. Neighboring pendulums occupy separate contact lanes. For ordinary coplanar rectangular tiles, corner contact alone may allow interpenetration when the gaps change. That geometry is outside the result.

Sections 2–5 derive the limit, including the signs of forces and impulses. Sections 6–7 treat the second variation; Section 8 certifies slower examples, including a difference between the forward and reversed patterns. These results are for review. The global inequality remains open in this note.

## Checks

Tested with Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0. Run with assertions enabled.

```
python response.py
python verify.py
python audit.py
python blocks.py
python scan.py
```

- [Response](response.py): 112-bit interval proof on the compact frequency range. The high-frequency tail is analytic.
- [Profile checker](verify.py): call `verdict((6,1), [(2,3), (1,1), (4,3)], 7200)` for three equal-width layers in that order over a period of six. Each rational is (positive numerator, positive denominator). The third argument is subdivisions per layer. The checker accepts up to 128 layers, rational entries up to 100000 in numerator and denominator, and at most 50000 total steps. A value at or below 4/9 is outside the pattern class. It follows up to 161 history segments per sampling point. A **faster** result would certify a counterexample; **slower** rules out that particular example. Invalid or unresolved gives no comparison. A near tie may require more steps or tighter error bounds. The code does not verify a universal proof.
- [Independent integration](audit.py): numerical ODE solutions for three profiles and separate high precision integration of the unreduced harmonic response.
- [Discrete check](blocks.py): finite wake and quadrature approximations to the original collision equations.
- [Survey](scan.py): floating point layer exploration. Its layer parameters are the multipliers of the cubed thickness, i.e. 4.5 times p; the sampled layer fractions are rounded to a mesh. This is not used for certified conclusions.

Rebuild with [layout](layout.tex), Pandoc and pdfLaTeX (New TX, Source Sans Pro):

```
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with search, derivations, code, verification and writing. The tool records are selected public excerpts.
