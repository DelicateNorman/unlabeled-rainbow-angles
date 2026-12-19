# Rainbow angles without order labels

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal problem proposers, 50% each, including equal supervision and computational resources. 19 December 2026 UTC.

[Eight-page proof for review](proof.pdf) · [text](proof.md) · [research log](log.md) · [selected UTC tool events](trace.jsonl)

We ask about the uniform recovery of radial refractive index from an unordered list of folded, geometrical-optics rainbow angles. The angular tolerance is smaller than the mean spacing scale by a fixed power of the order count. The note proves a coarser-resolution obstruction and compares with two better-identified cases. The proposed question is open here.

![Different index profiles and the effect of sorting](orders.png)

## Reproduction

The main arguments are analytic. Additional checks were run using CPython 3.12.3.

- SymPy 1.14.0: `python -B verify.py` recovers a distinct polynomial profile from a transform with prescribed double zeros. It verifies the boundary, derivative budget, center separation and exact stationarity and value matching at four orders; five negative inputs should fail. [Output](verify_output.txt).
- python-flint 0.9.0: `python -B constants.py` checks derivative margins and the center-index gap of the separate fixed irrational pair by Arb ball arithmetic. [Output](constants_output.txt).
- NumPy 2.5.5: `python -B demo.py` compares folded angle gaps before and after sorting up to 262,144 orders. [Output](demo_output.txt). These are floating-point diagnostics only.
- With mpmath 1.3.0 and NumPy: `python -B direct.py` integrates the original turning law after the substitution q = b sec(v), differentiates numerically and locates the stationary rays. It imports the fast routine only to compare answers. [Output](direct_output.txt).
- With Matplotlib 3.11.2 and NumPy: `python -B figure.py`. To rebuild the paper using Pandoc, pdfLaTeX and [layout.tex](layout.tex):

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted the research, derivations, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). The source excerpts in the trace are attributed in the log.
