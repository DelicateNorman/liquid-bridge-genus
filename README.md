# Can a stable liquid bridge between two balls have a handle?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each as proposers including equal supervision and computational resources. 19 December 2026 UTC.

[14-page proof for review](proof.pdf) · [source](proof.md) · [research log](log.md) · [28 selected research tool events](trace.jsonl)

For two unit solids, right-angle contact, free rims and a fixed-volume stability test, the open question is existence of a genus-one free surface under the wetting conditions of Section 1. We give arguments limiting genus to one and excluding all axial rotational symmetries for a surviving handle. A global separation test and a classification by symmetry at genus zero are included.

![Meridian sections of three annular controls](controls.png)

## Reproduction

Tested with CPython 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and SciPy 1.18.1. Keep assertions enabled.

```sh
python -B verify.py
python -B audit.py
```

- [Interval checks](check_output.txt): the first command checks the annular reference family by integrating in the sine of the turning angle, evaluates the mode-zero lower bound and rejects eight corrupted control rows. It checks selected identities, not an arbitrary surface.
- [Independent audit](audit_output.txt): the second command reads those reference values and compares a separate meridian ODE and finite element spectrum. Use one OpenBLAS thread for closest numerical agreement. The polar area test uses an off-center ellipse under inverse gnomonic projection.
- These controls test conventions and formulas. Neither program settles existence for genus one. Rebuild the diagram and PDF using Matplotlib 3.11.2, Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts retain their original attribution.
