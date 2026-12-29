# Faster modes and exceptional directions in scalar–Gauss–Bonnet gravity

**Jan Vorel · 29 December 2026**

[Paper (PDF)](Faster-Modes.pdf) · [Interactive guide](https://evolvion.github.io/Faster-Modes/) · [Annotated article](https://evolvion.github.io/Faster-Modes/letter.html) · [Lean proofs](https://evolvion.github.io/Faster-Modes/lean.html)

A real phase speed can exceed light speed while another pair of frequencies is imaginary. The paper separates kinetic positivity, the existence of a faster real root and hyperbolicity of the physical characteristic polynomial.

## Main results

- [Theorem 1](https://evolvion.github.io/Faster-Modes/letter.html#thm-blackhole) treats the regular linear branch for 0 < γ < 1/√96. Every direction admits a faster mode at every finite exterior radius. The physical polynomial is hyperbolic everywhere in the open exterior exactly for γ ≤ 1/√108. Above the threshold, changing the time covector cannot restore hyperbolicity near the horizon.
- [Theorem 10](https://evolvion.github.io/Faster-Modes/letter.html#thm-critical) gives the smooth nonlinear horizon test. It identifies the first correction at equality and the condition for excluding all time covectors above it. For unit dilatonic coupling the onset mass exceeds the computed minimum by about 0.0778%.
- [Theorem 12](https://evolvion.github.io/Faster-Modes/letter.html#th-realization) prescribes up to four exceptional directions on a transverse circle. [Theorem 17](https://evolvion.github.io/Faster-Modes/letter.html#thm-several) classifies the exceptional sets for independent coupling differentials.

These are results on physical characteristics. A prediction of signal arrival times needs a propagation calculation. Well-posed evolution requires additional information about polarizations and gauge. The companion manuscript *Light rings and graviton speeds in scalar–Gauss–Bonnet gravity* applies the first theorem to lensing. The proofs here are independent of that application.

## Reproduce the results

Use Python 3.10 or later. These 12 checks use the standard library and require no downloaded data.

```sh
python3 -B verify.py
```

| Argument | Calculation |
| --- | --- |
| Physical polynomial and local comparisons | [Quartic](checks/quartic.py) · [tilt](checks/tilt.py) · [spherical identities](checks/exterior_algebra.py) |
| Critical derivative at the horizon | [Exact series](checks/critical_series.py) |
| Local geometry and exceptional directions | [Constraint data](checks/realization.py) · [null gradients](checks/null_gradient.py) · [independent gradients](checks/gradients.py) |
| Numerical branch, first zero and turning point | [Dilatonic integration](checks/dilaton.py) · [black holes](checks/black_holes.py) · [scales](checks/scales.py) |

The mass comparison and first-zero radii are numerical. The absence of any hyperbolic time direction on a sufficiently small collar is proved analytically. The first tangential zero alone does not determine the width of that collar.

## Formal scope

The [six Lean modules](lean/FasterModes.lean) contain 23 named public theorems. They verify the horizon factorization and threshold, the directional inequalities, the real-root and time-direction arguments under the stated hypotheses, the critical derivative from the horizon jet and the conic construction. The geometric reduction, continuation estimates, cone theorem and realization of the data by actual solutions remain in the manuscript.

Run the following from the repository root with Lean's toolchain manager installed. The first build needs the pinned dependencies. Both Lean and Mathlib use v4.35.0-rc3.

```sh
cd lean
lake exe cache get
lake build
lake env lean -DwarningAsError=true Audit.lean
cd ..
```

[Audit.lean](lean/Audit.lean) also checks generated and private declarations. Its count therefore differs from the public theorem count. It permits only `propext`, `Classical.choice` and `Quot.sound`. The [audit licence](lean/LICENSE-Audit.txt) applies to that utility.

## Read and rebuild

For offline use, open `index.html` directly in a modern browser. All three pages work locally without a server. Keep the directory structure intact. The guide uses numerical samples, the [reader](https://evolvion.github.io/Faster-Modes/letter.html) uses native MathML and links to the numbered PDF pages, and the [proof explorer](https://evolvion.github.io/Faster-Modes/lean.html) draws its listings from the Lean source. The page numbers refer to [Faster-Modes.pdf](Faster-Modes.pdf).

[article.tex](paper/article.tex) is the source for the two-column paper. The build writes Faster-Modes.pdf in the repository root. Regenerate the annotated article after any pagination change to keep its PDF links accurate.

```sh
python3 -B build.py
python3 -B guide/generate.py --check
```

The PDF build uses Tectonic (tested with 0.17.0). Add `--offline` when packages are cached or `--check` to compare the PDF bytes without replacing them. Reproduction of identical bytes depends on the same TeX bundle. The guide check above needs only Python and compares the generated data, proof listings, links and article fingerprint.

For a fresh rendering of the optional figures and the complete HTML article, use a Python environment with the pinned packages, Tectonic and Pandoc (tested with 3.11).

```sh
python3 -m pip install -r requirements.txt -r guide/reader-requirements.txt
python3 -B figures.py
python3 -B build.py
python3 -B guide/generate.py --reader
```

Use `--reader --offline --check` to verify all generated pages and illustrations against the installed tools. The article and figure sources are in [paper/](paper/), the interactive controls and reading notes in [guide/](guide/). Citation metadata is provided in [BibTeX](CITATION.bib) and [CFF](CITATION.cff).
