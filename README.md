# Laser-node passage and residual amplification

[13-page note](proof.pdf) · [Markdown](proof.md) · [Selected checks](trace.jsonl)

Consider the prescribed linear node equation of Section 1. The duration is tuned continuously until the final map at zero carrier phase has unit Euclidean gain, for all incident directions. With the same duration, vary the carrier phase. How fast does the largest excess gain decay? The question concerns the sharp uniform exponent (2).

**Partial theorem for review.** Transparent widths are unbounded even though the gains of the two halves grow exponentially. At those widths the excess final gain is uniformly O(exp(−T/600)). No matching lower estimate is claimed. There can be large intermediate displacements. The model is a linear scattering problem, not a prediction of particle retention or of the detector signal.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), proposers, equal contributions (50% each), including supervision and computing resources.

## Replay

Tested with Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1. The main finite certificate needs only python-flint and Python. Keep assertions enabled.

```sh
python3 verify.py
python3 audit.py
python3 cayley.py
python3 probe.py
```

- **verify.py** reproduces the band test and complex exponential budget in Sections 10–12. It checks 26 Taylor steps per frozen half period, 121 interpolation nodes per panel and bounds between all nodes. The real discriminant crosses −1 once in each of (1.011,1.012) and (1.173,1.174). A first attempt with only 1,300 interpolation subintervals did not resolve the sign just above the second crossing. The final 5,200-step check uses derivative bounds in the two edge boxes. The complex bound uses 5 × 2,048 steps plus Gaussian tails. Expect an excess over the contour integral of at least 0.005 (budget left after the certified upper estimate: about 0.00552609). Altering the real discriminant, shortening the grid, omitting a panel or demanding a 0.006 margin all fail.
- **audit.py** checks reflection and the factor of two in the phase shift symbolically, extracts the two Laurent coefficients in the determinant argument, and tests the cosine transform with complex data including a high mode that aliases with a minus sign. For sample values at angles (2j+1)π/(2N), reflect them in reverse order to length 2N and multiply DFT output k by exp(−iπk/(2N))/N. Halve the constant term.
- **cayley.py** uses the unscaled momentum, full periods, midpoint Cayley factors and Richardson extrapolation. The edges are approximately 1.0115179538 and 1.1739957011; the integral on the shifted line is approximately 0.266914424. This is independent floating-point evidence, not the enclosure.
- **probe.py** uses DOP853 directly on the Gaussian pulse cut at 6.3 widths. It first finds approximate zeros of the column product at carrier phase zero. It then outputs the magnitude of the conjugate mixing coefficient c for phases 0, π/4, π/2, π, using both outgoing half maps with opposite phases. The finite truncation does not require adding free rotations for these magnitudes. The last zero near T = 217.55 is particularly ill conditioned: the phase π result changes from about 2.5e−10 to 1.3e−12 when the integration tolerance changes. These are not bounds and are not used in the proof.

Review still needs the analytic arguments, in particular the lift of the singular line, the order of the block limits, and the Fourier comparison with no initial uniform bound on the leading coefficients. The code does not check the open sharp rate.

## Status check, 26 December 2026

See Section 13. [Wang's Table II](https://arxiv.org/abs/2612.09937v1) motivates this question; it does not state it. The [abstract of Bridge, Rand and Sah](https://doi.org/10.1177/1077546309103263) discusses de-amplification through several resonance tongues. We checked arXiv, Crossref, DataCite, OpenAlex, Semantic Scholar, the Physics Commons lists and GitHub issues for the laser node, slow passage, phase dependence, related tunneling and resonance problems. Some searches were rate limited and the separate copy of the Bridge et al. paper timed out. We found no determination of (2). Carrier-phase matches PC-4717 and PC-4718 concern photocurrents; PC-5162 concerns Floquet prethermalization.

Rebuild with Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, code, checks and writing. The trace contains selected redacted technical outputs, including the coarse interpolation failure, not a full transcript. Text and data: CC BY 4.0. Code: Apache-2.0.
