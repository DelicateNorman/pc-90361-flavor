# Sharp density loss for fast flavor growth at half flux

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, equal contributions (50% each). 19 December 2026. Full solution for review of [Physics Commons PC-90361](https://github.com/OpenRSI-Foundation/physics-commons/issues/3355).

[Paper, nine pages](proof.pdf) · [Text](submission/proof.md) · [Outputs](check_output.txt) · [Research log](log.md) · [47 selected technical events](trace/actions.jsonl)

For two unit angular populations with common mean half a unit vector and densities bounded by M relative to normalized solid angle, we obtain

$$
\lim_{M\to\infty} \sqrt M\left(\frac{\sqrt3}{2}-\Gamma_{1/2}(M)\right)
= \frac{\sqrt{3(1+\sqrt3)}}{4}.
$$

One limiting polarization is constant on one sector, with two different amplitudes on the other. A vector moment identity keeps the full cost of a finite real wavevector. The two components of a directional residual give a local area bound. Two pairs of elliptical patches and a cap balancing the flux yield the matching limit. We allow arbitrary real three-dimensional wavevectors and do not assume either axial symmetry or disjoint measures for the upper bound on growth. This result concerns modal growth, not nonlinear evolution.

## Reproduce the diagnostics

No official checking program was specified. The proof is analytic. Use Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and SymPy 1.14.0, with assertions enabled.

~~~sh
python3 -I -B submission/algebra.py
python3 -I -B submission/spatial.py
python3 -I -B submission/direct.py
~~~

[Algebra](submission/algebra.py) verifies exact coefficients and computes the leading correction from the determinant independently of the loss decomposition. [Spatial](submission/spatial.py) generates finite beam systems for an algebra check only; their atoms are not admissible capped densities. [Direct](submission/direct.py) computes a complex root of the full response by quadrature. Columns: width, n for M = 4^n, scaled losses at radial orders 12 and 24 (twice as many azimuth nodes), then the predicted fixed-shape limit. Floating-point tests are diagnostics, not interval enclosures. Rebuild the PDF with Pandoc and pdfLaTeX with the packages in [style.tex](style.tex):

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily:newtxtext
~~~

## Sources

- [Our proposal analysis, §§1–8](https://github.com/DelicateNorman/angular-cap-fast-flavor/blob/357bcdf918677a6ff7d76c890757fe09d5872d6b/proof.md): order bounds, earlier trial and directional approach.
- [Islam et al., Theorem 1](https://arxiv.org/pdf/2612.22528v1): grouped ceiling without an angular cap.
- [Tsuzurugi, version 16](https://doi.org/10.5281/zenodo.24767429): axial disk conditions and a different benchmark.

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, proof, programming and writing. The event record contains timestamps, call summaries and output excerpts with private information omitted. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Cited works retain their own terms.
