# Compatible magnetic fields in orbital and Pauli–Zeeman Coulomb systems

Peiwei Wu and Qian Peng · December 27, 2026  
Corresponding author — [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
[Zenodo concept DOI 10.5281/zenodo.25681234](https://doi.org/10.5281/zenodo.25681234) · [Repository](https://github.com/zxcipo753/magnetic-coulomb-cdft-all-n-exact-classification)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Exact finite checks](verify.py) · [Lean 4 companion](https://github.com/zxcipo753/magnetic-coulomb-cdft-all-n-exact-classification/releases/download/v2.0.1/LEAN_BUNDLE.tar) · [Citation metadata](CITATION.cff)

## What the data determine

For every finite $N\ge 2$ in three dimensions, fix a ground ensemble for electrons with unit Coulomb repulsion. Two compatible magnetic fields differ by a constant vector. Each field fixes the potential pair up to gauge and an additive scalar constant.

| Coupling | Recorded quantities | Possible field sets |
| --- | --- | --- |
| Orbital, including spinless and finite passive multiplicities | Density and paramagnetic current | Point, closed segment or solid closed ball |
| Pauli–Zeeman, spin one half, even $N$ | Density, paramagnetic current and spin density | Point, closed segment or solid closed ball |
| Pauli–Zeeman, spin one half, odd $N$ | Same triple | Point or closed segment |

The paramagnetic current can be fixed exactly or up to the gauge relation (2). In the Pauli Hamiltonian the kinetic momentum is $p+A$ and the spin coupling is $+\sigma\cdot\operatorname{curl}A/2$. Section 10 shows that recording only the density and $j_p+\operatorname{curl}m$ gives the same potential set as the triple, where $m$ is the spin angular momentum density. Representing ensembles can differ. The Pauli theorem does not address the pair with the purely orbital $j_p$ alone, an independent spin field or physical current alone.

Every ball consists of uniform fields and is centered at zero. A Pauli ball requires separate orbital invariance and spin singlets. In a Pauli segment the field is parallel to the axis and varies only with distance from it. Vanishing spin density forces uniformity even for a singleton. At odd particle number it forces the zero field.

## Reading the paper

- Section 1 states the precise hypotheses and endpoint formulas (5)–(7). A reference has a locally bounded vector potential in some gauge, locally $L^{3/2}$ curl and locally Rollnik scalar potential and divergence. The ordinary comparison class allows locally $L^3$ vector potentials with locally $L^{3/2}$ curl and locally integrable scalars. Attainment and finite means are required, including an absolute field mean for Pauli coupling. Section 9 treats the specified distributional scalar splittings.
- Sections 2–4 derive positivity, rigidity from transport currents and the common minimizing occupations. The collision estimates retain the matrix multiplier. The product mask stays inside the difference quotient in (26).
- Sections 5–6 use the rotated reference and the sector inequalities. The orbital generator is $L_n$. The Pauli generator $L_n+2S_n$ rotates spin twice as fast as space. The resulting two frequencies distinguish a constant tilt from a rotating transverse field.
- Sections 7.1–7.5 give smooth examples at full repulsion. In the odd uniform Pauli segment one endpoint is a spin crossing. The other is determined by unbounded angular numbers. In the orbital examples the scaled boundary margin of at least $1/40$ applies only to nonzero axial modes.
- Section 7.6 gives optimal linear measurements of the transport current or the current including the spin curl. With the full record in hand the counts are zero, one and three for points, segments and balls. A list fixed in advance needs three for every $N$ in both models.
- Section 8 discusses the singular orbital example and prior results, including the common-gauge convexity theorem of [Wu and Peng, §7.2](https://doi.org/10.5281/zenodo.25679876).

## Reproduction

Run the following commands in this directory with Python 3.8 or newer and Tectonic.

~~~sh
python3 -I -B -W error verify.py
tectonic -X compile main.tex
~~~

The script uses only the Python standard library and reads no data files. It runs both sets of checks in one process. Representative counts are listed below.

| Finite calculation | Cases |
| --- | ---: |
| Cylinder symbols and normal harmonic factors | 7,000 and 5,050 |
| Singular sections and masked matrices | 25 and 20 |
| Quotient bounds and crossed orbital currents | 3,675 and 1,280 |
| Orbital sector comparisons and occupation models | 7,680 and 28,441 |
| Pauli squares and conjugation identities | 125 and 891 |
| Joint ladder nullities and twisted pairs | 116 and 25 |
| Doubled-axis brackets and crossed Zeeman energies | 624 and 2,187 |
| Smooth periodic spin-curl modes | 2,106 including 1,344 with nonzero correction |
| Pauli determinant sectors and interval comparisons | 7,044 and 2,100 |
| Spin crossings and translated Pauli trials | 961 and 1,620 |
| Bounded-weight half-turn tests and two-probe kernels | 1,020 and 8,424 |

The reflection tests compare squared distances and numerator signs. The Hooke tests compare coefficients in the reduced radial action. The determinant tests use comparison energies. Continuation, traces, capacity, transport, weighted integration by parts, interacting ground states and the bounds for infinitely many sectors rely on the analytic proofs.

## Lean 4 formalization

The v2.0.1 companion archive (`LEAN_BUNDLE.tar`) is a Stage-1 partial formalization in the namespace `MagneticCDFT` (293 public declarations, 35,390 exported declarations checked under Lean's standard axioms). It formalizes selected algebraic, measure-theoretic, finite magnetic/spin-graph translation, conditional fixed-spectrum, spin-curl, and probe steps; the full interacting Coulomb Hamiltonian, continuation, capacity, interacting ground states, and continuum magnetic translations remain analytic. See `LEAN_BUNDLE/SCOPE.md` for the full scope and replay instructions.
