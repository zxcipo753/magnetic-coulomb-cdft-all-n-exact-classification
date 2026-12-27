# The fields compatible with a Coulomb density and a paramagnetic current

**Peiwei Wu and Qian Peng** · December 27, 2026  
Corresponding author — [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation metadata](CITATION.cff)

## What the data determine

Fix the density and the gauge orbit of the paramagnetic current of a ground ensemble. For every finite number of electrons N ≥ 2 and every finite passive spin multiplicity, the compatible magnetic fields form a singleton, a closed segment, or a solid closed ball. The segment can be offset and can consist of nonuniform fields. The ball consists of uniform fields and is centered at zero. Each field fixes the scalar potential up to an additive constant.

The reference admits a locally bounded vector potential with locally integrable curl of exponent 3/2, locally Rollnik divergence and a locally Rollnik scalar potential. Section 1 specifies the ordinary comparison class, attainment and finite means. Section 9 allows additional distributional scalar competitors with the stated splitting and density pairing. The theorem concerns orbital coupling. It does not classify the inverse from the physical current alone or cover a Zeeman term.

[Wu and Peng](https://doi.org/10.5281/zenodo.25679876) proved closed convexity in rotation parameters in §7.2 and treated form-bounded distributional competitors in §11.3 in a common gauge. Here a second use of rigidity, applied to the rotated reference, restricts the possible shapes. In the ball case the occupations and compensated scalar are rotation invariant in a common gauge. Rotations also rotate the vector parameter. A Hamiltonian at a fixed nonzero parameter need not have full rotational symmetry.

## Reading the proof

- Sections 2–3 derive positivity and the transport lemma. Equation (25) keeps the product mask inside the difference quotient.
- Sections 4–6 align the phases and give the scalar compensation and spectral endpoint formulas (4)–(6).
- Section 7 realizes every shape at unit Coulomb coupling. In scaled units the coefficient radius or half-length is one. At each boundary the infimum in every nonzero axial mode exceeds the bottom by at least 1/40 in scaled energy units. Use an axis parallel to the boundary coefficient for the ball and the given axis for the segment. This gives no spectral gap estimate in mode zero. Three components of a localized physical-current moment suffice to select a field, and fewer fixed real linear measurements cannot suffice in general.
- Section 8 gives a singular example outside the reference class. Section 9 recovers a scalar along almost every rotation orbit and realizes the full admissible range for split forms.

## Reproduction

Run from the directory containing these files with Python 3 and a populated Tectonic cache.

```sh
python3 -I -B verify.py
tectonic --only-cached main.tex
```

The script uses the Python standard library and no input files. It checks the following finite cases.

| Calculation | Cases |
| --- | ---: |
| Cylinder symbols and normal harmonic factors | 7,000 and 5,050 |
| Singular sections and masked polynomial matrices | 25 and 20 |
| Scalar quotient bounds and crossed current identities | 3,675 and 1,280 |
| Rotated gauges and transverse-axis triples | 750 and 600 |
| Finite sector comparisons and asymptotic crossing samples | 7,680 and 750 |
| Finite occupation models | 28,441 |
| Translated trial identities and scalar interpolation | 1,875 and 135 |
| Discrete moment vectors | 343 |

Other checks include elementary trap bounds, sampled reflection signs and extracted Hooke coefficients. The reflection tests compare squared distances and numerator signs. The two Hooke tests compare coefficients of the reduced radial action. The Gaussian integral, trace argument, regularity and absence of boundary flux are analytic.

The script does not construct a many-body ground state. Continuation, capacity, Hardy-space estimates, superposition, differentiation on measurable sets, the distributional argument and the all-mode spectral comparisons rely on the proofs in the manuscript.
