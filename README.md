# Courant-sharp eigenvalues on reflection triangles

**Daniel Duncan** · Independent Researcher · ORCID [0009-0007-4983-5980](https://orcid.org/0009-0007-4983-5980) · [Research website](https://danielduncanresearch.com/)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25402775.svg)](https://doi.org/10.5281/zenodo.25402775) · [CC BY 4.0](LICENSE)

**Keywords** · Nodal domains, Courant-sharp eigenvalues, Reflection triangles, Mixed boundary conditions, Spectral geometry, Laplacian eigenvalues, Courant's nodal domain theorem, Faber-Krahn inequality

[Paper (PDF)](courant-reflection-triangles.pdf) · [LaTeX source](courant-reflection-triangles.tex) · [Verification files](anc/README.md)

## Abstract

Bisect an equilateral triangle and put a Dirichlet or a Neumann condition on the cut. In three of the four resulting problems the third eigenvalue is Courant-sharp. I give the complete lists for all twelve Euclidean reflection triangles with compatible boundary conditions, up to similarity. On the Neumann equilateral triangle the sharp indices are 1, 2, 4. The proof uses the area of a nodal domain to bound the number of domains that can escape a sign calculation. A single mesh of order 48 suffices for 136 exclusions, including those at multiple eigenvalues.

## Main results

Number the eigenvalues from one with multiplicity, including zero when it occurs. A level is Courant-sharp if some real eigenfunction has as many nodal domains as the first index of the level.

**Theorem 1.** Write D for Dirichlet and N for Neumann. At an angle π/m the two letters must agree when m is odd. The table gives the complete lists for all compatible choices, up to similarity.

On a half-equilateral triangle read the first letter on the short leg and the hypotenuse, the second on the long leg. On the right isosceles triangle 0 &lt; y &lt; x &lt; π read the sides in the order y = 0, x = π, x = y. Interchanging the legs gives an equivalent problem.

| Triangle | Walls | Sharp indices |
| --- | --- | --- |
| Equilateral | N | 1, 2, 4 |
| Equilateral | D | 1, 2, 4 |
| Half-equilateral | NN | 1, 2, 3 |
| Half-equilateral | ND | 1, 2, 3 |
| Half-equilateral | DN | 1, 2, 3 |
| Half-equilateral | DD | 1, 2 |
| Right isosceles | DDD | 1, 2 |
| Right isosceles | DDN | 1, 2, 3 |
| Right isosceles | NND | 1, 2, 4 |
| Right isosceles | DND | 1, 2 |
| Right isosceles | DNN | 1, 2, 3, 6 |
| Right isosceles | NNN | 1, 2, 3, 4, 6 |

## Reproducing the verification

The checks ran with Python 3.14.2 and assertions enabled. Start at the repository root.

~~~sh
python -m pip install numpy==2.5.5 python-flint==0.9.0 scipy==1.18.1
cd anc
python -B verify.py
~~~

A successful run ends with

~~~text
172 levels, 36 equalities, 136 exclusions, 202 boxes
~~~

The calculation starts with the twelve boundary assignments. It constructs the real Fourier polynomials and checks the coefficient boxes on a mesh of order 48. Use `python -B verify.py --list` for the first index and the upper bound at each level.

## Building the paper

Run pdfLaTeX twice from the repository root. The deposited PDF was built with pdfTeX 1.40.28.

~~~sh
pdflatex -no-shell-escape -halt-on-error courant-reflection-triangles.tex
pdflatex -no-shell-escape -halt-on-error courant-reflection-triangles.tex
~~~

## Repository contents

| File | Contents |
| --- | --- |
| [courant-reflection-triangles.pdf](courant-reflection-triangles.pdf) · [courant-reflection-triangles.tex](courant-reflection-triangles.tex) | Deposited manuscript and complete LaTeX source |
| [anc/README.md](anc/README.md) | Verification instructions and dependencies |
| [verify.py](anc/verify.py) | Spectrum, separating segment and sign tests |
| [plane.py](anc/plane.py) | Boundary assignments, frequency calculations and side traces |
| [roots.py](anc/roots.py) | Orbit arithmetic and division by the first eigenfunction |

## Citation

Cite the [Zenodo version of the manuscript](https://doi.org/10.5281/zenodo.25402775).

~~~bibtex
@misc{duncan2026courantreflectiontriangles,
  author       = {Duncan, Daniel},
  title        = {{Courant-sharp eigenvalues on reflection triangles}},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25402775},
  url          = {https://doi.org/10.5281/zenodo.25402775},
  keywords     = {Nodal domains, Courant-sharp eigenvalues, Reflection triangles, Mixed boundary conditions, Spectral geometry, Laplacian eigenvalues, Courant's nodal domain theorem, Faber-Krahn inequality},
  copyright    = {Creative Commons Attribution 4.0 International}
}
~~~

## Related work by the author

- [Courant-sharp eigenvalues on square flat tori](https://github.com/Vexpatrix/courant-flat-tori)
- [Courant-sharp Dirichlet eigenvalues on Weyl alcoves in dimensions three and four](https://github.com/Vexpatrix/courant-dirichlet-alcoves)
- [Courant-sharp eigenvalues on tetrahedra with Neumann faces](https://github.com/Vexpatrix/courant-neumann-faces)
- [Courant-sharp eigenvalues of the Dirichlet cube](https://github.com/Vexpatrix/courant-dirichlet-cubes)
