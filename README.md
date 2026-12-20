# Beyond the reach of ordinary flips

*Four-term grafts in rank-23 formulas for 3 × 3 matrix multiplication*

[Lane Clark](https://orcid.org/0009-0007-3752-2848) · [research@clustroid.ca](mailto:research@clustroid.ca)  
Preprint · v1 · 18 December 2026 · [DOI 10.5281/zenodo.25458179](https://doi.org/10.5281/zenodo.25458179)

[Read the paper](reading/manuscript.pdf) · [LaTeX source](reading/manuscript.tex) · [Verification instructions](evidence/README.md) · [BibTeX](reading/CITATION.bib)

Can a four-term graft reach a formula beyond every sequence of ordinary flips? The first example gives a receiver and a child that share nineteen of their 23 terms modulo two. From the donor, three ordinary flips suffice. From the receiver, no sequence reaches the child or any symmetric copy, even when every position is available. The terms must stay distinct and nonzero.

## Checking the example

The [two signed parents](evidence/crossing/inputs/) are included. With CPython 3.15.1, the [small check](evidence/README.md#running-the-checks) verifies the exchange, walks the three flips and enumerates the receiver’s component. It requires no external dataset.

The complete check reconstructs the family of 60,099 classes from the specified inputs. It requires a C++20 compiler and the [pinned Perminov and HKS inputs](evidence/README.md#inputs-and-provenance). The [guide to the computations](evidence/README.md) relates each result to the relevant files and explains how to rebuild the [PDF](reading/manuscript.pdf).

## Citing this version

Lane Clark. *Beyond the reach of ordinary flips. Four-term grafts in rank-23 formulas for 3 × 3 matrix multiplication*. Preprint, v1, 2026. [10.5281/zenodo.25458179](https://doi.org/10.5281/zenodo.25458179).

The [earlier grafting paper](https://doi.org/10.5281/zenodo.24552190) introduced the construction and reported the selected 950-pair comparison. Appendix D.3 checks one of its five-flip examples.

## Files and attribution

[Reuse and attribution](RIGHTS.md) explains which files each license covers. The verification and build code uses the MIT License. The original supplementary documentation and research data use CC BY 4.0 to the extent of the author’s rights. Neither grant covers the manuscript PDF or its LaTeX source. Third-party materials retain their own terms.

The [file inventory](SHA256SUMS) covers all other files in this version. From this directory, run `shasum -a 256 -c SHA256SUMS` to check the bytes. The paper includes its figures and bibliography in a single TeX source file.

The [dataset notice](evidence/crossing/inputs/LICENSE) and [citation file](evidence/crossing/inputs/CITATION.cff) accompany Perminov’s two input files. The [verification instructions](evidence/README.md#attribution) credit the related software and ORCID icon.
