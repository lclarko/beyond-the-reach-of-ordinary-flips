# Reuse and attribution

**Beyond the reach of ordinary flips**  
*Four-term grafts in rank-23 formulas for 3 × 3 matrix multiplication*  
Lane Clark · Preprint v1 · [10.5281/zenodo.25458179](https://doi.org/10.5281/zenodo.25458179)

I grant the following permissions for the companion files, to the extent that I hold the relevant rights. The same terms apply to the repository and the companion ZIP.

## Manuscript

Neither grant below applies to the [paper](reading/manuscript.pdf) or its [LaTeX source](reading/manuscript.tex), including the figures and tables as presented in the paper. This exclusion also applies to the standalone PDF distributed with the companion.

## Verification and build software

I license my verification programs and build scripts under the [MIT License](#mit-license) reproduced below. This covers the Python scripts and modules throughout `evidence/`, the C++ programs [rebuild.cpp](evidence/rebuild.cpp) and [scan.cpp](evidence/scan.cpp), the [verification script](evidence/verify.sh) and the [paper build script](reading/build.sh).

## Original supplementary documentation and research data

I license my original supplementary documentation and research data under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). These materials include the following.

- The [companion overview](README.md), [verification instructions](evidence/README.md), my explanatory text in this file and the [paper citation](reading/CITATION.bib).
- The symmetry instructions in [seeds.txt.gz](evidence/transport/seeds.txt.gz), [flips.txt.gz](evidence/transport/flips.txt.gz) and [across.txt.gz](evidence/transport/across.txt.gz).
- The [expected verification hashes](evidence/derived.sha256) and [file inventory](SHA256SUMS).

Please credit Lane Clark, identify the work and version, link to [the source](https://doi.org/10.5281/zenodo.25458179) and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and indicate any changes.

## Third-party materials

Third-party materials retain their own terms. The grants above do not change those terms.

- The [receiver](evidence/crossing/inputs/receiver.json) and [donor](evidence/crossing/inputs/donor.json) are unmodified copies with new filenames from Andrew Perminov’s [rank-23 dataset, v1.0](https://github.com/dronperminov/rank23_3x3_dataset/tree/500c2942cf213d8506a9be76118d3c8d06ba5c05). Keep his [MIT license and copyright notice](evidence/crossing/inputs/LICENSE) and [dataset citation](evidence/crossing/inputs/CITATION.cff) with them.
- The full Perminov collection and the Heule, Kauers and Seidl archive are obtained separately. The [input notes](evidence/README.md#inputs-and-provenance) identify the sources used here.
- The [attribution notes](evidence/README.md#attribution) identify related software by Greg Sidebottom and the ORCID iD icon used in the paper.

## MIT License

Copyright (c) 2026 Lane Clark

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
