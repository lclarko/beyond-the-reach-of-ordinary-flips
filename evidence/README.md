# Checking the proofs in Version 1

**Beyond the reach of ordinary flips**  
*Four-term grafts in rank-23 formulas for 3 × 3 matrix multiplication*  
Lane Clark · 18 December 2026

The [one-file LaTeX article](../reading/manuscript.tex) includes the figures, tables, seven appendices and references. Each source check reads this file. The programs verify specific computations in the proofs. Checking an identity, completing a traversal and proving absence from a collection are different tests.

## Running the checks

Use a POSIX shell, CPython 3.15.1 with assertions enabled and, for the large graph only, a C++20 compiler with `unsigned __int128` support. The Python checks use the standard library. The default compiler is `clang++`. To select a different compiler, set `CXX` to its executable. No network, existing graph, research database or separate classifier is used.

Start in the directory containing `reading/` and `evidence/`. Set `PY` to the absolute path of the interpreter and `WORK` to an existing writable directory. Each destination must be new. Run the following commands in order in the same shell.

```sh
set -eu
umask 077
: "${PY:?Set PY to an absolute CPython 3.15.1 executable}"
: "${WORK:?Set WORK to an existing writable directory}"
root="$PWD"
trial=$(mktemp -d "$WORK/ordinary-flips-v1.XXXXXXXX")
"$PY" -IB -c 'import sys; print(sys.executable,sys.version,sys._is_gil_enabled(),sys._jit.is_enabled())'
sh evidence/verify.sh "$PY" "$trial/small" reading/manuscript.tex
cat "$trial/small/crossing.json" "$trial/small/printed.json"
```

This small check needs no external collection or compiler. It decodes both supplied parents, compares the signed terms of the graft, checks the integer identities, walks the donor path, tests both alignments and enumerates the 72-state receiver component. It also covers the small graphs, the rules and projection, the structural arithmetic and selected displayed data. Tables 1–5, 9, 12–13 and 15–16 are checked in this mode. Some checks compare numerical data against exact expressions in the source. They are specific to the notation in Version 1.

For the complete run, supply the two external inputs below. Set `PERMINOV` to the dataset root and `HKS` to the archive file. Use absolute paths.

```sh
: "${PERMINOV:?Set PERMINOV to the pinned dataset directory}"
: "${HKS:?Set HKS to the pinned archive}"
sh evidence/verify.sh "$PY" "$trial/full" reading/manuscript.tex "$PERMINOV" "$HKS"
(cd "$trial/full" && shasum -a 256 -c "$root/evidence/derived.sha256")
cat "$trial/full/rebuild.txt" "$trial/full/closure.json" "$trial/full/displays.txt"
```

With only the first external argument, the command skips the earlier HKS witness. Verification is sequential. A stage marked PASS says nothing about later stages. Require a successful exit from the entire command. The six checksums identify the generated sources, expanded instructions, reconstructed vertices and exceptional blocks. A digest alone cannot establish a mathematical assertion.

## Inputs and provenance

1. **A. I. Perminov.** Use [dataset v1.0 at commit 500c2942cf213d8506a9be76118d3c8d06ba5c05](https://github.com/dronperminov/rank23_3x3_dataset/tree/500c2942cf213d8506a9be76118d3c8d06ba5c05). Supply `dataset.json` and the matching `schemes/` hierarchy. The index SHA-256 is `aaf4a0ac23aad1575b684d59a497981fa28321d5c11d76763299c36008a70a54`. Of 62,029 entries, exactly 21,585 carry ring `ZT`. Sort the selected relative paths. For each, append the lowercase SHA-256 of the raw bytes, two spaces, ASCII path and one LF. The concatenation has SHA-256 `23fa4259d903692dcae2e84a7c17f424855bf10fe67ed3ebc8150ad55bd546e0`.
2. **Printed parents.** The [receiver](crossing/inputs/receiver.json) and [donor](crossing/inputs/donor.json) are byte-identical renamed copies from that collection. The receiver prefix is `0d2f18ac` and its SHA-256 is `d843b9f416864cd799e64debff347112eba535d4195b0d3f0f0d38401e2b4476`. For `37a534ec` it is `c64f7abc7a3d0e29bbe1d3ad71fd600a4f0c5e4b4824bc359389b49a8e1a0763`. Retain Perminov's [MIT notice](crossing/inputs/LICENSE) and [citation metadata](crossing/inputs/CITATION.cff) with these inputs.
3. **Heule, Kauers and Seidl.** Only the example in Appendix D.3 uses the [HKS ASCII archive](http://www.algebra.uni-linz.ac.at/research/matrix-multiplication/schemes-tab.tgz). Its SHA-256 is `6f9d4e1755e84ea788583ebb73b9f15766c558354ce00e4f9951aa24245b1b63`. The two member paths and hashes are in [five.py](five.py). Only this earlier pair is replayed. The 950-pair comparison is a result reported in [Edition 25](https://doi.org/10.5281/zenodo.24552190).

Obtain the two bulk inputs separately. The graph check creates the vertex roster from scratch. A source link may eventually serve different bytes. Match the stated digests.

## Which computation supports which claim?

| Result | Readers and checks | Principal outputs |
|---|---|---|
| Theorems 1–3, first alignment, Appendices B–C | [crossing/verify.py](crossing/verify.py), [printed.py](printed.py), [details.py](details.py) and [displays.py](displays.py) check source masks, signed sums, path and obstruction, 216 lists and 127,512 triples, forcing equations, minors and parity data | `crossing.json`, `printed.json`, `details.txt` |
| Theorems 4–5, Appendices D–E | [local_graphs.py](local_graphs.py) checks the full and deficient cases. [moves.py](moves.py) tests incidences and projection. [details.py](details.py) also groups the 2,925 triples in three binary planes | `local_graphs.json`, `moves.json` |
| Second example and alignments | [second_example.py](second_example.py) and [second_alignment.py](second_alignment.py) require the same two individually pinned originals. They check the 384-state component, 1,152 lists, 680,064 triples and unique alignments | `second.txt`, `alignment.txt` |
| Earlier distance five | [five.py](five.py) and [displays.py](displays.py) verify the integral block, exact paths, slot permutation, 81 local states and both radius-two balls | `five.txt` |
| Theorem 6, Appendix G | [originals.py](originals.py), [rebuild.cpp](rebuild.cpp), [bridge.py](bridge.py), [scan.cpp](scan.cpp), [closure.py](closure.py) reconstruct the graph from checked maps and exclude further exits | `inputs.txt`, `rebuild.txt`, `bridge.txt`, `scan.txt`, `closure.json` |
| Theorem 7 and Appendix F | [nine_presentations.py](nine_presentations.py) scans rational rank patterns. [maps.py](maps.py) reads both the recipe and alignment tables, checks nine term bijections and the first printed permutation, and recomputes trace totals | `nine.txt`, `maps.json` |
| Exhaustive signed count | [donors.py](donors.py) uses all verified crossings. [displays.py](displays.py) compares all twenty recipes by full signed identifier, both original paths and slot lists and checks all eleven direct targets | `direct.json`, `donors.json`, `displays.txt` |

The twenty explicit exchanges can be checked without constructing the large graph. Use the following from the same directory and with the same environment.

~~~sh
"$PY" -IB evidence/displays.py --direct reading/manuscript.tex "$PERMINOV"
"$PY" -IB evidence/maps.py "$PERMINOV" reading/manuscript.tex
"$PY" -IB evidence/nine_presentations.py "$PERMINOV"
~~~

The first command checks the eleven direct exchanges in Table 19, including eight distinct normalized children. The second reads the nine other exchanges in Table 8 and their maps in Table 17. The third checks the rational exclusions against the whole ternary collection. The complete run saves the direct comparison as `direct.json`. The exhaustive donor count requires the graph. The full run also checks the numbers in the coverage tables against the computed patterns and totals.

## Reading the certificate

The paper numbers file slots from one. The compressed instructions number everything from zero. Source records use row-major trace triples \(U,V,Z\). The ordinary output factor is \(W=Z^{\mathsf T}\). A matrix mask uses bits 0 through 8 in row order. Signed presentation labels use the normalized ordinary factors of Appendix F.1.

The [three streams](transport/) propose maps, never representatives. They contain ASCII integers with one row per instruction. Five integers \(j,f,P,Q,S\) specify a symmetry. Shift the three trace roles cyclically to the left by \(j\). If \(f=1\), send \((A,B,C)\) to \((A^{\mathsf T},C^{\mathsf T},B^{\mathsf T})\). For source and flip rows use \((P^{-1}AQ,Q^{-1}BS,S^{-1}CP)\). For crossing rows use \((PAQ^{-1},QBS^{-1},SCP^{-1})\).

| Stream | Rows | Fields before the five map integers |
|---|---:|---|
| `seeds.txt.gz` | 21,585 | Target label in increasing original path order |
| `flips.txt.gz` | 548,958 | Source, target, shared role, first slot, second slot. Rotate the shared role to the front, flip, then apply the map in that rotated order |
| `across.txt.gz` | 6,822 | Sequence number, source, target. Order by label and four positions, then by the sorted model alternatives as in Appendix G.3 |

The source reader checks the selected bytes and all integer coefficients. It writes interleaved little-endian 16-bit trace masks in original order. The traversal constructs each representative from a source or an already reached vertex. Repeated labels must reproduce all 23 triples. Different labels must have different joint rank signatures. A signature match never substitutes for a positive map.

After the first queue empties, the explicit bridge in Table 6 opens one more component. The graph reader checks both stages in representative coordinates. The separate bridge reader checks all three columns in original coordinates, source 13374, labels 5000 and 5002, and crossing 253. The resulting vertex records contain 138 bytes each.

The four-set scan finds every block lacking a full flattening. The closure test checks each pattern and every opposite expression after restoring the background. It verifies distinct directed endpoints and reversals, the two component counts on the same 60,099 labels, and reach from the starts. The donor reader reverses a crossing map and the receiver map, intersects the four donor lists and checks the actual signed partial sums. It compares normalized coefficient strings to test direct matches.

These checks concern the specified graph, transformations, signs and inputs. They establish no search speed, priority or unrestricted classification of rank-23 formulas.

## Rebuilding the paper

The [citation](../reading/CITATION.bib) identifies the manuscript. The [build script](../reading/build.sh) uses Tectonic 0.17.0 and Poppler 26.11.0. It sets the original build epoch. It needs an existing private copy of a populated Tectonic cache. From the same root, set `TECTONIC_CACHE_DIR` to the absolute path of that copy and use a new output directory.

```sh
export TECTONIC_CACHE_DIR
sh reading/build.sh "$trial/build"
cmp reading/manuscript.pdf "$trial/build/manuscript.pdf"
```

The comparison tests exact bytes. Font, cache and toolchain differences can affect the PDF.

## Attribution

The article credits Greg Sidebottom’s [slice-space test and rank-two splits](https://github.com/gsidebottom/logic/blob/33120328ef2376d3bfe214e93fac29754b694838/src/bin/kres.rs#L16-L42), [subspace replacements](https://github.com/gsidebottom/logic/blob/b185368f77eb6cc6073862cfe3dee305542b3595/src/flip_group.rs) and [rank fingerprint](https://github.com/gsidebottom/logic/blob/b9855dd00763a2e481d74b5b138a226130678d88/matmul/equiv.py#L161-L174). The supplied checkers enumerate the small cases directly. The graph reader retains a common role permutation across both histograms, as discussed in §6.2. The three cited files are external references.

The title block uses the [ORCID iD icon](https://github.com/ORCID/orcid-angular/blob/main/src/assets/vectors/orcid.logo.icon.svg), Git blob `8aec5959e5a713db6aef4c4ed7a74783cc7a56a0`. Its vector paths and colours are embedded in the standalone TeX source.
