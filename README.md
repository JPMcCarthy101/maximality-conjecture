# On a virtual object that does not exist

**J.P. McCarthy · Manuscript v4 · 13 December 2026**

[Read the paper](paper/On_a_virtual_object_that_does_not_exist_v4.pdf) · [LaTeX source](paper/On_a_virtual_object_that_does_not_exist_v4.tex) · [Exact calculations](computations/On_a_virtual_object_that_does_not_exist_v4_Checks.py) · [Guide to the calculations](computations/COMPUTATIONS.md)

> **Proposed proof. Complete human verification is outstanding.** Under J.P. McCarthy’s direction, ChatGPT developed the new argument for general maximality, prepared the computations and drafted and revised the exposition. The author has yet to check the full proof personally. See the notice after the abstract and the AI declaration on page 36.

## The claim

For every integer $N\geq 4$, the classical permutation group $S_N$ is a maximal quantum subgroup of the quantum permutation group $S_N^+$. Equivalently, every quantum permutation group $S_N\leq\mathbb G\leq S_N^+$ on the same $N$ points equals one of the endpoints.

[Maximality levels](https://arxiv.org/abs/2603.21759v2) established agreement through moment level six for a hypothetical strict intermediate. The present argument considers the first degree at which its fixed vectors could differ from those of $S_N^+$. For $N\geq 7$ the estimates are tested at an ordinary transposition. For $N=6$ they are tested at an interior spectral value of the fundamental character.

The proof schematic is on page 2 and the notation table on pages 3–4. Appendix A proves the finite-dimensional exclusion used at six points. Appendix B explains the exact calculations.

## Reproduce the results

Use Python 3.10 or later and a pdfLaTeX installation with AMS-LaTeX, AMS fonts, Latin Modern, mathtools, array, longtable, geometry, microtype, TikZ and hyperref. The paper has no external figure, bibliography or macro files.

From the repository root, preferably in a fresh Python environment, run

```sh
python3 -m pip install -r requirements.txt
python3 reproduce.py
```

On Windows use `py -3` in place of `python3`. The script checks the hashes of the distributed files, runs every comparison including the supplementary matrix examples, compares the results with the [recorded output](computations/checks-output.txt) and runs pdfLaTeX three times in a temporary directory. It leaves the supplied PDF untouched.

- To check file integrity alone, run `python3 reproduce.py --hashes-only` on a fresh extraction. No packages or TeX installation are needed for this step. The hashes cover every distributed file except the manifest itself. A checkout that changes line endings can change the hashes.
- To require a byte-identical PDF, run `python3 reproduce.py --strict-pdf`. The script fixes the build date to 13 December 2026 UTC. Different versions of TeX, packages or fonts can change the PDF bytes.

### Run individual steps

All required finite calculations run with the first command. The second includes the supplementary low-degree tests. No input data or network access is needed after installation.

```sh
python3 computations/On_a_virtual_object_that_does_not_exist_v4_Checks.py
python3 computations/On_a_virtual_object_that_does_not_exist_v4_Checks.py --audit-model
```

For a manual build, copy the TeX source to an empty directory, change to that directory and run the following command three times.

```sh
pdflatex -halt-on-error -file-line-error -interaction=nonstopmode On_a_virtual_object_that_does_not_exist_v4.tex
```

## Verification record and limits

On 13 December 2026 the required comparisons and the supplementary model passed with Python 3.12.16, SymPy 1.14.0 and mpmath 1.3.0. The supplied PDF was built with pdfTeX 1.40.26 (TeX Live 2025/dev, Debian), LaTeX2e 2024-11-01 patch 2 and amsart 2.20.6. A second build in a clean directory produced identical bytes.

The computations check the finite inequalities and examples listed in the [guide](computations/COMPUTATIONS.md). They leave the general intertwiner arguments, spectral and subfactor deductions and reductions to finite ranges to be checked mathematically. Passing the checks does not establish the theorem. No specific unresolved gap was identified in preparing this version.

## Reuse

[Licence scope](LICENSE.md) distinguishes the program, documentation, manuscript and third-party material. The [change log](CHANGELOG.md) uses manuscript revision numbers.
