# Virtual Polycyclicity of Affine Crystallographic Actions on Simply Connected Solvable Lie Groups

Qian Peng and Peiwei Wu  
December 30, 2026 · v1.0.2 · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25777276)

Every group acting properly discontinuously and cocompactly by affine
transformations of a connected simply connected solvable real Lie group
$S$ is virtually polycyclic of Hirsch length $\dim S$. Finite stabilizers
are allowed.

[The paper](main.pdf) treats arbitrary period images in the quotient
by the nilradical. When the periods are dense, the period kernel need
not act cocompactly on a fiber. Section B constructs a free vertical
action and passes to a unipotent homogeneous space. The dimension
theorem in Section A.1 bounds the full discrete semisimple image even
when only its commutator subgroup lifts to the reduced space.
Chapters 1–14 give the dimension proof, including the induction in
Sections 13.3–13.5.

## Reproduction

The [LaTeX source](main.tex) includes the bibliography. The
[finite checks](verify.py) use the standard library of Python 3.8 or later.

```sh
SOURCE_DATE_EPOCH=0 tectonic --only-cached -Z deterministic-mode main.tex
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -IB -W error verify.py
```

The program tests the dense-period examples, nonnormal coset formulas,
Clifford identities, maximal minors and a summability estimate. With
the source present it also checks the equation labels and references.
The finite tests do not establish the geometric or infinite-group arguments.

## Lean 4 companion

The separate archive `Solvable-lean4-stage1-v102.tar.gz` contains the
Stage-1 proofs for Lean 4.35.0. Lemma 4.2 (`Solvable.reducedPowers`)
is the sole numbered result proved in full. Selected arguments from
Sections A and B are formalized under the hypotheses listed in
`SCOPE.md`. The main, algebraic and dimension theorems remain outside
the formalization.

With the archive beside this source tree, run these commands from the
directory containing `main.tex`. Use a fresh directory and have XZ Utils
on the search path.

```sh
mkdir ../stage1
tar -xzf ../Solvable-lean4-stage1-v102.tar.gz -C ../stage1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -IB -W error ../stage1/check_bundle.py main.tex
python3 -IB -W error ../stage1/scope_check.py main.tex
```

These commands check archived evidence and compare the statement index
with the manuscript. Kernel checks are recorded in the archive.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).
