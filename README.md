# Virtual Polycyclicity of Affine Crystallographic Actions on Simply Connected Solvable Lie Groups

Qian Peng and Peiwei Wu  
December 30, 2026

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
tectonic main.tex
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

The program tests the dense-period examples, nonnormal coset formulas,
Clifford identities, maximal minors and a summability estimate. With
the source present it also checks the equation labels and references.
The finite tests do not establish the geometric or infinite-group arguments.

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).
