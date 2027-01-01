# Virtual Polycyclicity of Affine Crystallographic Actions on Simply Connected Solvable Lie Groups

Qian Peng and Peiwei Wu  
Version 1.1.0 · December 30, 2026 (revised January 1, 2027) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25777276)

Every crystallographic subgroup of the affine group of a connected,
simply connected solvable real Lie group $S$ is virtually polycyclic
of Hirsch length $\dim S$. The action may have finite stabilizers,
and its periods modulo the nilradical may be dense.

The [manuscript](main.tex) proves a dimension bound for a discrete
semisimple image even when only a Zariski dense normal subgroup has
a proper lift. Section A applies the bound to actions with a reductive
fixed point. Section B develops the argument for arbitrary periods.
Chapters 1–13 prove the bound, with the structural prerequisites in
Chapter 14.

Section B.9 gives a real analytic conjugacy of the whole action to an
affine action on a simply connected nilpotent group. Every isomorphism
between two such crystallographic groups is realized by a real analytic
conjugacy. Section B.10 removes simple connectivity from the virtual
polycyclicity assertion. For a connected solvable group the Hirsch
length is $\dim S-\operatorname{rank}_{\mathbb Z}\pi_1(S)$.

## Finite checks

The [verification program](verify.py) uses the standard library of
Python 3.8 or later. From this directory the command is

```sh
python3 -I -B -W error verify.py
```

The program runs exact tests of the examples, permutation comparisons,
Clifford identities, maximal minors, normalization bounds, junction sums
and weight calculations. With the source present it also checks formulas,
tables, TeX delimiters, labels, references and bibliography keys.
The general proofs are independent of these finite checks.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).
