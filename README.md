# Simulating Berge-Fulkerson covers with one extra Petersen star

**Authors:** Qian Peng (corresponding author, `qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669))

**Version:** 1.0.0 (December 6, 2026)

## Abstract

A labelled Berge-Fulkerson cover uses fifteen possible vertex stars. Ten are the stars of the Petersen graph. We show that allowing just one further star ($P^+$-colouring) suffices to simulate all fifteen across a three-edge cut. The smallest universal three-pole is $K_{3,3} - v$ (five vertices), and the smallest unit-cost universal three-pole preserving the number of exceptional stars is $Q_3 - v$ (seven vertices), giving $d_+(G[Q]) = d_{\mathrm{BF}}(G[Q]) = d_{\mathrm{BF}}(G)$ and $K(G[L]) = K(G)$ (Theorem 1.1). Consequently, over bridgeless cubic graphs, the implication from $P^+$-colourability to a five-cycle double cover is equivalent to the unrestricted implication from a Berge-Fulkerson cover, even at each fixed defect bound (Corollary 3.1).

We establish separator restrictions on a smallest counterexample (Theorem 3.2), classify all Petersen five-cycle double cover templates by syndrome and eligible repair subgraph with an algebraic proof that no zero-syndrome template exists (Theorem 4.1, Proposition 4.2), prove an exact Klein-flow criterion and one-bit three-cut gluing rule for a prescribed layer difference (Theorem 5.2, Lemma 5.4), and construct sharp repair obstructions of orders 16, 18, 20, 88, 148, 198, and an infinite family of order $928r + 466$ defeating every pair of uniform layer differences after at most $r$ Kempe exchanges while individually realizing all fifteen alternating differences (Theorems 6.1, 7.1, 7.2). Across larger cuts, we prove exact cyclic-four-cut defect additivity $d_+(J) = d_{\mathrm{BF}}(J) = 2(i+j-2)$ on simple cyclically four-edge-connected snarks of order $102(i+j)-4$ (Theorem 8.2), an infinite snark family of order $52 + 42t$ (Corollary 8.4), a 51-member recursively closed four-pole family (Theorem 8.5), and full certification of 32,184 ordered four-, five-, and six-port joins.

## Repository contents

- `paper/main.tex` - LaTeX source of the manuscript (18 pages).
- `paper/main.pdf` - Compiled PDF of Version 1.0.0.
- `verification/run.py` - Standalone standard-library Python entry point verifying all finite bounds, RUP refutations, explicit covers, layer certificates, and multipole joins.
- `verification/bounds/`, `verification/certificates/` - Standalone Python checkers and explicit JSON certificates.

## Reproducibility

Compile the manuscript with Tectonic (or `pdflatex`):

```bash
tectonic -X compile paper/main.tex
```

Run the complete standalone standard-library verification suite (Python 3.10+, no external solver or network access):

```bash
python3 -B verification/run.py
```

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the $P^+$-colouring simulation and cycle-double-cover barrier problems, directed the proof strategy, and take full responsibility for the mathematical content of the paper. AI assistants (Codex and Antigravity) contributed substantially to proof exploration, verification scripting, and manuscript drafting.

## License

The manuscript (`paper/main.tex`, `paper/main.pdf`) is released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The accompanying verification scripts and certificates (`verification/`) are released under the MIT License. See `LICENSE` for details.
