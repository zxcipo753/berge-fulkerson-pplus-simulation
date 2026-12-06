# Complete multipoles for Berge–Fulkerson covers and five-cycle double covers

**Version 2.0.0** (December 6, 2026)

**Authors:** Qian Peng (`qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)).

## Summary of Main Results

- **Universal 40-vertex four-pole & linear-size complete $k$-poles (Theorem 4.1, Lemma 4.2):** Realizes all **1,725** parity-admissible ordered matching-duad words over the fixed 11-star $P^+$ palette and all **640** admissible five-layer words, yielding a connected cubic replacement of linear order for every valence $k \ge 2$ with sharp interface widths ($3$ for matching duads, $2$ for five layers). Translates six-fold lists of even subgraphs covering each edge four times into Berge–Fulkerson covers and preserves 5-CDC existence in both directions.
- **Exact defect vs. unbounded oddness and resistance (Theorem 12.1):** For every positive even integer $d$ and every integer $m$, on arbitrary loopless $4$-regular $4$-edge-connected skeletons, constructs a simple cyclically $4$-edge-connected snark $G$ of girth $\ge 5$ with a 5-CDC satisfying $d_+(G) = d_{\mathrm{BF}}(G) = d$ and $\omega(G) \ge r(G) \ge m$ (including a reconstructed 720-vertex witness of exact defect $6$).
- **Two-defect repair criteria:** Sharp bound of at most **3** individual open-chain exchanges to cap any prescribed five-layer labelling on six alternating noncrossing terminals (attained by a hexagon), plus an exact three-edge-disjoint-path characterization when the difference of two layers has two odd components (tested across all 3,392 allowed-support cases on the Petersen graph).
- **Minimum universal three-poles (Theorem 1.1):** Retains the exact bidirectional equivalences for $B = K_{3,3} - v$ (order $5$, minimum universal) and $Q = Q_3 - v$ (order $7$, minimum unit-cost universal).

## Repository Contents

- `paper/main.tex` — AMS-LaTeX source (28 pages).
- `paper/main.pdf` — Compiled preprint (`SHA-256: b5658221d21db4daba184e0dd0132747fcc48c4f8861f61f1a393479492ebd88`).
- `verification.zip` — Self-contained Python 3 standard-library verification archive (`unzip verification.zip -d verify && cd verify && python3 -B run.py`; 14 suites, peak RSS ~98.5 MB).

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the $P^+$-colouring simulation and cycle-double-cover barrier problems, directed the proof strategy, and take full responsibility for the mathematical content of the paper. AI assistants (Codex and Antigravity) contributed substantially to proof exploration, verification scripting, and manuscript drafting.
