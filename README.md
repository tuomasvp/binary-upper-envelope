# The Binary Upper Envelope for Random Cayley Walks

**A Parity Coupling and Wilson's Mixing Conjecture**

**Author:** Tuomas Peronvuo (Independent Researcher)
**Date:** 26 December 2026

This repository contains the publication-ready LaTeX manuscript, compiled 24-page PDF, Hexagon submission source bundle, and deterministic verification archive.

> **Note on prior announcement:** In the 2 November 2026 revision of `arXiv:2610.41347v2` (p. 4 and ref. [36]), Haoran Zhu announced a proof of Wilson's conjecture for all finite groups in *The slowest random Cayley walks* (in preparation), which was not publicly available at the time of writing.

---

## Main Results

* **Opposite-Parity Poisson Coupling & Noncommutative Collisions (Lemmas 1–2):** Yields $\mathbb{P}_Z(F_Z(b)=F_Z(b')) = 1/n$ identically for all finite groups.
* **Wilson's Bound & Uniform Curve Envelope (Theorems 1–2):** Proves Wilson's Conjecture 7 for arbitrary finite groups and uniform $L^1$ domination of the entire TV curve by $\mathbb{F}_2^d$.
* **Ternary Extremality, Inverse Classification & Minimizing Cuts (Theorem 3, Corollaries 1–2):** Sharp ternary exponential rates off the maximal elementary abelian $2$-quotient and exact minimizing cuts $\Phi_* = (1-M_B)/2$.
* **Relative Entropy & Finite Schedules (Theorems 4–5, Corollary 3, Section 8):** General KL comparison, Lambert-$W$ shortfall transition, finite acceptance schedules (eq. (29)), and transitive permutation actions.

---

## Reproducible Verification

```bash
python3 replay/replay.py   # Verifies 29 SHA-256 digests & reproduces all 16 CSV tables
```

---

## AI-Assistance Disclosure

Proof exploration, manuscript drafting, multi-role internal mathematical auditing, verification scripting, and LaTeX typesetting were conducted with AI assistance (OpenAI Astra 6.3). All theorems and proofs in this paper are unconditional and do not rely on numerical or symbolic computation; the accompanying verification archive is provided solely as an independent sanity check on finite identities and instances. Independent human peer review and formal historical priority remain unestablished.

---

## Release SHA-256 Digests

* `paper/The_Binary_Upper_Envelope_for_Random_Cayley_Walks.pdf`: `f9aff697b9930b1b89bf26489f9523c74f1bce93b70d2b9380c9bf15ac768550`
* `paper/Binary_Upper_Envelope_Random_Cayley.tex`: `0b462a5c9774bd78f34d6131236cd75d9fdb8c2db14107ff848fdb2a03b7ad43`
* `hexagon/Hexagon_Binary_Upper_Envelope_Source_Final.zip`: `f679fbb43e5901308bb2fe8f2f56dcc5611056122e53750d4cc06f82781464a2`
* `archive/Binary_Upper_Envelope_Replay.zip`: `b80802f5833ed462935484871e4a0ccde198bf176a7f0f14279616058a27522e`
