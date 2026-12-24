# Cubic supercharges from Lie algebras and the number of BPS ground states of the N = 2 SYK model: another proof of the leading order

**Arhan Canli** (Quantavane). Preprint, version 2.1, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

**Earlier work.** The main question of this paper is answered, in a stronger form, by Masahiro Hoshino, *Counting BPS states in the SUSY SYK model with a cubic supercharge*, [hexagon:2612.06618](https://hexagonmath.org/2612.06618v1), version 1 of 23 December 2026. Hoshino proves for generic cubic couplings:
- If N is not 1 modulo 4, the number of zero-energy (BPS) states is exactly the lower bound from the Witten indices. According to the record page of that paper, this theorem is formally verified in Lean 4.
- If N is 1 modulo 4 and N ≥ 5, there are additional states. They are a fraction of all zero-energy states that tends to zero.
- For every N the zero-energy states occur only at fermion numbers within 3/2 of N/2.

These results contain, in a sharper form, everything that is proved here for generic couplings. The metadata of the record page give 23 December 2026, 15:39 UTC, as the time of publication; version 1.0 of this paper was released on the same day at 16:20 UTC. So Hoshino's paper was public first. We found this work on 23 December 2026, after version 1.1 was public.

**Version 2.1** (24 December 2026): wording only; no statement, proof, number or program is changed.

**Version 2.0** gives this credit. The title, the abstract, the introduction and the headings of the theorems are changed. The theorems and proofs of versions 1.0 and 1.1 are unchanged. The old title was "The number of BPS ground states of the N = 2 SYK model for generic cubic couplings, to leading exponential order".

**Version 1.1** corrected one sentence of the introduction, on the gap above the states of energy zero, and its citation.

## What is in this paper
The N = 2 supersymmetric Sachdev-Ye-Kitaev model (Fu, Gaiotto, Maldacena and Sachdev, 2016) has N complex fermions and a random cubic supercharge Q. The logarithm of the number of its states of energy zero plays the part of the entropy of an extremal black hole.

**Another proof of weaker bounds for generic couplings (contained in Hoshino's results).**
- Theorem 1: for every N ≥ 1 and almost all couplings the number of zero-energy states lies between 3^(N/2) and 3^(N/2) exp(0.102 √N + 0.37 N^(1/4) + 0.15). So the ground state entropy per fermion, with the temperature sent to zero first and then N to infinity, is ½ log 3.
- Theorem 2: for almost all couplings the zero-energy states occur only at fermion numbers within √(N/8) + O(N^(1/4)) of N/2.
- Theorem 3: the exact generic numbers for N = 1, 2, 3, 4, 6, 8, 10, 14. They were established by Lundqvist and Nicklasson ([arXiv:1803.03563](https://arxiv.org/abs/1803.03563)), who treat all N ≤ 17.

**Exact counts for special supercharges (not in Hoshino's paper).**
- Theorem 4: the supercharge from the structure constants of a reductive Lie algebra of dimension N and rank R has exactly 2^R 3^((N-R)/2) zero-energy states. For matrices this is the solution of Y. Chen ([arXiv:2511.00790](https://arxiv.org/abs/2511.00790)); the extension is short.
- Theorem 9: the count for the supercharge tr XYZ of three rectangular matrices of fermions, from a theorem of Kostant on Lie algebra cohomology.

The value ½ log 3 and the lower bound are due to Fu, Gaiotto, Maldacena and Sachdev ([arXiv:1610.08917](https://arxiv.org/abs/1610.08917)).

## The idea of the proof
The number of zero-energy states at a generic coupling is the smallest possible one. So a single coupling where the states can be counted gives an upper bound for almost all couplings. We take the structure constants of a reductive Lie algebra of dimension N and rank R as couplings. The Hamiltonian is then a constant minus a multiple of the Casimir operator, and there are exactly 2^R 3^((N-R)/2) zero-energy states. For matrices this is the solution of Y. Chen ([arXiv:2511.00790](https://arxiv.org/abs/2511.00790)). For every N there is such an algebra with R about √(N/2), for example so(m): one fermion on each edge of the complete graph with m points, and one term in Q for each triangle.

The paper also has a second proof of the upper bound for the rate, with other tools. It uses the supercharge tr XYZ of three matrices of fermions, a theorem of Kostant on Lie algebra cohomology, and an inequality for a discrete logarithmic energy.

## What is not proved here
- The exact generic number for all N. The bounds here differ by a factor of up to exp(0.102 √N + ...). Hoshino proves the exact number if N is not 1 modulo 4; for N = 1 modulo 4 and N ≥ 33 one number per N is left undetermined there.
- The sharp window |k - N/2| ≤ 3/2 for the fermion number k, for all N. It is proved by Hoshino.
- A gap above the ground states, or anything else about states of positive energy.
- The entropy with N to infinity first and the temperature to zero afterwards. Here the result gives only the lower bound ½ log 3.
- Anything for supercharges of degree five or more, apart from the known index bound.
- Anything about black holes themselves. The theorems are about the model.

## Programs
Details are in `programs/README.txt`. The proofs do not depend on the programs.

| Program | What it does |
|---|---|
| `generic_counts.py` | the numbers from the definition, random couplings on all triples, N ≤ 10 |
| `generic_counts_17.cpp` | the numbers for sparse random couplings, N ≤ 17 |
| `lie_algebra_counts.py` | the supercharges from eight Lie algebras, among them G₂, and the formula for the Hamiltonian |
| `tr_xyz_counts.py` | the supercharge tr XYZ for eight sizes, and the estimates of the second proof |
| `bounds.py` | the least rank R(N), the bounds for N ≤ 17, and the numerical constants |
| `ranks.py` | exact ranks modulo a prime, used by `lie_algebra_counts.py` and `tr_xyz_counts.py` |

## Status
Not peer reviewed. The proofs in this paper have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
