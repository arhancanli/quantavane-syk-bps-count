# The number of BPS ground states of the N = 2 SYK model for generic cubic couplings, to leading exponential order

**Arhan Canli** (Quantavane). Preprint, version 1.1, 23 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

The N = 2 supersymmetric Sachdev-Ye-Kitaev model (Fu, Gaiotto, Maldacena and Sachdev, 2016) has N complex fermions and a random cubic supercharge Q. It is a standard toy model for supersymmetric black holes near extremality. The logarithm of the number of its states of energy zero (BPS states) plays the part of the entropy of the extremal black hole.

**Theorem 1.** For every N ≥ 1 and almost all couplings the number of zero-energy states lies between 3^(N/2) and 3^(N/2) exp(0.102 √N + 0.37 N^(1/4) + 0.15).

So for almost all couplings the ground state entropy per fermion, with the temperature sent to zero first and then N to infinity, is exactly ½ log 3.

**Theorem 2.** For almost all couplings the zero-energy states occur only at fermion numbers within √(N/8) + O(N^(1/4)) of N/2.

**Theorem 3.** For N = 1, 2, 3, 4, 6, 8, 10, 14 the exact generic number, charge by charge, has a proof without a computer. At N = 14 the supercharge used in the proof is the invariant 3-form of the Lie algebra G₂.


**Version 1.1** corrects one sentence of the introduction, on the gap above the states of energy zero, and its citation. No theorem or proof changes.
## What was known, and what is new
- The value ½ log 3 is not new. Fu, Gaiotto, Maldacena and Sachdev found it from the large N equations and the Witten index ([arXiv:1610.08917](https://arxiv.org/abs/1610.08917)). The lower bound is their index bound.
- The exact generic numbers for all N ≤ 17 are not new. They were established by Lundqvist and Nicklasson ([arXiv:1803.03563](https://arxiv.org/abs/1803.03563)). Our programs confirm them.
- New, as far as we found, is the upper bound for almost all couplings and all N, and with it the proof of the rate; the window of charges in Theorem 2 for all N; and the proof without a computer for N = 8, 10 and 14 in Theorem 3. For N ≤ 4 these numbers are elementary, and for N = 6 Lundqvist and Nicklasson have a proof without a computer.

## The idea
The number of zero-energy states at a generic coupling is the smallest possible one. So a single coupling where the states can be counted gives an upper bound for almost all couplings. We take the structure constants of a reductive Lie algebra of dimension N and rank R as couplings. The Hamiltonian is then a constant minus a multiple of the Casimir operator, and there are exactly 2^R 3^((N-R)/2) zero-energy states. For matrices this is the solution of Y. Chen ([arXiv:2511.00790](https://arxiv.org/abs/2511.00790)). For every N there is such an algebra with R about √(N/2), for example so(m): one fermion on each edge of the complete graph with m points, and one term in Q for each triangle.

The paper also has a second proof of the upper bound for the rate, with other tools. It uses the supercharge tr XYZ of three matrices of fermions, a theorem of Kostant on Lie algebra cohomology, and an inequality for a discrete logarithmic energy.

## What is not proved
- The exact generic number for all N. The bounds differ by a factor of up to exp(0.102 √N + ...).
- The sharp window |k - N/2| ≤ 3/2 for the fermion number k, for all N. It is proved for N ≤ 17 (Lundqvist and Nicklasson).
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
Not peer reviewed. The proofs have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
