Programs for "Cubic supercharges from Lie algebras and the number of BPS ground states of the N = 2 SYK model: another proof of the leading order"
(Arhan Canli, Quantavane), version 2.0
https://github.com/arhancanli/quantavane-syk-bps-count

Python 3.9 or newer with numpy (python3 -m pip install numpy). Program 2 needs a C++ compiler (C++17, g++ or clang++).
Run everything inside this folder. Each program needs a few seconds on one core of a laptop.
The last line is RESULT ALL CHECKS PASSED, or the number of failed checks and an exit code different from zero.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
Each program contains controls: wrong statements that it has to reject.

Direction of the inequalities. For one explicit coupling with integer coefficients the programs compute ranks modulo a prime.
A rank modulo a prime is at most the rank over the rational numbers, and this is at most the generic rank. So a computed number of
zero-energy states is a rigorous upper bound for the number at almost all couplings. Lower bounds are never taken from a computation.
They come from the index and, for N = 5, 9, 13, 17, from Lundqvist and Nicklasson, arXiv:1803.03563.

1. python3 generic_counts.py
   The numbers from the definition, charge by charge, for N = 1..10, with random couplings on all triples.

2. c++ -O2 -std=c++17 generic_counts_17.cpp -o counts17.out && ./counts17.out
   The same for N = 5..17 with random couplings on the triples whose sum of indices is 0 modulo N. Another method and another prime.

3. python3 lie_algebra_counts.py          (uses ranks.py)
   Theorem 4 for sl(2), gl(2), so(4), sl(3), gl(3), so(5), G2 and sl(4), charge by charge. Lemma 7 with integer matrices for so(4)
   and so(5) on the full Fock space.

4. python3 tr_xyz_counts.py               (uses ranks.py)
   Theorem 9 for eight sizes, charge by charge. Lemmas 11 and 12 and the bound of Theorem 13 for a = b = c = 1, 2, 3, 4.

5. python3 bounds.py
   The least rank R(N), the bounds of Theorems 1 and 2 against the exact numbers for N <= 17, Lemma 8 for N <= 3000, and the
   numerical constants (floating point; the margins are much larger than the rounding errors).

The theorems for all N do not depend on the programs.
