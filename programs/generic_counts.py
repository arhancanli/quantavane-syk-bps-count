# Number of zero-energy states of the N = 2 SYK model with cubic supercharge, from the definition, for random couplings on ALL triples, N <= 10.
# Q is multiplication by C = sum C_ijk x_i x_j x_k on the exterior algebra; the number of zero-energy states of charge k is
#   h^k(C) = binom(N,k) - rank(C on degree k) - rank(C on degree k-3).
# Direction of the inequality. The couplings are random integers; ranks are computed modulo a prime. A rank modulo a prime is at most the
# rank over the rational numbers, and this is at most the generic rank. So the printed numbers are rigorous UPPER bounds for the number of
# states at almost all couplings. The lower bounds come from the index and, for N = 5 and N = 9, from Lundqvist and Nicklasson (2018).
import itertools
import math
import numpy as np
P = 46337
rng = np.random.default_rng(20261223)

def rank(M):
    r = 0
    for c in range(M.shape[1]):
        nz = np.flatnonzero(M[r:, c])
        if nz.size == 0:
            continue
        k = r + nz[0]
        if k != r:
            M[[r, k]] = M[[k, r]]
        M[r, c:] = M[r, c:] * pow(int(M[r, c]), -1, P) % P
        w = r + 1 + np.flatnonzero(M[r + 1:, c])
        if w.size:
            M[w, c:] = (M[w, c:] + (P - M[w, c])[:, None] * M[r, c:]) % P
        r += 1
        if r == M.shape[0]:
            break
    return r

def matrices(N, T, signs=True):
    """the matrices of multiplication by the form T from degree k to degree k + 3"""
    S = [list(itertools.combinations(range(N), k)) for k in range(N + 1)]
    out = []
    for k in range(N - 2):
        pos = {s: i for i, s in enumerate(S[k + 3])}
        M = np.zeros((len(S[k]), len(S[k + 3])), dtype=np.int64)
        for i, s in enumerate(S[k]):
            for t, v in T.items():
                if not set(t) & set(s):
                    odd = sum(1 for x in t for y in s if x > y) % 2 if signs else 0
                    M[i, pos[tuple(sorted(t + s))]] = P - v if odd else v
        out.append(M)
    return out

def states(N, T):
    h = [math.comb(N, k) for k in range(N + 1)]
    for k, M in enumerate(matrices(N, T)):
        r = rank(M.copy())
        h[k] -= r
        h[k + 3] -= r
    return h

def index(N):
    return [abs(sum((-1) ** j * math.comb(N, r + 3 * j) for j in range(N + 1) if r + 3 * j <= N)) for r in range(3)]

def expected(N):
    """the table (5.7) of Fu, Gaiotto, Maldacena, Sachdev; proved for N <= 17 by Lundqvist and Nicklasson, for all N not 1 modulo 4 by Hoshino"""
    h = [0] * (N + 1)
    if N % 2 == 0:
        h[N // 2] = 2 * 3 ** (N // 2 - 1)
        h[N // 2 - 1] = h[N // 2 + 1] = 3 ** (N // 2 - 1)
    else:
        h[(N - 1) // 2] = h[(N + 1) // 2] = 3 ** ((N - 1) // 2)
        if N % 4 == 1 and N > 1:
            h[(N - 3) // 2] = h[(N + 3) // 2] = 3 if N == 9 else 1
    return h

failed = 0
def check(name, ok):
    global failed
    if not ok:
        failed += 1
    print(('ok      ' if ok else 'FAILED  ') + name, flush=True)

for N in range(1, 11):
    T = {t: int(rng.integers(1, P)) for t in itertools.combinations(range(N), 3)}
    h = states(N, T)
    check('N = %2d: %3d couplings, states %4d, index bound %4d, 3^(N/2) = %.1f, by charge %s'
          % (N, len(T), sum(h), sum(index(N)), 3 ** (N / 2), {k: x for k, x in enumerate(h) if x}),
          h == expected(N) and sum(h) >= sum(index(N)) and sum(index(N)) ** 2 >= 3 ** N)

# controls: each of these statements is false, and the program must see it
T = {t: int(rng.integers(1, P)) for t in itertools.combinations(range(7), 3)}
good = all(not (A.dot(B) % P).any() for A, B in zip(matrices(7, T), matrices(7, T)[3:]))
bad = all(not (A.dot(B) % P).any() for A, B in zip(matrices(7, T, False), matrices(7, T, False)[3:]))
check('Q^2 = 0 at N = 7; control: without the fermionic signs this is wrong', good and not bad)
one = {(0, 1, 2): 1}
check('control: one coupling only, N = 8, gives 6 * 2^5 = 192 states and not 108', sum(states(8, one)) == 192)
check('control: the index bound alone is not the number of states at N = 5 and N = 9', sum(expected(5)) == sum(index(5)) + 2 and sum(expected(9)) == sum(index(9)) + 6)
print('RESULT ALL CHECKS PASSED' if failed == 0 else 'RESULT %d CHECKS FAILED' % failed)
raise SystemExit(failed != 0)
