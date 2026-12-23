# The supercharge tr XYZ for rectangular matrices of fermions (Theorem 9): exact ranks against the formula, charge by charge;
# and the estimates of the second proof for a = b = c <= 4.
import itertools
import math
from ranks import cohomology

def D(S):
    return math.prod(y - x for x, y in itertools.combinations(S, 2))        # S is increasing

def sf(n):
    return math.prod(math.factorial(i) for i in range(n))

def parts(a, b, c):
    A = range(1, a + b + c + 1)
    for I in itertools.combinations(A, a):
        rest = [x for x in A if x not in I]
        for J in itertools.combinations(rest, b):
            yield I, J, tuple(x for x in rest if x not in J)

def formula(a, b, c, wrong=False):
    h = [0] * (a * b + b * c + c * a + 1)
    less = lambda U, V: sum(1 for u in U for v in V if u < v)
    for I, J, K in parts(a, b, c):
        k = less(I, J) + less(J, K) + (less(I, K) if wrong else less(K, I))
        d, r = divmod(D(I) * D(J) * D(K), sf(a) * sf(b) * sf(c))
        assert r == 0
        h[k] += d
    return h

def couplings(a, b, c):
    X = {(i, j): i * b + j for i in range(a) for j in range(b)}
    Y = {(j, k): a * b + j * c + k for j in range(b) for k in range(c)}
    Z = {(k, i): a * b + b * c + k * a + i for k in range(c) for i in range(a)}
    C = {(X[i, j], Y[j, k], Z[k, i]): 1 for i in range(a) for j in range(b) for k in range(c)}
    unit = lambda p, q: [(t == p) - (t == q) for t in range(a + b + c)]
    w = [unit(i, a + j) for i, j in X] + [unit(a + j, a + b + k) for j, k in Y] + [unit(a + b + k, i) for k, i in Z]
    return len(w), C, w

failed = 0
def check(name, ok):
    global failed
    if not ok:
        failed += 1
    print(('ok      ' if ok else 'FAILED  ') + name, flush=True)

for t in [(1, 1, 1), (1, 1, 2), (1, 2, 1), (1, 2, 2), (2, 2, 1), (1, 2, 3), (2, 2, 2), (1, 3, 3)]:
    N, C, w = couplings(*t)
    h = cohomology(N, C, w)
    check('sizes %s, N = %2d: %4d states, by charge %s' % (t, N, sum(h), {k: x for k, x in enumerate(h) if x}), h == formula(*t))
N, C, w = couplings(1, 1, 2)
check('control: with the wrong charge in the formula the comparison fails', cohomology(N, C, w) != formula(1, 1, 2, wrong=True))

for a in range(1, 5):
    N = 3 * a * a
    top = max(D(I) * D(J) * D(K) for I, J, K in parts(a, a, a))
    total = sum(formula(a, a, a)) if a < 4 else sum(D(I) * D(J) * D(K) for I, J, K in parts(4, 4, 4)) // sf(4) ** 3
    ok = 3 * math.log(top) <= 3 * a * math.log(math.pi / 2) + math.log(sf(3 * a))                                        # Lemma 11
    ok = ok and math.log(sf(3 * a)) / 3 - 3 * math.log(sf(a)) <= math.log(1.6) + 1.5 * a * (a - 1) * math.log(3)       # Lemma 12
    ok = ok and total ** 2 >= 3 ** N and math.log(total) <= math.log(1.6) + a * math.log(8.163) + N / 2 * math.log(3)
    check('a = %d, N = %2d: %d states, %.3f times 3^(N/2), bound %.0f times 3^(N/2)' % (a, N, total, total / 3 ** (N / 2), 1.6 * 8.163 ** a), ok)
print('RESULT ALL CHECKS PASSED' if failed == 0 else 'RESULT %d CHECKS FAILED' % failed)
raise SystemExit(failed != 0)
