# The least rank R(N) of a reductive Lie algebra of dimension N, the bounds of Theorems 1 and 2 for N <= 17, and the numerical constants of both proofs.
import math

failed = 0
def check(name, ok):
    global failed
    if not ok:
        failed += 1
    print(('ok      ' if ok else 'FAILED  ') + name, flush=True)

TOP = 3000
simple = [(1, 1)] + [(r * (r + 2), r) for r in range(1, 60)] + [(r * (2 * r + 1), r) for r in range(2, 45)] + [(r * (2 * r - 1), r) for r in range(4, 45)]
simple += [(14, 2), (52, 4), (78, 6), (133, 7), (248, 8)]                       # dimension and rank: centre, A, B and C, D, G2, F4, E6, E7, E8
R = [0]
for N in range(1, TOP + 1):
    R.append(min(R[N - d] + r for d, r in simple if d <= N))
check('R(N) for N = 1..20: %s' % R[1:21], R[1:21] == [1, 2, 1, 2, 3, 2, 3, 2, 3, 2, 3, 4, 3, 2, 3, 4, 3, 4, 5, 4])
check('R(52) = 4, R(78) = 6, R(133) = 7, R(248) = 8', (R[52], R[133], R[248]) == (4, 7, 8) and R[78] == 6)

def expected(N):
    h = [0] * (N + 1)
    if N % 2 == 0:
        h[N // 2] = 2 * 3 ** (N // 2 - 1)
        h[N // 2 - 1] = h[N // 2 + 1] = 3 ** (N // 2 - 1)
    else:
        h[(N - 1) // 2] = h[(N + 1) // 2] = 3 ** ((N - 1) // 2)
        if N % 4 == 1 and N > 1:
            h[(N - 3) // 2] = h[(N + 3) // 2] = 3 if N == 9 else 1
    return h

for N in range(1, 18):
    p = (N - R[N]) // 2
    bound = [3 ** p * math.comb(R[N], k - p) if k >= p else 0 for k in range(N + 1)]
    exact = expected(N)
    check('N = %2d: exact number %5d, bound of Theorem 1 %5d%s' % (N, sum(exact), sum(bound), '  equal' if exact == bound else ''),
          all(x <= y for x, y in zip(exact, bound)) and (exact == bound) == (N in (1, 2, 3, 4, 6, 8, 10, 14)))

check('R(N) <= sqrt(N/2) + 2.53 N^(1/4) + 1 for N <= %d' % TOP, all(R[N] <= math.sqrt(N / 2) + 2.53 * N ** 0.25 + 1 for N in range(1, TOP + 1)))
check('control: R(N) <= sqrt(N/2) is wrong for some N', any(R[N] > math.sqrt(N / 2) for N in range(1, TOP + 1)))
c = math.log(2 / math.sqrt(3))
check('log(2/sqrt 3)/sqrt 2 = %.6f < 0.102; 2.53 log(2/sqrt 3) < 0.37; log(2/sqrt 3) < 0.15; 3 * 2^(3/4)/2 < 2.53' % (c / math.sqrt(2)),
      c / math.sqrt(2) < 0.102 and 2.53 * c < 0.37 and c < 0.15 and 1.5 * 2 ** 0.75 < 2.53)
check('control: 0.101 in place of 0.102 is too small', not c / math.sqrt(2) < 0.101)
q = lambda j: math.sqrt(3) / (2 * math.pi) * (3 + 4 / (3 * j)) * math.exp(1 / (36 * j))
check('Lemma 12: q_1 = %.4f, q_2 = %.4f, q_3 = %.4f; 1.26 q_1 q_2 = %.4f < 1.6' % (q(1), q(2), q(3), 1.26 * q(1) * q(2)), 2 ** (1 / 3) < 1.26 and q(1) < 1.2286 and q(2) < 1.0252 and q(3) < 1 and 1.26 * 1.2286 * 1.0252 < 1.6)
g = 3 ** 1.5 * math.pi / 2
check('second proof: 3^(3/2) pi/2 = %.4f < 8.163; 8.163 (4/3)^3 < 19.35; log(19.35)/sqrt 3 = %.4f < 1.72; 1.6 * 4/3 < 2.2' % (g, math.log(19.35) / math.sqrt(3)),
      g < 8.163 and 8.163 * 64 / 27 < 19.35 and math.log(19.35) / math.sqrt(3) < 1.72 and 1.6 * 4 / 3 < 2.2)
check('control: 1.71 in place of 1.72 is too small', not math.log(19.35) / math.sqrt(3) < 1.71)
print('RESULT ALL CHECKS PASSED' if failed == 0 else 'RESULT %d CHECKS FAILED' % failed)
raise SystemExit(failed != 0)
