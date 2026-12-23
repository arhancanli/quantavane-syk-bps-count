# Exact ranks and cohomology over the field with P elements. Used by lie_algebra_counts.py and tr_xyz_counts.py.
# The rank of an integer matrix modulo P is at most its rank over the rational numbers. So a number of zero-energy states that is
# computed here is never smaller than the true number for the same integer couplings.
import numpy as np
P = 1000003

def rank(M):
    M = M % P
    r = 0
    for c in range(M.shape[1]):
        if r == M.shape[0]:
            break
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
    return r

def wedge(term, s):
    """x_a x_b x_c (a < b < c) times the monomial with the bit mask s: (sign, mask), or None if it is zero"""
    m = 0
    odd = 0
    for x in term:
        if s >> x & 1:
            return None
        m |= 1 << x
        odd += bin(s & ((1 << x) - 1)).count('1')
    return (-1 if odd & 1 else 1), s | m

def cohomology(N, C, weight=None):
    """dimensions h^0..h^N of the cohomology of multiplication by C = {(a, b, c): coefficient}, a < b < c.
    weight: one integer vector for each variable, such that all terms of C have the weight 0; the matrices split into blocks."""
    w = [tuple(int(t) for t in v) for v in weight] if weight is not None else [(0,)] * N
    for t in C:
        assert all(sum(w[x][i] for x in t) == 0 for i in range(len(w[0]))), 'the form does not have the weight 0'
    # encode the weight as one integer
    base = 4 * N * (1 + max(abs(t) for v in w for t in v)) + 1
    code = [sum(t * base ** i for i, t in enumerate(v)) for v in w]
    total = [0] * (1 << N)
    for s in range(1, 1 << N):
        low = s & -s
        total[s] = total[s ^ low] + code[low.bit_length() - 1]
    block = {}
    for s in range(1 << N):
        block.setdefault((bin(s).count('1'), total[s]), []).append(s)
    h = [0] * (N + 1)
    for (k, _), b in block.items():
        h[k] += len(b)
    for (k, v), b in block.items():
        d = block.get((k + 3, v))
        if d is None:
            continue
        pos = {s: i for i, s in enumerate(d)}
        M = np.zeros((len(b), len(d)), dtype=np.int64)
        for i, s in enumerate(b):
            for t, c in C.items():
                r = wedge(t, s)
                if r:
                    M[i, pos[r[1]]] = r[0] * c
        r = rank(M)
        h[k] -= r
        h[k + 3] -= r
    return h
