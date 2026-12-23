// Number of zero-energy states of the N = 2 SYK model with cubic supercharge for N = 5, ..., 17.
// One explicit integer coupling for each N: random coefficients on the triples i + j + k = 0 modulo N, zero on all others. The matrices split into
// blocks by the sum of the indices modulo N. Ranks are computed modulo 1000003. They are at most the ranks over the rational numbers, and these are at most
// the generic ranks. So every printed number of states is a rigorous UPPER bound for the number at almost all couplings; together with the lower bounds
// (index; Lundqvist and Nicklasson for N = 1 modulo 4) it is the exact number.
// c++ -O2 -std=c++17 generic_counts_17.cpp -o counts17.out && ./counts17.out [largest N [smallest N]]
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
typedef uint32_t u32; typedef uint64_t u64;
const u64 P = 1000003;
static u64 power(u64 b, u64 e) { u64 r = 1; for (b %= P; e; e >>= 1, b = b * b % P) if (e & 1) r = r * b % P; return r; }

static int rank_mod(vector<vector<u32>>& M, int C) {            // Gaussian elimination, row by row
  vector<vector<u32>> piv; vector<int> at(C, -1); vector<u64> b(C);
  for (auto& row : M) {
    int first = -1, count = 0;
    for (int j = 0; j < C; j++) b[j] = row[j];
    for (int c = 0; c < C; c++) {
      b[c] %= P; if (!b[c]) continue;
      if (at[c] < 0) { if (first < 0) first = c; continue; }
      const u64 f = P - b[c]; const u32* p = piv[at[c]].data();
      for (int j = c; j < C; j++) b[j] += f * p[j];
      b[c] = 0;
      if (++count == 1000000) { for (int j = 0; j < C; j++) b[j] %= P; count = 0; }
    }
    if (first >= 0) {
      const u64 inv = power(b[first], P - 2); vector<u32> r(C, 0);
      for (int j = first; j < C; j++) r[j] = u32(b[j] % P * inv % P);
      at[first] = int(piv.size()); piv.push_back(r);
    }
    vector<u32>().swap(row);
  }
  return int(piv.size());
}

static vector<long> states(int N, const vector<u32>& T, const vector<u32>& co) {
  auto grade = [&](u32 m) { int w = 0; for (; m; m &= m - 1) w += __builtin_ctz(m); return w % N; };
  vector<vector<vector<u32>>> B(N + 1, vector<vector<u32>>(N));
  for (u32 m = 0; m < (1u << N); m++) B[__builtin_popcount(m)][grade(m)].push_back(m);
  vector<long> r(N + 1, 0), h(N + 1, 0);
  for (int k = 0; k + 3 <= N; k++) {
    const int dual = N - 3 - k;                                 // the map on degree N-3-k is the transposed map, up to signs
    if (dual < k) { r[k] = r[dual]; continue; }
    for (int w = 0; w < N; w++) {
      auto &A = B[k][w], &D = B[k + 3][w]; if (A.empty() || D.empty()) continue;
      vector<vector<u32>> M(A.size(), vector<u32>(D.size(), 0));
      for (size_t i = 0; i < A.size(); i++) for (size_t t = 0; t < T.size(); t++) if (!(A[i] & T[t])) {
        int odd = 0; for (u32 z = T[t]; z; z &= z - 1) odd += __builtin_popcount(A[i] & ((z & -z) - 1));
        const size_t j = lower_bound(D.begin(), D.end(), A[i] | T[t]) - D.begin(); M[i][j] = odd & 1 ? u32(P - co[t]) : co[t];
      }
      r[k] += rank_mod(M, int(D.size()));
    }
  }
  for (int k = 0; k <= N; k++) { for (int w = 0; w < N; w++) h[k] += long(B[k][w].size()); h[k] -= r[k] + (k >= 3 ? r[k - 3] : 0); }
  return h;
}

int main(int ac, char** av) {
  const int last = ac > 1 ? atoi(av[1]) : 17, start = ac > 2 ? atoi(av[2]) : 5; int failed = 0; u64 s = 88172645463325252ull;
  auto random = [&]() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return u32(s % (P - 1) + 1); };
  for (int N = start; N <= last; N++) {
    vector<u32> T, co;
    for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) for (int k = j + 1; k < N; k++) if ((i + j + k) % N == 0) { T.push_back(1u << i | 1u << j | 1u << k); co.push_back(random()); }
    vector<long> h = states(N, T, co), want(N + 1, 0); long p = 1; for (int i = 0; i < (N - 1) / 2; i++) p *= 3;
    if (N % 2 == 0) { want[N / 2] = 2 * p; want[N / 2 - 1] = want[N / 2 + 1] = p; } else want[(N - 1) / 2] = want[(N + 1) / 2] = p;
    const long index = N % 2 ? 2 * p : 4 * p;
    if (N % 4 == 1) want[(N - 3) / 2] = want[(N + 3) / 2] = N == 9 ? 3 : 1;
    long total = 0; for (long x : h) total += x;
    const bool ok = h == want && total >= index; if (!ok) failed++;
    printf("%s N = %2d: %2zu couplings, states %5ld, index bound %5ld, by charge", ok ? "ok     " : "FAILED ", N, T.size(), total, index);
    for (int k = 0; k <= N; k++) if (h[k]) printf(" %d:%ld", k, h[k]);
    puts(""); fflush(stdout);
  }
  { // control: with two couplings only the number must be larger than the number in the table
    const int N = 7; vector<u32> T = {1u << 0 | 1u << 1 | 1u << 6, 1u << 0 | 1u << 2 | 1u << 5}, co = {1, 1};
    long total = 0; for (long x : states(N, T, co)) total += x;
    const bool ok = total > 54; if (!ok) failed++;
    printf("%s control: N = 7 with two couplings only: %ld states, more than 54\n", ok ? "ok     " : "FAILED ", total);
  }
  if (failed) printf("RESULT %d CHECKS FAILED\n", failed); else puts("RESULT ALL CHECKS PASSED");
  return failed != 0;
}
