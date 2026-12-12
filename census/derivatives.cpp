// Exact rational reconstruction data for every graph in the census.
// A base-p digit vector encodes N H times the slope with a uniqueness bound.
// No graph is discarded on the basis of numerical approximation.
#include "io.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <thread>
#include <vector>
using namespace std;
using U = uint32_t;
using W = uint64_t;
using L = int64_t;
int n, m, idx[10][10];
struct DigitData {
  U p = 0, H = 0, k = 0, bound = 0, v[64] = {};
};
struct Stats {
  W hash = 0, regular = 0, equal = 0, fallback = 0;
};
struct Row {
  int size = 0;
  int col[18], wt[18];
};
struct System {
  int adj[10] = {}, h[10], T[10] = {}, H = 0, diag[45], edge[45], num = 0,
      b = 0;
  Row row[45];
  U M[45][45] = {};
  bool build(W g) {
    for (int i = n - 1; i > 0; i--)
      for (int j = i - 1; j >= 0; j--, g >>= 1)
        if (g & 1)
          adj[i] |= 1 << j, adj[j] |= 1 << i;
    int l = 1;
    bool reg = true;
    for (int i = 0; i < n; i++) {
      h[i] = __builtin_popcount(adj[i]);
      if (!h[i])
        census::fail("graph code", "isolated vertex");
      l = lcm(l, h[i]);
      reg &= h[i] == h[0];
    }
    if (reg)
      return false;
    for (int i = 0; i < n; i++) {
      h[i] = l / h[i];
      H += h[i];
      for (int t = adj[i]; t; t &= t - 1)
        T[__builtin_ctz(t)] += h[i];
    }
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++) {
        int a = idx[i][j];
        diag[a] = T[i] + T[j];
        b += 32 - __builtin_clz(2 * diag[a]);
        Row &r = row[a];
        if ((adj[i] >> j) & 1)
          edge[num++] = a;
        for (int t = adj[i] & ~(1 << j); t; t &= t - 1) {
          int l = __builtin_ctz(t);
          r.col[r.size] = idx[l][j];
          r.wt[r.size++] = h[l];
        }
        for (int t = adj[j] & ~(1 << i); t; t &= t - 1) {
          int l = __builtin_ctz(t);
          r.col[r.size] = idx[l][i];
          r.wt[r.size++] = h[l];
        }
      }
    return true;
  }
  template <U P> bool solve(DigitData &o) {
    // Negated off-diagonal coefficients. No pivoting is needed if all pivots
    // are units.
    U inv[45], x[45], y[45], weights[45];
    int rhs[45];
    for (int i = 0; i < m; i++) {
      fill_n(M[i], m, 0);
      M[i][i] = P - diag[i];
      rhs[i] = 1;
      for (int j = 0; j < row[i].size; j++)
        M[i][row[i].col[j]] = row[i].wt[j];
    }
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++)
        weights[idx[i][j]] = 2 * h[i] * h[j];
    for (int i = 0; i < m; i++) {
      U q = M[i][i];
      if (!q)
        return false;
      U z = P - q, t = 1;
      for (U u = P - 2; u; u >>= 1, z = W(z) * z % P)
        if (u & 1)
          t = W(t) * z % P;
      inv[i] = t;
      for (int j = i + 1; j < m; j++)
        M[i][j] = W(M[i][j]) * t % P;
      for (int j = i + 1; j < m; j++)
        if (U v = M[j][i])
          for (int k = i + 1; k < m; k++)
            M[j][k] = (M[j][k] + W(v) * M[i][k]) % P;
    }
    o.H = H;
    o.p = P;
    o.bound = b;
    o.k = (2 * b + 31 + 26) / 27;
    if (o.k > 64)
      abort();
    W carry = 0;
    for (U l = 0; l < o.k; l++) {
      for (int i = 0; i < m; i++) {
        W s = U(P + rhs[i]);
        for (int j = 0; j < i; j++)
          s += W(M[i][j]) * y[j];
        y[i] = (s % P) * inv[i] % P;
      }
      for (int i = m - 1; i >= 0; i--) {
        W s = y[i];
        for (int j = i + 1; j < m; j++)
          s += W(M[i][j]) * x[j];
        x[i] = s % P;
      }
      for (int i = 0; i < m; i++) {
        const Row &r = row[i];
        L z = rhs[i] - L(diag[i]) * x[i];
        for (int j = 0; j < r.size; j++)
          z += L(r.wt[j]) * x[r.col[j]];
        if (z % L(P))
          abort();
        rhs[i] = int(z / L(P));
      }
      for (int i = 0; i < num; i++) {
        int j = edge[i];
        carry += W(weights[j]) * x[j];
      }
      o.v[l] = carry % P;
      carry /= P;
    }
    return true;
  }
};
void scan(const W *data, int len, Stats *a, bool print) {
  for (int i = 0; i < len; i++) {
    System s;
    DigitData o;
    if (!s.build(data[i])) {
      a->regular++;
      continue;
    }
    if (!s.solve<268435399>(o)) {
      a->fallback++;
      if (!s.solve<268435367>(o) && !s.solve<268435361>(o) &&
          !s.solve<268435337>(o))
        abort();
    }
    U carry = 0;
    bool tie = true;
    if (print)
      printf("%u %u %u", o.p, o.H, o.bound);
    for (U j = 0; j < o.k; j++) {
      U t = 2 * o.v[j] + carry;
      carry = t / o.p;
      tie &= t % o.p == (j == 0 ? (n - 1) * o.H : 0);
      a->hash = a->hash * 1000000007 + o.v[j];
      if (print)
        printf(" %u", o.v[j]);
    }
    if (print)
      puts("");
    if (tie) {
      a->equal++;
      printf("nonregular equality %d %llu\n", n, (unsigned long long)data[i]);
    }
  }
}
int main(int argc, char **argv) {
  if (argc > 4)
    census::fail("usage", "derivatives [workers [limit [graph-code]]]");
  int jobs = argc > 1 ? census::workers(argv[1]) : 1;
  int limit = argc > 2 ? census::number(argv[2], 2, 10, "limit (2..10)") : 10;
  for (n = 2; n <= limit; n++) {
    m = 0;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++)
        idx[i][j] = idx[j][i] = m++;
    if (argc > 3) {
      if (n == limit) {
        Stats a;
        W g = census::number(argv[3], 1, (W(1) << m) - 1, "graph code");
        scan(&g, 1, &a, true);
        if (a.regular)
          puts("regular");
      }
      continue;
    }
    const auto data = census::graphs(n);
    int total = data.size();
    vector<thread> workers;
    vector<Stats> results(jobs);
    for (int i = 0; i < jobs; i++) {
      int l = data.size() * i / jobs, r = data.size() * (i + 1) / jobs;
      workers.emplace_back(scan, data.data() + l, r - l, &results[i], false);
    }
    Stats all;
    for (int i = 0; i < jobs; i++) {
      workers[i].join();
      auto s = results[i];
      all.hash ^= s.hash;
      all.equal += s.equal;
      all.regular += s.regular;
      all.fallback += s.fallback;
    }
    printf("N=%d total=%d regular=%llu nonregular-equal=%llu "
           "pivot-retries=%llu checksum=%016llx\n",
           n, total, (unsigned long long)all.regular,
           (unsigned long long)all.equal, (unsigned long long)all.fallback,
           (unsigned long long)all.hash);
    fflush(stdout);
  }
}
