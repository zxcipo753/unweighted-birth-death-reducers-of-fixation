// A linear solve only proposes an integer vector. Integer residual inequalities
// certify the answer.
#include "io.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <thread>
#include <vector>
using namespace std;
using I = __int128_t;
using W = uint64_t;
using L = int64_t;
int n, pairs[10][10], sizeM;
const int unit = 2520;
const L scale = L(1) << 41;
I factors[10][10], common;
struct Stats {
  L count[3][3] = {}, regular = 0;
  W first[3][3] = {};
  void add(int s, int t, W g) {
    if (!count[s][t]++ || first[s][t] > g)
      first[s][t] = g;
  }
  void merge(const Stats &other) {
    regular += other.regular;
    for (int s = 0; s < 3; s++)
      for (int t = 0; t < 3; t++)
        if (other.count[s][t]) {
          add(s, t, other.first[s][t]);
          count[s][t] += other.count[s][t] - 1;
        }
  }
};
void scan(const W *a, int len, Stats *stats) {
  const int m = sizeM;
  double M[45][48], v[46];
  for (int z = 0; z < len; z++) {
    W g = a[z];
    int adj[10] = {}, d[10], h[10], T[10] = {}, H = 0;
    for (int i = n - 1; i > 0; i--)
      for (int j = i - 1; j >= 0; j--, g >>= 1)
        if (g & 1)
          adj[i] |= 1 << j, adj[j] |= 1 << i;
    bool regular = true;
    for (int i = 0; i < n; i++) {
      d[i] = __builtin_popcount(adj[i]);
      regular &= d[i] == d[0];
      h[i] = unit / d[i];
      H += h[i];
      for (int b = adj[i]; b; b &= b - 1)
        T[__builtin_ctz(b)] += h[i];
    }
    if (regular) {
      stats->regular++;
      continue;
    }
    I C = 0;
    for (int i = 0; i < n; i++) {
      C -= common * T[i] * T[i];
      for (int j = 0; j < i; j++)
        if ((adj[i] >> j) & 1) {
          int u = (T[i] - h[j]) * T[j] + (T[j] - h[i]) * T[i];
          C += factors[d[i]][d[j]] * u;
        }
    }
    int second = (C > 0 ? 2 : (C < 0 ? 0 : 1));
    for (int i = 1; i < n; i++)
      for (int j = 0; j < i; j++) {
        int k = pairs[i][j];
        double *row = M[k];
        fill_n(row, m, 0.0);
        row[m] = unit;
        row[k] = T[i] + T[j];
        for (int b = adj[i] & ~(1 << j); b; b &= b - 1) {
          int u = __builtin_ctz(b);
          row[pairs[u][j]] = -h[u];
        }
        for (int b = adj[j] & ~(1 << i); b; b &= b - 1) {
          int u = __builtin_ctz(b);
          row[pairs[u][i]] = -h[u];
        }
      }
    for (int k = 0; k < m; k++) {
      double *row = M[k], inv = 1 / row[k];
      for (int i = k + 1; i < m; i++)
        if (M[i][k]) {
          double f = M[i][k] * inv;
          for (int j = k + 1; j <= m; j++)
            M[i][j] -= f * row[j];
        }
    }
    L w[46];
    w[m] = 0;
    for (int k = m - 1; k >= 0; k--) {
      double ans = M[k][m];
      for (int i = k + 1; i < m; i++)
        ans -= M[k][i] * v[i];
      v[k] = ans / M[k][k];
      if (!(v[k] > 0 && v[k] < 1000000))
        abort();
      w[k] = llround(scale * v[k]);
    }
    I E = 0, S = 0;
    for (int i = 1; i < n; i++)
      for (int j = 0; j < i; j++) {
        L u = w[pairs[i][j]];
        I r = I(T[i] + T[j]) * u - unit * scale;
        for (int b = adj[i]; b; b &= b - 1) {
          int k = __builtin_ctz(b);
          r -= I(h[k]) * w[pairs[k][j]];
        }
        for (int b = adj[j]; b; b &= b - 1) {
          int k = __builtin_ctz(b);
          r -= I(h[k]) * w[pairs[k][i]];
        }
        E = max(E, r > 0 ? r : -r);
        if ((adj[i] >> j) & 1)
          S += I(4 * h[i] * h[j]) * u;
      }
    I target = (n - 1) * H;
    int sign = E >= unit * scale
                   ? 1
                   : (S > target * (unit * scale + E)
                          ? 2
                          : (S < target * (unit * scale - E) ? 0 : 1));
    if (sign == 1)
      fprintf(stderr, "inconclusive slope comparison n=%d graph=%llu\n", n,
              (unsigned long long)a[z]);
    stats->add(sign, second, a[z]);
  }
}
int main(int argc, char **argv) {
  if (argc > 3)
    census::fail("usage", "scan [workers [limit]]");
  int jobs = argc > 1 ? census::workers(argv[1]) : 1;
  int limit = argc > 2 ? census::number(argv[2], 2, 10, "limit (2..10)") : 10;
  for (n = 2; n <= limit; n++) {
    sizeM = 0;
    common = 1;
    for (int i = 1; i < n; i++) {
      for (int j = 0; j < i; j++)
        pairs[i][j] = pairs[j][i] = sizeM++;
      for (int j = 1; j <= i; j++)
        if (i * j != 1) {
          int k = 2 * i * j - i - j;
          common = common / gcd(k, int(common % k)) * k;
        }
    }
    for (int i = 0; i < n; i++) {
      pairs[i][i] = sizeM;
      for (int j = 1; j < n; j++)
        if (i * j > 1)
          factors[i][j] = common / (2 * i * j - i - j) * (i + j);
    }
    const auto data = census::graphs(n);
    int total = data.size();
    vector<thread> workers;
    vector<Stats> result(jobs);
    for (int i = 0; i < jobs; i++) {
      int l = data.size() * i / jobs, r = data.size() * (i + 1) / jobs;
      workers.emplace_back(scan, data.data() + l, r - l, &result[i]);
    }
    Stats all;
    for (int i = 0; i < jobs; i++) {
      workers[i].join();
      all.merge(result[i]);
    }
    printf("N=%d total=%d regular=%lld\n", n, total, (long long)all.regular);
    for (int s = 0; s < 3; s++) {
      printf("Weak %c / C2 (-,0,+)", "-?+"[s]);
      for (int t = 0; t < 3; t++)
        printf(" %lld[%llu]", (long long)all.count[s][t],
               (unsigned long long)all.first[s][t]);
      puts("");
    }
    fflush(stdout);
    if (all.count[1][0] || all.count[1][1] || all.count[1][2])
      return 1;
  }
}
