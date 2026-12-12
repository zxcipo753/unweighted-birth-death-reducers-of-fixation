// Rigorous outward rounding for the small-r coefficient. Any overflow risk or
// inconclusive comparison is referred to the exact fraction routine in
// small.py.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <thread>
#include <vector>
using namespace std;
using W = uint64_t;
const W scale = W(1) << 36, cap = UINT64_MAX / 28000;
const int unit = 2520;
int n, cnt[1024];
int compare(W g) {
  int adj[10] = {}, h[10], H[1024] = {};
  W a[1024], b[1024];
  for (int i = n - 1; i > 0; i--)
    for (int j = i - 1; j >= 0; j--, g >>= 1)
      if (g & 1)
        adj[i] |= 1 << j, adj[j] |= 1 << i;
  bool reg = true;
  for (int i = 0; i < n; i++) {
    h[i] = unit / cnt[adj[i]];
    reg &= h[i] == h[0];
  }
  if (reg)
    return 1;
  const int full = (1 << n) - 1;
  for (int t = 1; t <= full; t++)
    H[t] = H[t & (t - 1)] + h[__builtin_ctz(t)];
  a[full] = b[full] = scale;
  for (int s = full - 1; s; s--) {
    W lo = 0, hi = 0;
    int d = 0;
    for (int t = full ^ s; t; t &= t - 1) {
      int j = __builtin_ctz(t), mask = s & adj[j], r = s | (1 << j);
      d += cnt[mask] * h[j];
      lo += a[r] * H[mask];
      hi += b[r] * H[mask];
    }
    a[s] = lo / d;
    b[s] = (hi + d - 1) / d;
    if (b[s] > cap)
      return 3;
  }
  W lo = 0, hi = 0;
  for (int j = 0; j < n; j++) {
    lo += a[1 << j];
    hi += b[1 << j];
  }
  return lo > n * scale ? 2 : (hi < n * scale ? 0 : 3);
}
struct Stats {
  int num[4] = {};
  W first[4] = {};
};
void scan(const W *p, int len, Stats *s) {
  for (int i = 0; i < len; i++) {
    int v = compare(p[i]);
    if (!s->num[v]++)
      s->first[v] = p[i];
    if (v == 3)
      printf("check %d %llu\n", n, (unsigned long long)p[i]);
  }
}
int main(int argc, char **argv) {
  int jobs = argc > 1 ? atoi(argv[1]) : 1;
  for (int i = 0; i < 1024; i++)
    cnt[i] = __builtin_popcount(i);
  for (n = 2; n <= 10; n++) {
    char file[48];
    snprintf(file, sizeof(file), "census/g%d.bin", n);
    FILE *f = fopen(file, "rb");
    if (!f)
      return 1;
    fseek(f, 0, SEEK_END);
    int total = ftell(f) / 8;
    rewind(f);
    vector<W> data(total);
    if (fread(data.data(), 8, total, f) != size_t(total))
      abort();
    fclose(f);
    vector<thread> workers;
    vector<Stats> results(jobs);
    for (int i = 0; i < jobs; i++) {
      int l = total * i / jobs, r = total * (i + 1) / jobs;
      workers.emplace_back(scan, data.data() + l, r - l, &results[i]);
    }
    Stats all;
    for (int i = 0; i < jobs; i++) {
      workers[i].join();
      for (int s = 0; s < 4; s++) {
        if (!all.num[s])
          all.first[s] = results[i].first[s];
        all.num[s] += results[i].num[s];
      }
    }
    printf("n=%d less=%d reg=%d greater=%d check=%d first-greater=%llu\n", n,
           all.num[0], all.num[1], all.num[2], all.num[3],
           (unsigned long long)all.first[2]);
    fflush(stdout);
  }
}
