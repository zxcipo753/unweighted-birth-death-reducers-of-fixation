// Complete joins prescribed by a connected template. Each module is a regular
// cograph formed by repeated disjoint unions and joins of identical smaller
// copies.
#include "io.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
constexpr int MAX = 6, Z = MAX * (MAX - 1) / 2;
using U = uint32_t;
using LL = long long;
int maxsum, k, mode, lo;
struct Block {
  int size, degree;
  vector<pair<int, int>> spec;
  string tag;
  int last;
};
vector<Block> blocks;
int cnt[MAX], id[MAX], n, g[MAX][MAX], d[MAX], pa[MAX][MAX], nearby[MAX][MAX],
    num[MAX], minidx[MAX];
LL visits, reg, checked, second, found;
template <U P> struct Field {
  U inv[P];
  Field() {
    inv[1] = 1;
    for (U i = 2; i < P; i++)
      inv[i] = P - U(uint64_t(P / i) * inv[P % i] % P);
  }
  static U mul(U x, U y) { return x * y % P; }
  static U add(U x, U y) { return x + y >= P ? x + y - P : x + y; }
  static U sub(U x, U y) { return x >= y ? x - y : x + P - y; }
  bool possible() {
    U x[MAX], s[MAX] = {}, H = 0, w[MAX], a[MAX], b[MAX], c[MAX];
    for (int i = 0; i < k; i++) {
      x[i] = inv[d[i]];
      w[i] = mul(cnt[i], x[i]);
      H = add(H, w[i]);
    }
    int z = k * (k - 1) / 2;
    U M[Z + 1][Z + 1] = {};
    M[z][z] = mul(H, n);
    for (int i = 0; i < k; i++) {
      for (int t = 0; t < num[i]; t++)
        s[i] = add(s[i], w[nearby[i][t]]);
      // m/(1+s K), x*m*K/(2*(1+s K))
      U K = 0;
      for (auto e : blocks[id[i]].spec) {
        U v = add(s[i], mul(x[i], e.first));
        if (!v)
          return true;
        K = add(K, mul(e.second, inv[v]));
      }
      U den = add(1, mul(s[i], K));
      if (!den)
        return true;
      a[i] = mul(cnt[i], inv[den]);
      b[i] = mul(mul(x[i], a[i]), K); // twice x U per R
      c[i] = mul(w[i], a[i]);
      M[z][z] = sub(M[z][z], c[i]);
      for (int t = 0; t < num[i]; t++) {
        int j = nearby[i][t];
        U &v = M[z][pa[i][j]];
        v = add(v, mul(add(c[i], c[i]), w[j]));
      }
    }
    for (int i = 0; i < k; i++)
      for (int j = 0; j < i; j++) {
        int l = pa[i][j];
        U *row = M[l];
        row[l] = add(s[i], s[j]);
        row[z] = 1;
        for (int o = 0; o < 2; o++) {
          int u = o ? i : j, v = o ? j : i;
          if (g[u][v])
            row[z] = add(row[z], mul(b[u], inv[2]));
          for (int t = 0; t < num[u]; t++) {
            int h = nearby[u][t];
            if (h != v)
              row[pa[h][v]] = sub(row[pa[h][v]], w[h]);
            if (g[u][v])
              row[pa[u][h]] = sub(row[pa[u][h]], mul(b[u], w[h]));
          }
        }
      }
    for (int i = 0; i < z; i++) {
      if (!M[i][i])
        return true;
      U iv = inv[M[i][i]];
      for (int j = i + 1; j <= z; j++)
        if (M[j][i]) {
          U t = mul(M[j][i], iv);
          for (int h = i + 1; h <= z; h++)
            M[j][h] = sub(M[j][h], mul(t, M[i][h]));
        }
    }
    return M[z][z] == 0;
  }
};
Field<65521> f1;
Field<65497> f2;
Field<65479> f3;
void recurse(int h, int avail) {
  if (h < k) {
    for (int i = (minidx[h] < 0 ? 0 : id[minidx[h]]);
         i < (int)blocks.size() && blocks[i].size <= avail - (k - h - 1); i++) {
      id[h] = i;
      cnt[h] = blocks[i].size;
      recurse(h + 1, avail - cnt[h]);
    }
    return;
  }
  n = maxsum - avail;
  if (n < lo)
    return;
  visits++;
  bool same = true;
  for (int i = 0; i < k; i++) {
    d[i] = blocks[id[i]].degree;
    for (int t = 0; t < num[i]; t++)
      d[i] += cnt[nearby[i][t]];
    if (i && d[i] != d[0])
      same = false;
  }
  if (same) {
    reg++;
    return;
  }
  checked++;
  if (!f1.possible())
    return;
  second++;
  if (!f2.possible() || !f3.possible())
    return;
  printf("hit %d template=", n);
  for (int i = 0; i < k; i++)
    for (int j = 0; j < i; j++)
      printf("%d", g[i][j]);
  for (int i = 0; i < k; i++)
    printf(" %s", blocks[id[i]].tag.c_str());
  puts("");
  fflush(stdout);
  found++;
}
int main(int argc, char **argv) {
  if (argc != 5)
    census::fail("usage", "blocks modules max-order nested min-order");
  k = census::number(argv[1], 2, MAX, "modules (2..6)");
  maxsum = census::number(argv[2], k, 400, "maximum order (modules..400)");
  mode = census::number(argv[3], 0, 1, "nested (0 or 1)");
  lo = census::number(argv[4], k, maxsum, "minimum order (modules..maximum)");
  blocks.push_back({1, 0, {}, "1", -1});
  for (int t = 0; t < int(blocks.size()); t++) {
    Block A = blocks[t];
    if (!mode && t)
      break;
    for (int l = 2; l * A.size <= maxsum; l++)
      for (int q = 0; q < 2; q++)
        if (q != A.last) {
          Block B{A.size * l,
                  A.degree + A.size * (l - 1) * q,
                  {},
                  A.tag + (q ? "J" : "U") + to_string(l),
                  q};
          for (auto e : A.spec)
            B.spec.emplace_back(e.first + A.size * (l - 1) * q, l * e.second);
          B.spec.emplace_back(q * B.size, l - 1);
          blocks.push_back(B);
        }
  }
  stable_sort(blocks.begin(), blocks.end(),
              [](const Block &a, const Block &b) { return a.size < b.size; });
  int r = 0;
  for (int i = 0; i < k; i++)
    for (int j = 0; j < i; j++)
      pa[i][j] = pa[j][i] = r++;
  for (uint64_t mask : census::graphs(k)) {
    fill_n(num, k, 0);
    for (int i = k - 1; i > 0; i--)
      for (int j = i - 1; j >= 0; j--, mask >>= 1)
        if ((g[i][j] = g[j][i] = (mask & 1))) {
          nearby[i][num[i]++] = j;
          nearby[j][num[j]++] = i;
        }
    for (int i = 0; i < k; i++) {
      minidx[i] = -1;
      for (int j = 0; j < i; j++) {
        bool twin = true;
        for (int h = 0; h < k; h++)
          if (h != i && h != j && g[i][h] != g[j][h])
            twin = false;
        if (twin)
          minidx[i] = j;
      }
    }
    recurse(0, maxsum);
  }
  printf("k=%d N=%d..%d nested=%d visits=%lld reg=%lld checked=%lld "
         "fallback=%lld hits=%lld\n",
         k, lo, maxsum, mode, visits, reg, checked, second, found);
}
