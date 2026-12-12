// Canonical augmentation by a minimum degree vertex. All graphs including
// disconnected.
#include "io.hpp"
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
using word = uint64_t;
int n;
int adj[11];
int pop(int x) { return __builtin_popcount(x); }
int bit(int x) { return __builtin_ctz(x); }
word code(const int *order) {
  word key = 0;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++)
      key = key * 2 + ((adj[order[i]] >> order[j]) & 1);
  return key;
}
void unpack(word v, int k) {
  for (int i = 0; i <= k; i++)
    adj[i] = 0;
  for (int i = k - 1; i > 0; i--)
    for (int j = i - 1; j >= 0; j--, v >>= 1)
      if (v & 1)
        adj[i] |= 1 << j, adj[j] |= 1 << i;
}
word canon(int *seq, int *labels, int colors, bool first) {
  int ord[11], c[11];
  word key[11];
  for (int i = 0; i < n; i++)
    ord[i] = seq[i], c[i] = labels[i];
  while (colors < n) {
    for (int i = 0; i < n; i++) {
      word a = word(c[i]) << 44;
      for (int t = adj[i]; t; t &= t - 1)
        a += word(1) << (4 * c[bit(t)]);
      key[i] = a;
    }
    for (int i = 1; i < n; i++) {
      int j = i, v = ord[i];
      while (j && key[v] < key[ord[j - 1]]) {
        ord[j] = ord[j - 1];
        --j;
      }
      ord[j] = v;
    }
    if (first && key[n - 1] != key[ord[0]])
      return UINT64_MAX;
    int d = 1;
    c[ord[0]] = 0;
    for (int i = 1; i < n; i++) {
      d += key[ord[i]] != key[ord[i - 1]];
      c[ord[i]] = d - 1;
    }
    if (d == colors)
      break;
    colors = d;
  }
  if (colors == n)
    return code(ord);
  int b = 0;
  while (c[ord[b]] != c[ord[b + 1]])
    ++b;
  int e = b + 1;
  while (e < n && c[ord[e]] == c[ord[b]])
    e++;
  // Split true or false twins only once.
  word best = UINT64_MAX;
  for (int j = b; j < e; j++) {
    int v = ord[j];
    bool skip = false;
    for (int i = b; i < j; i++) {
      int u = ord[i];
      if (!((adj[u] ^ adj[v]) & ~((1 << v) | (1 << u)))) {
        skip = true;
        break;
      }
    }
    if (skip)
      continue;
    int cc[11];
    for (int i = 0; i < n; i++)
      cc[i] = c[i] + (c[i] >= c[v] && i != v);
    best = min(best, canon(ord, cc, colors + 1, false));
  }
  return best;
}
bool connected() {
  int a = 1, t = 1;
  while (t) {
    int i = bit(t);
    t ^= 1 << i;
    t |= adj[i] & ~a;
    a |= adj[i];
  }
  return a == (1 << n) - 1;
}
int main(int argc, char **argv) {
  if (argc > 2)
    census::fail("usage", "generate [limit]");
  int limit = argc == 2 ? census::number(argv[1], 2, 10, "limit (2..10)") : 10;
  vector<word> pp = {0};
  for (n = 2; n <= limit; n++) {
    vector<word> out;
    int ord[11], c[11] = {};
    for (int i = 0; i < n; i++)
      ord[i] = i;
    int one = 1 << (n - 1);
    for (auto p : pp) {
      unpack(p, n - 1);
      int mind = n, mask = 0;
      for (int i = 0; i < n - 1; i++)
        mind = min(mind, pop(adj[i]));
      for (int i = 0; i < n - 1; i++)
        if (pop(adj[i]) == mind)
          mask |= 1 << i;
      for (int s = 0; s < one; s++) {
        int d = pop(s);
        if (d > mind + 1 || (d == mind + 1 && (s & mask) != mask))
          continue;
        adj[n - 1] = s;
        for (int t = s; t; t &= t - 1)
          adj[bit(t)] |= one;
        word key = canon(ord, c, 1, true);
        if (key != UINT64_MAX)
          out.push_back(key);
        for (int t = s; t; t &= t - 1)
          adj[bit(t)] ^= one;
      }
    }
    sort(out.begin(), out.end());
    out.erase(unique(out.begin(), out.end()), out.end());
    char file[48];
    snprintf(file, sizeof(file), "census/g%d.bin", n);
    FILE *fp = fopen(file, "wb");
    if (!fp)
      census::fail(file, "cannot open graph table for writing");
    int count = 0;
    for (auto v : out) {
      unpack(v, n);
      if (connected()) {
        if (fwrite(&v, sizeof(v), 1, fp) != 1)
          census::fail(file, "cannot write graph record");
        count++;
      }
    }
    if (fclose(fp) != 0)
      census::fail(file, "cannot finish writing graph table");
    printf("N=%d total=%zu connected=%d\n", n, out.size(), count);
    fflush(stdout);
    pp.swap(out);
  }
}
