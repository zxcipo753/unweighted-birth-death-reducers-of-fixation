// Modular orbit recurrence. Only the resulting denominator is retained as a
// certificate.
#include "io.hpp"
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <numeric>
#include <thread>
#include <vector>
using namespace std;
using U = uint32_t;
using W = uint64_t;
constexpr int N = 3001;
struct Row {
  U d, a, j[8], b[8];
};
Row inp[N];
struct Mod {
  U p, neg;
  U mult(U a, U b) const { return W(a) * b % p; }
  U power(U a, U b) const {
    U t = 1;
    for (; b; b >>= 1, a = mult(a, a))
      if (b & 1)
        t = mult(a, t);
    return t;
  }
  U inv(U a) const { return power(a, p - 2); }
  U red(W a) const {
    U v = U((a + W(U(a) * neg) * p) >> 32);
    return v >= p ? v - p : v;
  }
  // unshifted standard residues
  vector<U> BM(const U *seq) const {
    vector<U> C{1}, B{1};
    int L = 0, k = 1;
    U v = 1;
    for (int t = 0; t < 2 * N + 2; t++) {
      W sum = 0;
      for (int i = 0; i <= L; i++) {
        sum += W(C[i]) * seq[t - i];
        if ((i & 127) == 127)
          sum %= p;
      }
      U d = sum % p;
      if (d == 0) {
        k++;
        continue;
      }
      U f = mult(d, v);
      vector<U> T;
      if (2 * L <= t)
        T = C;
      if (C.size() < B.size() + k)
        C.resize(B.size() + k);
      for (int i = 0; i < int(B.size()); i++) {
        U u = C[i + k] + mult(p - f, B[i]);
        C[i + k] = u >= p ? u - p : u;
      }
      if (2 * L <= t) {
        L = t + 1 - L;
        B.swap(T);
        v = inv(d);
        k = 1;
      } else
        k++;
    }
    return C;
  }
  vector<U> compute(U q) {
    p = q;
    neg = 1;
    for (int i = 0; i < 5; i++)
      neg *= 2 - p * neg;
    neg = -neg;
    U RR = (W(1) << 32) % p;
    Row A[N];
    U scale = 1;
    for (int i = 0; i < N; i++) {
      Row &r = A[i];
      r = inp[i];
      scale = mult(scale, r.d);
      U ix = mult(inv(r.d), RR);
      r.a = mult(ix, p - r.a);
      for (int j = 0; j < 8; j++)
        r.b[j] = mult(ix, r.b[j]);
    }
    U aa[N + 1] = {}, bb[N + 1] = {}, *x = aa, *y = bb, seq[2 * N + 2];
    x[N] = 1;
    for (int t = 0; t < 2 * N + 2; t++) {
      for (int i = 0; i < N; i++) {
        const Row &r = A[i];
        W z = W(x[i]) * r.a;
        for (int j = 0; j < 4; j++)
          z += W(y[r.j[j]]) * r.b[j];
        for (int j = 4; j < 8; j++)
          z += W(x[r.j[j]]) * r.b[j];
        y[i] = red(z);
      }
      x[N] = 0;
      seq[t] = (W(y[0]) * 6431 + W(y[1]) * 277 + W(y[1024]) * 5107 +
                W(y[2014]) * 1237) %
               p;
      swap(x, y);
    }
    auto C = BM(seq);
    for (auto &c : C)
      c = mult(scale, c);
    return C;
  }
};
bool prime(U p) {
  for (U i = 3; i * i <= p; i += 2)
    if (p % i == 0)
      return false;
  return true;
}
int main(int argc, char **argv) {
  if (argc > 3)
    census::fail("usage", "krylov [prime-count [workers]]");
  int count = argc > 1 ? census::number(argv[1], 1, 980, "prime count (1..980)") : 1;
  int jobs = argc > 2 ? census::workers(argv[2]) : 1;
  const char *input = "census/pencil.dat";
  ifstream file(input);
  if (!file)
    census::fail(input, "cannot open pencil");
  int n;
  if (!(file >> n) || n != N)
    census::fail(input, "expected 3001 rows");
  for (Row &r : inp) {
    // All arrow weights together sum to 32 * 75 before row reduction.
    if (!(file >> r.d >> r.a) || !r.d || !r.a || r.d > 32 * 75 || r.a > 32 * 75)
      census::fail(input, "missing or invalid cut rate");
    U sums[2] = {};
    for (int j = 0; j < 8; j++) {
      // N denotes a boundary target or padding.
      if (!(file >> r.j[j] >> r.b[j]) || r.j[j] > N || r.b[j] > 32 * 75)
        census::fail(input, "missing or invalid transition");
      sums[j / 4] += r.b[j];
    }
    if (sums[0] != r.d || sums[1] != r.a)
      census::fail(input, "transition sums disagree with cut rates");
  }
  file >> ws;
  if (file.bad() || !file.eof())
    census::fail(input, "read error or unexpected trailing data");
  file.clear();
  file.close();
  if (file.fail())
    census::fail(input, "cannot close pencil");
  vector<U> primes;
  for (U q = (1u << 28) - 1; primes.size() < size_t(count); q -= 2)
    if (prime(q))
      primes.push_back(q);
  atomic<int> idx(0);
  vector<vector<U>> res(count);
  vector<thread> ts;
  for (int h = 0; h < jobs; h++)
    ts.emplace_back([&] {
      for (;;) {
        int i = idx++;
        if (i >= count)
          break;
        Mod field;
        auto C = field.compute(primes[i]);
        if (i % 40 == 0) {
          bool mirror = equal(C.begin(), C.end(), C.rbegin());
          printf("i=%d p=%u degree=%zu mirror=%d first=%u last=%u\n", i,
                 primes[i], C.size() - 1, mirror, C.front(), C.back());
          fflush(stdout);
        }
        res[i].swap(C);
      }
    });
  for (auto &t : ts)
    t.join();
  const char *output = "census/krylov.dat";
  FILE *f = fopen(output, "wb");
  if (!f)
    census::fail(output, "cannot open recurrence file for writing");
  for (int i = 0; i < count; i++) {
    U l = res[i].size();
    if (fwrite(&primes[i], sizeof(U), 1, f) != 1 ||
        fwrite(&l, sizeof(U), 1, f) != 1 ||
        fwrite(res[i].data(), sizeof(U), l, f) != l)
      census::fail(output, "cannot write recurrence");
  }
  if (fclose(f) != 0)
    census::fail(output, "cannot finish writing recurrences");
}
