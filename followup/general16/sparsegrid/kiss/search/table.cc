#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <vector>
#include <cstdint>
#include <omp.h>
#include <array>
#include <cstring>
using namespace std;
using Long = int64_t;
struct alignas(16) Word {
  int8_t x[16];
};
struct Node {
  Long k = 0;
  int x = 0;
};
constexpr int bits = 23, M = 1 << bits;
Node *tab = new Node[M];
auto hash1(Long k) { return int((uint64_t(k) * 0x9e3779b97f4a7c15ULL) >> (64 - bits)); }
int pos(Long k) {
  int i = hash1(k);
  while (tab[i].k && tab[i].k != k)
    i = (i + 1) & (M - 1);
  return i;
}
template <class T> vector<T> load(int n) {
  vector<T> x(n);
  assert(fread(x.data(), sizeof(T), n, stdin) == size_t(n));
  return x;
}
int main() {
  auto sizes = load<int>(5);
  int N = sizes[0], L = sizes[4];
  auto a = load<Word>(N);
  auto keys = load<Long>(N);
  for (int i = 0; i < N; i++) {
    Long k = keys[i];
    assert(k);
    int h = pos(k);
    assert(!tab[h].k);
    tab[h] = {k, i};
  }
  auto c = load<int>(N * 3), type = load<int>(L);
  auto b = load<Long>(L), T = load<Long>(L * 16);
  vector<int> idx(L + 1);
  for (int i = 0; i < L; i++)
    idx[i + 1] = idx[i] + sizes[1 + type[i]] * sizes[1 + b[i]];
  vector<int> ans(idx.back());
  printf("size=%d rows=%d cells=%d\n", N, L, idx.back());
  fflush(stdout);
  double t0 = omp_get_wtime();
#pragma omp parallel for schedule(dynamic)
  for (int r = 0; r < L; r++) {
    auto p = ans.data() + idx[r];
    const auto w = &T[r * 16];
    int s = type[r], t = b[r], cols = sizes[1 + t];
    constexpr int B = 1024;
    alignas(64) Long k[B];
    for (int j = 0; j < N; j += B) {
      int l = min(N - j, B);
      for (int i = 0; i < l; i++) {
        Long u = 0;
#pragma omp simd reduction(+ : u)
        for (int h = 0; h < 16; h++)
          u += a[j + i].x[h] * w[h];
        k[i] = u >> 2;
        __builtin_prefetch(tab + hash1(k[i]));
      }
      for (int i = 0; i < l; i++) {
        int h = pos(k[i]);
        assert(tab[h].k == k[i]);
        int v = tab[h].x;
        k[i] = v;
        __builtin_prefetch(c.data() + N * t + v);
      }
      const int off = t >= 1 ? (t == 1 ? sizes[1] : sizes[1] + sizes[2]) : 0;
      const int off2 = s >= 1 ? (s == 1 ? sizes[1] : sizes[1] + sizes[2]) : 0;
      for (int i = 0; i < l; i++) {
        int h = c[j + i + s * N] - off2, k1 = c[k[i] + t * N] - off;
        p[h * cols + k1]++;
      }
    }
    if (r % 25 == 0) {
      printf("row %d %.2fs\n", r, omp_get_wtime() - t0);
      fflush(stdout);
    }
  }
  auto f = fopen("table.bin", "wb");
  assert(fwrite(ans.data(), sizeof(int), ans.size(), f) == ans.size());
  fclose(f);
}
