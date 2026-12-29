// Floating point weighted clique subroutine for refit.py only.
#include <cstdint>
#include <cassert>
#include <cmath>
#include <algorithm>
#include <bit>
using namespace std;
using mask = __uint128_t;
inline int bit(mask v) {
  return (uint64_t)v ? __builtin_ctzll((uint64_t)v) : 64 + __builtin_ctzll((uint64_t)(v >> 64));
}
inline mask one(int j) { return mask(1) << j; }
struct Solver {
  int order[128];
  double wt[128];
  mask A[128], cls[30][16];
  double best = 0;
  mask sol = 0;
  long steps = 0;
  void rec(mask g, double w, mask pick) {
    steps++;
    if (w > best) {
      best = w;
      sol = pick;
    }
    if (!g)
      return;
    // descending weights, choose the cheapest of the perfect code partitions.
    double mn = 1e30;
    int h = 0;
    for (int l = 0; l < 30; l++) {
      double z = 0;
      for (int k = 0; k < 16; k++) {
        mask b = cls[l][k] & g;
        if (b)
          z += wt[bit(b)];
      }
      if (z + w <= best + 1.e-9)
        return;
      if (z < mn)
        mn = z, h = l;
    }
    {
      // greedy weighted coloring
      double sum = 0;
      mask s = g;
      while (s) {
        mask t = s;
        sum += wt[bit(t)];
        while (t) {
          int i = bit(t);
          s ^= one(i);
          t &= ~(one(i) | A[i]);
        }
      }
      if (w + sum <= best + 1.e-9)
        return;
    }
    int kk = -1;
    double score = 0, zmax = 0;
    for (int k = 0; k < 16; k++) {
      mask b = cls[h][k] & g;
      if (!b)
        continue;
      double z = wt[bit(b)];
      double d = z / (__builtin_popcountll(uint64_t(b)) + __builtin_popcountll(uint64_t(b >> 64)));
      if (d > score)
        score = d, kk = k, zmax = z;
    }
    mask b = cls[h][kk] & g;
    while (b) {
      int i = bit(b);
      b ^= one(i);
      g ^= one(i);
      if (w + mn - zmax + wt[i] <= best + 1.e-9)
        return;
      rec(g & A[i], w + wt[i], pick | one(i));
    }
    if (w + mn - zmax > best + 1.e-9)
      rec(g, w, pick);
  }
  double solve(double *w, int *out, int *codes, int *part) {
    for (int i = 0; i < 128; i++)
      order[i] = i;
    stable_sort(order, order + 128, [&](int i, int j) { return w[i] > w[j]; });
    mask g = 0;
    for (int i = 0; i < 128; i++) {
      wt[i] = w[order[i]];
      if (wt[i] > 1.e-9)
        g |= one(i);
      for (int j = 0; j < 128; j++)
        if (popcount(unsigned(codes[order[i]] ^ codes[order[j]])) >= 4)
          A[i] |= one(j);
      for (int h = 0; h < 30; h++)
        cls[h][part[h * 128 + order[i]]] |= one(i);
    }
    rec(g, 0, 0);
    for (int i = 0; i < 128; i++)
      out[order[i]] = !!(sol & one(i));
    return best;
  }
};
extern "C" double clique(double *w, int *out, int *c, int *p, long *t) {
  Solver s{};
  auto z = s.solve(w, out, c, p);
  *t += s.steps;
  return z;
}
