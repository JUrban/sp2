// Assembly of the pair-indexed Schur blocks in panels. svec convention.
// The passed pointer has standard 32-bit cblas_dgemm arguments.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <vector>
using std::vector;
using gemm = void (*)(int, int, int, int, int, int, double, const double *, int,
                      const double *, int, double, double *, int);
struct Group {
  int r, w;
  vector<int> ind;
  vector<double> M;
};
extern "C" int panels(double *K, int ld, int n, int block, int nnz,
                      const int *rows, const int *cols, const double *values,
                      const double *U, gemm mul) {
  if (!mul || n % block != 0 || !nnz)
    return -1;
  const int m = n * (n + 1) / 2;
  const int count = cols[nnz - 1] + 1;
  vector<int> x, y, pos(m), where(m);
  vector<double> d;
  vector<Group> G;
  for (int k = 0; k < n; k += block) {
    for (int l = 0; l <= k; l += block) {
      Group A;
      A.r = x.size();
      for (int i = k; i < k + block; i++)
        for (int j = l; j < l + block && j <= i; j++) {
          int h = i * (i + 1) / 2 + j;
          pos[h] = x.size() - A.r;
          where[h] = G.size();
          x.push_back(i);
          y.push_back(j);
          d.push_back(i == j ? 1. : sqrt(2.));
        }
      A.w = x.size() - A.r;
      G.push_back(A);
    }
  }
  for (int i = 0; i < nnz; i++) {
    auto &g = G[where[rows[i]]];
    if (g.ind.empty() || g.ind.back() != cols[i]) {
      g.ind.push_back(cols[i]);
      g.M.resize(g.M.size() + g.w);
    }
    g.M[g.M.size() - g.w + pos[rows[i]]] += values[i];
  }
  // A row of H is the image of one svec coordinate.
  vector<double> H(m * m), tmp, C(count * m);
  for (int i = 0; i < m; i++) {
    const auto a = U + x[i] * n, b = U + y[i] * n;
    const double scale = d[i] * .5;
    for (int j = 0; j < m; j++)
      H[i * m + j] = scale * d[j] * (a[x[j]] * b[y[j]] + a[y[j]] * b[x[j]]);
  }
  // C = A^T H
  for (auto &g : G) {
    int a = g.ind.size();
    if (!a)
      continue;
    int tile = 128;
    tmp.resize(tile * m);
    for (int base = 0; base < a; base += tile) {
      int u = std::min(tile, a - base);
      mul(101, 111, 111, u, m, g.w, 1., g.M.data() + base * g.w, g.w,
          H.data() + g.r * m, m, 0., tmp.data(), m);
      for (int i = 0; i < u; ++i) {
        double *dest = C.data() + g.ind[base + i] * m;
        const double *src = tmp.data() + i * m;
        for (int j = 0; j < m; j++)
          dest[j] += src[j];
      }
    }
  }
  // lower triangle of C A, Fortran layout. A sparse in output columns.
  vector<double> sub;
  for (auto &g : G) {
    int a = g.ind.size();
    if (!a)
      continue;
    int tile = 96;
    sub.resize(count * g.w);
    for (int i = 0; i < count; i++) {
      const double *src = C.data() + i * m + g.r;
      std::copy(src, src + g.w, sub.data() + i * g.w);
    }
    tmp.resize(tile * count);
    for (int base = 0; base < a; base += tile) {
      int low = g.ind[base], len = count - low;
      int u = std::min(tile, a - base);
      mul(101, 111, 112, u, len, g.w, 1., g.M.data() + base * g.w, g.w,
          sub.data() + low * g.w, g.w, 0., tmp.data(), len);
      for (int i = 0; i < u; ++i) {
        int col = g.ind[base + i];
        double *dest = K + col * ld + low;
        const double *src = tmp.data() + i * len;
        for (int j = col - low; j < len; j++)
          dest[j] += src[j];
      }
    }
  }
  return 0;
}
