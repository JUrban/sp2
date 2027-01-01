// Assembly of the symmetric lower triangle for the conic search only.
// K uses Fortran layout. Data are (column, row) sorted by column.
#include <cmath>
#include <vector>

extern "C" void accumulate(double *K, int ldc, int n, int m, int nnz,
                           const int *row, const int *col, const double *x,
                           const double *U) {
  std::vector<double> Kron(m * m);
  std::vector<double> vec(m);
  std::vector<int> a(m), b(m);
  std::vector<double> d(m);
  int h = 0;
  for (int j = 0; j < n; ++j)
    for (int i = 0; i <= j; ++i) {
      a[h] = i;
      b[h] = j;
      d[h] = i == j ? 1. : sqrt(2.);
      ++h;
    }
  for (int i = 0; i < m; ++i) {
    double mult = d[i] * .5;
    auto y = Kron.data() + i * m;
    auto t = U + n * a[i], s = U + n * b[i];
    for (int j = 0; j < m; ++j)
      y[j] = mult * d[j] * (t[a[j]] * s[b[j]] + t[b[j]] * s[a[j]]);
  }
  // Pair-indexed blocks have many entries in the same column.
  // Multiply by panels with contiguous rows, avoiding scattered updates.
  if (nnz > 7 * (col[nnz - 1] + 1)) {
    int w = 128;
    std::vector<double> panel(m * w), sum(w);
    for (int last = col[nnz - 1] + 1, high = last; high > 0; high -= w) {
      int low = high - w;
      if (low < 0)
        low = 0;
      int end = 0;
      while (end < nnz && col[end] < low)
        ++end;
      std::fill(panel.begin(), panel.end(), 0.);
      for (int z = end; z < nnz && col[z] < high; ++z) {
        const double *u = Kron.data() + row[z] * m;
        double v = x[z];
        const int c = col[z] - low;
        for (int i = 0; i < m; ++i)
          panel[i * w + c] += v * u[i];
      }
      for (int p = 0; p < nnz && col[p] < high;) {
        int i = col[p];
        std::fill(sum.begin(), sum.end(), 0.);
        while (p < nnz && col[p] == i) {
          double v = x[p];
          const double *src = panel.data() + row[p] * w;
          for (int c = 0; c < w; ++c)
            sum[c] += v * src[c];
          ++p;
        }
        auto dest = K + i * ldc + low;
        for (int c = std::max(i - low, 0); c < high - low; ++c)
          dest[c] += sum[c];
      }
    }
    return;
  }
  for (int p = 0; p < nnz;) {
    int i = col[p], e = p + 1;
    while (e < nnz && col[e] == i)
      ++e;
    double *w = K + i * ldc;
    const double *f;
    double v;
    if (e == p + 1) {
      f = Kron.data() + row[p] * m;
      v = x[p];
    } else {
      for (int j = 0; j < m; ++j)
        vec[j] = 0.;
      for (int z = p; z < e; ++z) {
        auto y = Kron.data() + row[z] * m;
        for (int j = 0; j < m; ++j)
          vec[j] += x[z] * y[j];
      }
      f = vec.data();
      v = 1.;
    }
    for (int z = p; z < nnz; ++z)
      w[col[z]] += v * x[z] * f[row[z]];
    p = e;
  }
}
