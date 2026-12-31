#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstddef>
#include <vector>
#include <cassert>
#include <omp.h>
using namespace std;
namespace {
struct Item {
  double value;
  int loc[6];
};
constexpr int limit = 24;
struct Price {
  double a, b, L, sc;
};
struct Pr {
  int n = 0;
  array<Price, 80> p;
  inline void compute(double u, double v, double *val, int nr, const double *rad,
                      const double *coef) const {
    for (int j = 0; j < n; j++) {
      auto [a, b, L, sc] = p[j];
      auto plus = [](double t) {
        t = max(0., t);
        return t * t;
      };
      double x = plus(a * u + b * v) - L, y = plus(b * u + a * v) - L;
      if (x <= 0. && y <= 0.)
        continue;
      for (int l = 0; l < nr; l++) {
        double d = rad[l] * L;
        val[l] -= sc * (max(0., x - d) + max(0., y - d)) * coef[l];
      }
    }
  }
};
} // namespace
extern "C" int scan(int N, int m, int nr, int nk, int np, const double *angles, const double *rad,
                    const double *coef, const double *rhs, const double *features, const double *P,
                    const double *S, const double *rules, int count, double *output) {
  assert(nr <= limit);
  vector<Pr> prices(m);
  for (int i = 0; i < m; i++) {
    double t = angles[i];
    for (int p = 0; p < np; p++) {
      auto v = rules + 5 * p;
      double d = 1 - abs(v[0] * t - v[1]);
      if (d <= 0. || !v[4])
        continue;
      double a = v[2], b = v[3], L = .5 * (a * a + b * b) + t * a * b;
      assert(prices[i].n < 80);
      prices[i].p[prices[i].n++] = {a, b, L, 1.5 * d * v[4] * (N - 2)};
    }
  }
  vector<Item> best;
  // triangular array only
  auto idx = [](int i, int j, int k) -> size_t {
    return size_t(k) * (k + 1) * (k + 2) / 6 + size_t(j) * (j + 1) / 2 + i;
  };
  vector<Item> items(idx(0, 0, m), Item{-1.e50, {}});
#pragma omp parallel for schedule(dynamic)
  for (int k = 0; k < m; k++) {
    double v = angles[k];
    for (int j = 0; j <= k; j++) {
      double u = angles[j];
      double root = sqrt(max(0., (1 - u * u) * (1 - v * v)));
      int lo = lower_bound(angles, angles + j + 1, u * v - root - 2.e-11) - angles;
      for (int i = lo; i <= j; i++) {
        double t = angles[i];
        if (t > u * v + root + 2.e-11)
          break;
        const double *L = features + ((size_t(j) * m + k) * nk) * 12,
                     *M = features + ((size_t(i) * m + k) * nk) * 12,
                     *R = features + ((size_t(i) * m + j) * nk) * 12;
        double a = t - u * v, b = u - t * v, c = v - t * u, h = (1 - u * u) * (1 - v * v),
               q = (1 - t * t) * (1 - v * v), r = (1 - t * t) * (1 - u * u);
        double A = 1, B = 1, C = 1, X = 0, Y = 0, Z = 0, ga[12] = {}, gb[12] = {}, gc[12] = {};
        for (int l = 0; l < nk; l++) {
          for (int s = 0; s < 12; s++) {
            ga[s] += A * L[l * 12 + s];
            gb[s] += B * M[l * 12 + s];
            gc[s] += C * R[l * 12 + s];
          }
          double d = (13. + 2 * l) / (13. + l), e = l / (13. + l);
          double na = d * a * A - e * h * X, nb = d * b * B - e * q * Y, nc = d * c * C - e * r * Z;
          X = A;
          Y = B;
          Z = C;
          A = na;
          B = nb;
          C = nc;
        }
        ga[1] += gb[4] + gc[4];
        gb[1] += ga[4] + gc[3];
        gc[1] += ga[3] + gb[3];
        const double ab = ga[5] + gb[5] + gc[7], ac = ga[6] + gb[7] + gc[5],
                     bc = ga[7] + gb[6] + gc[6], abc = ga[10] + gb[10] + gc[10];
        double da[limit], db[limit], dc[limit];
        for (int s = 0; s < nr; s++) {
          auto eval = [&](const double *p) { return p[0] + rhs[s] * (p[1] + rhs[s] * p[2]); };
          da[s] = eval(ga);
          db[s] = eval(gb);
          dc[s] = eval(gc);
        }
        prices[i].compute(u, v, da, nr, rad, coef);
        prices[j].compute(t, v, db, nr, rad, coef);
        prices[k].compute(t, u, dc, nr, rad, coef);
        double worst = -1.e60;
        const double *p0 = P + i * nr * nr, *p1 = P + j * nr * nr, *p2 = P + k * nr * nr;
        const double *s0 = S + i * nr * nr, *s1 = S + j * nr * nr, *s2 = S + k * nr * nr;
        int x0 = 0, x1 = 0, x2 = 0;
        for (int l = 0; l < nr; l++)
          for (int s = 0; s < nr; s++) {
            if (p2[l * nr + s] < -1.e10)
              continue;
            const double rl = rhs[l], rs = rhs[s];
            double w = da[l] + db[s] + p2[l * nr + s] + rl * rs * (ab + rl * ga[8] + rs * gb[8]);
            const double c1 = rl * (ac + rl * ga[9]) + rs * (bc + rs * gb[9]) +
                              rl * rs * (abc + rl * ga[11] + rs * gb[11]),
                         c2 = rl * gc[8] + rs * gc[9] + rl * rs * gc[11];
            for (int z = 0; z < nr; z++) {
              double val =
                  (w + dc[z]) + (p0[s * nr + z] + p1[l * nr + z]) + rhs[z] * (c1 + rhs[z] * c2);
              double den = max(1.2, min(90., s0[s * nr + z] + s1[l * nr + z] + s2[l * nr + s]));
              if (val > worst * den) {
                worst = val / den;
                x0 = l;
                x1 = s;
                x2 = z;
              }
            }
          }
        items[idx(i, j, k)] = {worst, {i, j, k, x0, x1, x2}};
      }
    }
  }
  for (int k = 0; k < m; k++)
    for (int j = 0; j <= k; j++)
      for (int i = 0; i <= j; i++) {
        auto a = items[idx(i, j, k)];
        if (a.value < -1.e10)
          continue;
        bool good = true;
        for (int c = max(0, k - 1); c <= min(m - 1, k + 1) && good; c++)
          for (int b = max(0, j - 1); b <= min(c, j + 1) && good; b++)
            for (int d = max(0, i - 1); d <= min(b, i + 1); d++)
              if (items[idx(d, b, c)].value > a.value) {
                good = false;
                break;
              }
        if (good)
          best.push_back(a);
      }
  sort(best.begin(), best.end(), [](auto p, auto q) { return p.value > q.value; });
  count = min(count, int(best.size()));
  for (int j = 0; j < count; j++) {
    output[j * 7] = best[j].value;
    for (int k = 0; k < 6; k++)
      output[j * 7 + 1 + k] = best[j].loc[k];
  }
  return count;
}
