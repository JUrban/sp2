// Supplementary numerical search. Invoke KR's evaluator in its anonymous namespace.
#include "edges.cc"
#include <cstdio>
#include <array>
#include <cassert>
#include <cstring>
namespace fees {
using namespace std;
struct Rule {
  double mesh, center, kind, slope, allowance;
  // kind: 0 plus,1 minus,2 difference,3..9 integer prices,
  //       10,11 plus rank on coarse and fine mesh,12 affine hinge
};
struct Input {
  int count;
  const Rule *rows;
  const double *prices;
};
struct Weight {
  double K = 0, Kt = 0;
  double rates[10]{}, deriv[10]{};
  int r = 0, z = 0;
  struct Tilt {
    double p, q, L, rate, dr;
  };
  Tilt tilts[32];
  double e[64], a[64], da[64];
  void prepare(double t, Input q) {
    for (int j = 0; j < q.count; j++) {
      Rule rj = q.rows[j];
      double price = q.prices[j];
      if (price == 0.)
        continue;
      double delta = t * rj.mesh - rj.center;
      if (abs(delta) >= 1.)
        continue;
      double rate = price * (1. - abs(delta)), dr = -price * copysign(rj.mesh, delta);
      int f = int(rj.kind);
      if (f == 14) {
        double p = rj.slope, q = rj.allowance;
        double L = (p * p + q * q) * .5 + p * q * t;
        assert(z < 32);
        tilts[z++] = {p, q, L, rate, dr};
        K += rate * L * budget;
        Kt += dr * L + rate * p * q;
        continue;
      }
      if (f == 12) {
        double h = rj.allowance;
        K += rate * h * budget;
        Kt += dr * h;
        assert(r < 64);
        e[r] = rj.slope;
        a[r] = rate;
        da[r] = dr;
        r++;
        continue;
      }
      double h = 1 + t, dh = 1;
      if (f == 13) {
        if (h > -15 * t)
          h = -15 * t, dh = -15;
        f = 0;
      }
      if (f == 2)
        h = 2 * (1 - t), dh = -2;
      if (f == 10) {
        if (h > -16 * t)
          h = -16 * t, dh = -16;
        f = 0;
      }
      if (f == 11) {
        if (h > 0.0031 - 15 * t)
          h = 0.0031 - 15 * t, dh = -15;
        f = 0;
      }
      if (f >= 3) {
        int c = f - 2;
        h = c * (c + 1 - (c + 2) * h);
        dh = -c * (c + 2);
        if (h <= 0.)
          continue;
      }
      K += rate * h * budget;
      Kt += dr * h + rate * dh;
      rates[f] += rate;
      deriv[f] += dr;
    }
  }
  template <bool grad> inline double compute(double t, double u, double v, double m, P &g) const {
    double s = u + v, h = s * s - 1 - t, d = u - v, l = d * d - 1 + t, sum = 0;
    if constexpr (grad) {
      g = P{Kt, 0, 0};
    }
    int f = s < 0;
    if (h > 0) {
      sum += rates[f] * h;
      if constexpr (grad) {
        g[0] -= m * (deriv[f] * h - rates[f]);
        double b = 2 * m * s * rates[f];
        g[1] -= b;
        g[2] -= b;
      }
      if (!f)
        for (int j = 3; j <= 9; j++)
          if (rates[j]) {
            double c = (j - 1) * h - 1 - t;
            if (c <= 0)
              continue;
            sum += rates[j] * c;
            if constexpr (grad) {
              g[0] -= m * (deriv[j] * c - j * rates[j]);
              double b = 2 * m * s * (j - 1) * rates[j];
              g[1] -= b;
              g[2] -= b;
            }
          }
    }
    if (l > 0) {
      sum += rates[2] * l;
      if constexpr (grad) {
        g[0] -= m * (deriv[2] * l + rates[2]);
        double b = 2 * m * d * rates[2];
        g[1] -= b;
        g[2] += b;
      }
    }
    if (s > 0.) {
      for (int j = 0; j < r; j++) {
        double x = 1. + e[j] * (s - 1.);
        if (x <= 0.)
          continue;
        sum += a[j] * x;
        if constexpr (grad) {
          g[0] -= m * da[j] * x;
          double b = m * e[j] * a[j];
          g[1] -= b;
          g[2] -= b;
        }
      }
    }
    for (int j = 0; j < z; j++) {
      const Tilt &a = tilts[j];
      auto add = [&](double p, double q) {
        double T = p * u + q * v;
        if (T <= 0)
          return;
        double h = T * T - a.L;
        if (h <= 0)
          return;
        sum += a.rate * h * .5;
        if constexpr (grad) {
          g[0] -= .5 * m * (a.dr * h - a.rate * p * q);
          double y = m * T * a.rate;
          g[1] -= y * p;
          g[2] -= y * q;
        }
      };
      add(a.p, a.q);
      add(a.q, a.p);
    }
    return K - m * sum;
  }
};
struct Basis {
  int n, d;
  double N;
  double *b, *F;
};
struct Probe {
  Basis B;
  Input q;
  double operator()(P a, P &g) const {
    double value = eval(B.n, B.d, B.N, B.b, B.F, 1, a, g);
    P x{-cos(pi * a[0]), -cos(pi * a[1]), -cos(pi * a[2])};
    for (int i = 0; i < 3; i++) {
      Weight w;
      P h;
      double t = x[i] = min(x[i], cap);
      w.prepare(t, q);
      value += w.compute<true>(t, x[(i + 1) % 3], x[(i + 2) % 3], B.N - 2, h);
      for (int j = 0; j < 3; j++) {
        int k = (i + j) % 3;
        g[k] += h[j] * pi * sin(pi * a[k]);
      }
    }
    return value;
  }
};
struct Peak {
  double value;
  int i, j, k;
  bool operator<(const Peak &p) const { return value > p.value; }
};
extern "C" int scan(int n, int d, double N, int count, Rule *rows, double *prices, int L, double *x,
                    double *pair, double *kernel, double *scales, int maxout, double *out) {
  Input q{count, rows, prices};
  vector<Weight> cols(L);
  for (int i = 0; i < L; i++)
    cols[i].prepare(x[i], q);
  // store only the ordered simplex
  auto at = [](int i, int j, int k) -> int {
    if (i < 0 || i > j || j > k)
      return -1;
    return i + j * (j + 1) / 2 + k * (k + 1) * (k + 2) / 6;
  };
  vector<double> value(at(L, L, L) + 2, -1e200);
  double c = (1. - 1. / (N - 1.)) / 3;
  double alpha[80], beta[80];
  for (int r = 0; r <= d; r++) {
    beta[r] = r / double(n - 3 + r);
    alpha[r] = 1 + beta[r];
  }
#pragma omp parallel for schedule(dynamic, 2)
  for (int i = 0; i < L; i++) {
    double a = x[i], h = 1 - a * a;
    for (int j = i; j < L; j++) {
      double b = x[j], f = 1 - b * b, g = h * f;
      double root = sqrt(max(0., g)), v = a * b;
      int bot = lower_bound(x + j, x + L, v - root - 1.e-14) - x,
          top = upper_bound(x + bot, x + L, v + root + 1.e-14) - x;
      const double *ij = kernel + (i * L + j) * (d + 1);
      for (int k = bot; k < top; k++) {
        double z = x[k], l = 1 - z * z, y = z - v, r = a - b * z, t = b - a * z, p = f * l,
               w = h * l;
        const double *jk = kernel + (j * L + k) * (d + 1), *ik = kernel + (i * L + k) * (d + 1);
        double A = 1, B = 1, C = 1, D = 0, E = 0, F = 0, vv = 0;
        for (int u = 0; u <= d; u++) {
          vv += ij[u] * A + jk[u] * B + ik[u] * C;
          double U = y * alpha[u] * A - g * beta[u] * D, V = r * alpha[u] * B - p * beta[u] * E,
                 W = t * alpha[u] * C - w * beta[u] * F;
          D = A;
          E = B;
          F = C;
          A = U;
          B = V;
          C = W;
        }
        P stub;
        double add = cols[i].compute<false>(a, b, z, N - 2, stub) +
                     cols[j].compute<false>(b, a, z, N - 2, stub) +
                     cols[k].compute<false>(z, a, b, N - 2, stub);
        double cost = (c * vv + (pair[i] + pair[j] + pair[k]) / 3 + add);
        value[at(i, j, k)] = cost * (N - 1.) * (N - 1.) * 3 /
                             clamp(scales[i] + scales[j] + scales[k] - vv, 1.2, 90.);
      }
    }
  }
  vector<Peak> pool;
  for (int k = 0; k < L; k++)
    for (int j = 0; j <= k; j++)
      for (int i = 0; i <= j; i++) {
        double v = value[at(i, j, k)];
        if (v < -1.e10)
          continue;
        for (int a = max(i - 1, 0); a <= i + 1; a++)
          for (int b = max(j - 1, a); b <= j + 1; b++)
            for (int h = max(k - 1, b); h <= min(k + 1, L - 1); h++)
              if (v < value[at(a, b, h)])
                goto reject;
        pool.push_back({v, i, j, k});
      reject:;
      }
  int len = min((int)pool.size(), maxout);
  partial_sort(pool.begin(), pool.begin() + len, pool.end());
  for (int i = 0; i < len; i++) {
    Peak a = pool[i];
    out[4 * i] = x[a.i];
    out[4 * i + 1] = x[a.j];
    out[4 * i + 2] = x[a.k];
    out[4 * i + 3] = a.value;
  }
  return len;
}
// Constrained simplex in angle coordinates. The initial simplex also covers
// directions going into a face at an angular boundary.
struct V {
  P x;
  double value;
  bool operator<(const V &p) const { return value > p.value; }
};
V climb(Probe f, P x, int its, double eps) {
  P g;
  auto score = [&](P w) {
    P z = project(w);
    return V{z, f(z, g)};
  };
  V z = score(x);
  if (!its)
    return z;
  array<V, 4> v;
  v[0] = z;
  for (int i = 0; i < 3; i++) {
    P l = x, r = x;
    l[i] -= eps;
    r[i] += eps;
    if (x[i] > phim-1e-10)
      v[i + 1] = score(l);
    else if (x[i] < 1.e-10)
      v[i + 1] = score(r);
    else
      v[i + 1] = min(score(l), score(r));
  }
  for (int it = 0; it < its; it++) {
    sort(v.begin(), v.end());
    if (it % 5 == 1 && norm(v[0].x - v[3].x) < 1.e-10 && norm(v[1].x - v[2].x) < 1.e-10)
      break;
    P c = (v[0].x + v[1].x + v[2].x) * (1. / 3);
    P dir = c - v[3].x;
    V a = score(c + dir);
    if (a < v[0])
      v[3] = min(a, score(c + dir * 2.));
    else if (a < v[2])
      v[3] = a;
    else {
      V b = score(c + dir * (a < v[3] ? .5 : -.5));
      if (b < min(v[3], a))
        v[3] = b;
      else
        for (int j = 1; j <= 3; j++)
          v[j] = score((v[j].x + v[0].x) * .5);
    }
  }
  return *min_element(v.begin(), v.end());
}
extern "C" void maximize_prices(int n, int d, double N, int count, Rule *rows, double *prices,
                                double *b, double *F, int L, double *x, double *y, int its,
                                double eps) {
  Probe f{{n, d, N, b, F}, {count, rows, prices}};
#pragma omp parallel for schedule(dynamic, 3)
  for (int i = 0; i < L; i++) {
    P z;
    for (int j = 0; j < 3; j++)
      z[j] = acos(clamp(-x[3 * i + j], -cap, 1.)) / pi;
    V r = climb(f, z, its, eps);
    sortP(r.x);
    for (int j = 0; j < 3; j++)
      y[4 * i + j] = min(cap, -cos(pi * r.x[j]));
    y[4 * i + 3] = r.value;
  }
}
} // namespace fees
