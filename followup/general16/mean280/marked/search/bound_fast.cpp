#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include <limits>
#include <cstring>

using namespace std;
struct Model {
  static constexpr int maxd = 32, maxq = 48;
  int d, nr, deg;
  const double *u, *params, *M;
  double w;
  int power;
  double threshold;
  using P = array<double, 3>;
  struct Pair {
    double x, base, KK;
    bool mark;
    int n;
    double h[maxq], a[maxq];
    int k[maxq];
    double T[maxd], U[maxd * maxd];
  };
  void fill(double x, Pair &p) const {
    p.mark = x > 1;
    if (p.mark)
      x -= 2;
    p.x = x;
    p.n = 0;
    const double *zeta = u + 2 * (deg + 1);
    double A = zeta[0], C = zeta[1], W = zeta[2];
    int nt = zeta[3] + .1;
    const double *node = zeta + 4, *price = node + nt;
    double theta = 0;
    if (p.mark)
      theta = price[nt];
    else if (x >= node[0] && x <= node[nt - 1]) {
      int k = std::min(nt - 1, int(std::upper_bound(node, node + nt, x) - node));
      double r = (x - node[k - 1]) / (node[k] - node[k - 1]);
      theta = price[k - 1] + r * (price[k] - price[k - 1]);
    }
    p.KK = threshold * theta;
    const double *ux = u + int(p.mark) * (deg + 1);
    double y = (4 * x + 1) / 3, s = ux[0];
    double lo = 1, t = y;
    for (int i = 1; i <= deg; i++) {
      s += ux[i] * t;
      double v = 2 * y * t - lo;
      lo = t;
      t = v;
    }
    double D = (C - A) * (C - A) / (2 * (1 - C)), L = 2 * A * A / max(1 + x, 1.e-20);
    double U = 0, Y = 2 * A * A / (C + D) - 1;
    if (x < Y - 1.e-12)
      U = min(15., floor((1 - C) / (L - C) + 1.e-9));
    else {
      double t = max(0., (C - L + D) / (1 - L - D));
      U = x <= 1. / 3 ? 14 * (1 - t) * (2 + 15 * t) / (1 - 14 * t * t)
                      : 28 * (1 - t) * (1 + 16 * t) / (1 + 2 * t - 16 * t * t);
    }
    double val =
        W > 0 ? clamp(1 - (.5 - x) / W, 0., 1.)
              : (W < 0 ? max(double(p.mark), -W * max(0., 1 - (.5 - x) / .16)) : double(p.mark));
    p.base = s + val + U * theta;
    for (int i = 0; i < nr; i++) {
      const double *r = params + 5 * i;
      double g = (1 - abs(r[1] * x - r[2])) * r[4];
      if (!(g > 0))
        continue;
      int k = int(r[0]);
      double a = r[3], b = 1 + x, c = 1 - x;
      double h = 0;
      if (k == 0)
        h = max(0., min(b, -15 * x));
      else if (k == 1)
        h = b;
      else if (k == 2)
        h = 2 * c;
      else if (k == 3)
        h = (a - 2) * max(0., a - 1 - a * b);
      else if (k == 4) {
        double limit = (1. - 1 / a) * (1. - 1 / a);
        h = b < limit ? min(16., floor(b / (limit - b) + 1.e-8)) : 7000.;
      }
      p.base += h * g;
      int j = p.n++;
      p.h[j] = threshold * g;
      p.a[j] = a;
      p.k[j] = k;
    }
    p.T[0] = p.mark ? 6. : 0.;
    p.T[1] = 1;
    p.T[2] = y;
    for (int j = 3; j <= d + 1; j++)
      p.T[j] = 2 * y * p.T[j - 1] - p.T[j - 2];
    const double *g = M;
    for (int k = 0; k <= d; k++) {
      int n = d - k + 2;
      double *v = p.U + k * maxd;
      for (int j = 0; j < n; j++) {
        double q = 0;
        for (int l = 0; l < n; l++)
          q += p.T[l] * g[l];
        g += n;
        v[j] = q;
      }
    }
  }
  inline double price(const Pair &p, double u, double v) const {
    double S = u + v, D = u - v, H = 1 + p.x, W = 1 - p.x;
    double xp = S > 0 ? S * S : 0, xm = S < 0 ? S * S : 0;
    double a = p.base;
    for (int i = 0; i < p.n; i++) {
      double val;
      switch (p.k[i]) {
      case 0:
        val = xp - H;
        break;
      case 1:
        val = xm - H;
        break;
      case 2:
        val = D * D - W;
        break;
      case 3:
        val = (p.a[i] - 1) * xp - p.a[i] * H;
        break;
      default:
        val = 1 - p.a[i] * (1 - S);
      }
      a -= p.h[i] * max(0., val);
    }
    return a;
  }
  inline void create(const Pair &a, const Pair &b, double *y) const {
    for (int k = 0; k <= d; k++) {
      const double *w = a.U + k * maxd;
      double s = 0.;
      for (int l = 0; l <= d - k + 1; l++)
        s += w[l] * b.T[l];
      y[k] = s;
    }
  }
  inline double harmonic(double x, double y, double z, const double *g) const {
    double s = x - y * z;
    double b = (1 - y * y) * (1 - z * z);
    double t = g[0] + s * g[1], u = 1, v = s;
    for (int i = 1; i < d; i++) {
      double w = ((2 * i + 13) * s * v - i * b * u) / (13 + i);
      t += w * g[i + 1];
      u = v;
      v = w;
    }
    return t;
  }
  inline double val(const Pair &a, const Pair &b, const Pair &c, const double *bc, const double *ca,
                    const double *ab) const {
    double x = a.x, y = b.x, z = c.x;
    return (-(b.mark && c.mark ? a.KK : 0.) - (a.mark && c.mark ? b.KK : 0.) -
            (a.mark && b.mark ? c.KK : 0.) + price(a, y, z) + price(b, z, x) + price(c, x, y) +
            harmonic(x, y, z, bc) + harmonic(y, x, z, ca) + harmonic(z, x, y, ab)) /
           3.;
  }
  double self(P r) const {
    Pair a, b, c;
    fill(r[0], a);
    fill(r[1], b);
    fill(r[2], c);
    double f[maxd], g[maxd], h[maxd];
    create(b, c, f);
    create(c, a, g);
    create(a, b, h);
    return val(a, b, c, f, g, h);
  }
  void cube(int n, const double *t, double *v) const {
    vector<Pair> points(n);
    vector<double> mat(n * n * (d + 1));
    auto get = [&](int i, int j) { return mat.data() + (i * n + j) * (d + 1); };
    for (int i = 0; i < n; i++)
      fill(t[i], points[i]);
    for (int i = 0; i < n; i++)
      for (int j = i; j < n; j++)
        create(points[i], points[j], get(i, j));
    for (int i = 0; i < n; i++)
      for (int j = i; j < n; j++) {
        auto ab = get(i, j);
        double a = points[i].x, b = points[j].x;
        double pre = 1 - a * a - b * b, prod = 2 * a * b;
        for (int k = j; k < n; k++) {
          double c = points[k].x;
          if (pre + c * (prod - c) < -1.e-10)
            continue;
          v[(i * n + j) * n + k] = val(points[i], points[j], points[k], get(j, k), get(i, k), ab);
        }
      }
  }
  void curve(P &r, int k, double x) const {
    double u = r[(k + 1) % 3], v = r[(k + 2) % 3];
    if (u > 1)
      u -= 2;
    if (v > 1)
      v -= 2;
    double radius = sqrt(max(0., (1 - u * u) * (1 - v * v)));
    double a = this->u[2 * (deg + 1)], c = this->u[2 * (deg + 1) + 1], add = r[k] > 1 ? 2 : 0;
    r[k] = add +
           min(add ? c : a, max(add ? a : -1., max(u * v - radius, min(u * v + radius, x - add))));
  }

  void runboundary(double *v, int n, int count) const {
    for (int i = 0; i < n; i++) {
      double *x = v + i * 4;
      P r{x[0], x[1], x[2]};
      double best = self(r);
      double a = u[2 * (deg + 1)], c = u[2 * (deg + 1) + 1], h = .028;
      for (int j = 0; j < count; j++) {
        for (int k = 0; k < 3; k++) {
          int l = (k + 1) % 3, m = (k + 2) % 3;
          double A = r[k] - (r[k] > 1 ? 2 : 0), B = r[l] - (r[l] > 1 ? 2 : 0),
                 C = r[m] - (r[m] > 1 ? 2 : 0);
          double t = acos(clamp(B, -1., 1.)), p = acos(clamp(C, -1., 1.)) * (A < B * C ? -1 : 1);
          for (double eps : {-h, h}) {
            double y = cos(t + eps), z = cos(p + eps);
            if (r[l] > 1) {
              if (y < a || y > c)
                continue;
              y += 2;
            } else if (y > a)
              continue;
            if (r[m] > 1) {
              if (z < a || z > c)
                continue;
              z += 2;
            } else if (z > a)
              continue;
            P q = r;
            q[l] = y;
            q[m] = z;
            double val = self(q);
            if (val > best) {
              best = val;
              r = q;
            }
          }
        }
        h *= .70;
      }
      sort(r.begin(), r.end());
      copy(r.begin(), r.end(), x);
      x[3] = best;
    }
  }
  void refine(double *source, int n, int steps) const {
    for (int i = 0; i < n; i++) {
      double *p = source + i * 4;
      P r{p[0], p[1], p[2]};
      double best = self(r), h = .027;
      for (int it = 0; it < steps; it++) {
        for (int k = 0; k < 3; k++) {
          P y = r, z = r;
          double a = r[k];
          curve(y, k, a - h);
          curve(z, k, a + h);
          double f = self(y), g = self(z);
          auto test = [&](double v, P q) {
            if (v > best) {
              best = v;
              r = q;
            }
          };
          double l = y[k] - a, t = z[k] - a;
          if (l < -1.e-12 && t > 1.e-12) {
            double A = (f - best) / l, B = (g - best) / t;
            if (B < A) {
              double x = (l * B - t * A) / ((B - A) * 2);
              if (x > l && x < t) {
                P q = r;
                q[k] = a + x;
                test(self(q), q);
              }
            }
          }
          test(f, y);
          test(g, z);
        }
        h *= .67;
      }
      sort(r.begin(), r.end());
      copy(r.begin(), r.end(), p);
      p[3] = best;
    }
  }
};
extern "C" void compute(int d, int nr, int deg, double *u, double *p, double *M, double w,
                        int power, double threshold, int n, double *t, double *out, int steps) {
  Model A{d, nr, deg, u, p, M, w, power, threshold};
  if (steps < 0)
    A.runboundary(out, n, -steps - 1);
  else if (steps > 0)
    A.refine(out, n, steps);
  else
    A.cube(n, t, out);
}
extern "C" int locations(int n, const double *q, int *out, int maxcount) {
  int m = 0, step = n * n;
  for (int i = 0; i < n; i++)
    for (int j = i; j < n; j++)
      for (int k = j; k < n; k++) {
        int u = (i * n + j) * n + k;
        double t = q[u];
        if (t < -1.e11)
          continue;
        if (i > 0 && q[u - step] > t)
          continue;
        if (k + 1 < n && q[u + 1] > t)
          continue;
        if (i < j && (q[u + step] > t || q[u - n] > t))
          continue;
        if (j < k && (q[u + n] > t || q[u - 1] > t))
          continue;
        bool good = true;
        for (int a = max(i - 1, 0); a <= min(n - 1, i + 1) && good; a++)
          for (int b = max(j - 1, a); b <= min(n - 1, j + 1) && good; b++)
            for (int c = max(k - 1, b); c <= min(n - 1, k + 1) && good; c++)
              if (q[(a * n + b) * n + c] > t)
                good = false;
        if (good && m < maxcount)
          out[m++] = u;
      }
  return m;
}
