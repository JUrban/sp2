// Mixed-radius angular sign check. The polynomial and allowance data
// are supplied by exact.py. Coordinates cycle with the subdivision depth.
// Uses integer upper bounds, including when reducing local Bernstein degrees.
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
#include <omp.h>
using namespace std;

using Z = __int128;
using I = int64_t;
constexpr I U = I(1) << 29;
I norms[3], lengths[3], weights[3];
constexpr int MAXD = 52;
constexpr int LOCAL = 7;
constexpr int MAXLEVEL = 84;
constexpr Z L = (Z(1) << 114);
using Line = array<Z, 2 * MAXD + 1>;
using Rect = array<pair<I, I>, 3>;
using Edges = array<Line, 3>;
using Tensor = vector<Z>;
int d0, mode, other;
bool diagnose;
atomic<unsigned long long> mixed{}, nodes{}, planes{}, approximations{}, reduced_cells{}, bad{};
atomic<bool> stop_search{false};
void check(bool a) {
  if (!a) {
    cerr << "internal condition failed\n";
    abort();
  }
}
Z up(Z a, Z b) { return a / b + (a % b > 0); }
Z down(Z a, Z b) { return a / b - (a % b < 0); }
Z half(Z a) { return (a + 1) >> 1; }
I integer() {
  I v;
  check(bool(cin >> v));
  return v;
}
Z big() {
  string s;
  check(bool(cin >> s));
  bool neg = s[0] == '-';
  Z x = 0;
  check(s.size() > neg);
  for (size_t j = neg; j < s.size(); j++) {
    int z = s[j] - '0';
    check(z >= 0 && z <= 9 && x < L);
    x = x * 10 + z;
  }
  check(x < L);
  return neg ? -x : x;
}
struct Price {
  I mesh, pos, p, kind, e, limit;
  // Square positive sum (0), negative sum (1), signed difference (2,3),
  // integer strengthening for r=1..7 (4..10), linear ramp (11),
  // tilted projection (12) with e,limit the signed coefficients in units of 1/64.
};
vector<Price> charges;
void read_prices() {
  other = integer();
  check(1 <= other && other <= 9998 && integer() == 16);
  auto add = [](I mesh, I pos, I v, I k, I e = 0, I count = 0) {
    check(v >= 0 && v <= (I(1) << 40) && v * other <= (I(1) << 53));
    check(e >= 0 && e <= 256 && count >= 0 && count <= other);
    if (v)
      charges.push_back({mesh, pos, v, k, e, count});
  };
  auto row = [&](I mesh, I l, I r, I k) {
    for (int j = l; j <= r; j++) {
      I p = integer();
      add(mesh, j, p, k);
      if (k == 2)
        add(mesh, j, p, 3);
    }
  };
  row(16, -15, -1, 0);
  row(16, -15, 8, 1);
  row(16, 1, 8, 2);
  row(16, -9, -5, 4);
  row(16, -6, -3, 5);
  row(16, -5, -3, 6);
  row(16, -4, -2, 7);
  row(16, -3, -2, 8);
  row(16, -3, -2, 9);
  row(16, -2, -1, 10);
  vector<I> a;
  for (int k = 0; k < 159; k++)
    a.push_back(integer());
  int j = 0;
  for (int e : {16, 64, 256})
    for (int t = -30; t <= 22; t++)
      add(64, t, a[j++], 11, e, integer());
  a.clear();
  for (int k = 0; k < 72; k++)
    a.push_back(integer());
  for (int t = -75; t <= -4; t++) {
    I e = integer();
    I limit = integer();
    add(128, t, a[t + 75], 11, e, limit);
  }
  row(64, -37, -1, 0);
  row(64, -63, 4, 1);
  row(64, 1, 32, 2);
  check(integer() == 0);
  if (mode == 2) {
    I count = integer();
    check(count > 0 && count <= 1024);
    for (I idx = 0; idx < count; ++idx) {
      I d = integer(), v = integer(), p = integer(), q = integer(), w = integer();
      check((d == 16 || d == 64 || d == 128) && v >= -d && v <= d / 2);
      check(-96 <= p && p <= 96 && -96 <= q && q <= 96 && p && q);
      check(w > 0 && w <= (I(1) << 40) && w * other <= (I(1) << 53));
      charges.push_back({d, v, w, 12, p, q});
      charges.push_back({d, v, w, 12, q, p});
    }
  }
  check(integer() == 0);
  string end;
  check(!(cin >> end));
}
struct Plane {
  Z base = 0;
  Z slopes[3] = {};
  void slope(int col, Z val, bool reverse) {
    if (reverse) {
      base += val;
      slopes[col] -= val;
    } else
      slopes[col] += val;
  }
};
// Each price is bounded separately. Use the chord of a convex allowance,
// a tangent below the convex charge, and degree (2,1) Bernstein coefficients
// on each linear piece of a hat. Round only outwards.
Plane allowance(const Rect &box, int depth, bool &crossing, bool invert = false) {
  Plane g;
  for (int i = 0; i < 3; i++) {
    auto [a, b] = box[i];
    int j = (i + 1) % 3, k = (i + 2) % 3;
    int left = (i + depth) % 3, right = (left + 1) % 3, third = (left + 2) % 3;
    I Q = (norms[left] + norms[right]) / 2;
    I avail = (other + 2) * 1000 - weights[left] - weights[right];
    for (auto R : charges) {
      I center = (U / R.mesh) * R.pos, step = U / R.mesh;
      if (a >= center + step || b <= center - step)
        continue;
      I kind = R.kind;
      bool tilt = kind == 12;
      I wj = tilt ? abs(R.e) : 1, wk = tilt ? abs(R.limit) : 1;
      bool revj = kind == 1 || kind == 3 || (tilt && R.e < 0);
      bool revk = kind == 1 || kind == 2 || (tilt && R.limit < 0);
      I uj = wj * (box[j].second - box[j].first), uk = wk * (box[k].second - box[k].first);
      I s0 =
          wj * (revj ? -box[j].second : box[j].first) + wk * (revk ? -box[k].second : box[k].first);
      I s1 = s0 + uj + uk;
      I r = (kind >= 4 && kind <= 10) ? kind - 3 : 0;
      I A = r + 1, B = r ? r + 2 : 1, sign = (kind == 2 || kind == 3) ? -1 : 1;
      if (r && B * (Q + a) >= A * U)
        continue;
      // On the positive-sum supports either affine rank bound holds throughout the hat.
      I t0 = (a + b) / 2;
      Z p = max(I(0), (s0 + s1) / 2);
      bool ramp = kind == 11;
      if (tilt)
        sign = R.e * R.limit;
      auto square = [&](I t) -> Z {
        return tilt ? ((Z(wj * wj) * norms[right] + Z(wk * wk) * norms[left]) * U) / 2 +
                          Z(sign) * t * U
                    : Z(U) * (Q + sign * t);
      };
      bool choose = ramp ? U + R.e * ((s0 + s1) / 2 - U) > 0 : A * p * p > B * square(t0);
      bool uncertain;
      if (ramp) {
        uncertain = U + R.e * (s0 - U) <= 0 && U + R.e * (s1 - U) > 0;
      } else {
        Z mx = max(I(0), s1), mn = max(I(0), s0);
        uncertain = A * mx * mx > B * square(sign > 0 ? a : b) &&
                    A * mn * mn <= B * square(sign > 0 ? b : a);
      }
      if (uncertain) {
        crossing = true;
        if (invert)
          choose = !choose;
      }
      I rank = (mode || R.mesh == 64) ? 15 : 16;

      bool cut = (kind == 0 && Q + t0 > rank * (U - Q - t0));
      // Choose rank on a pair iff L>15/16, independently of the third radius.
      // On a straddling box either affine budget is an upper bound for
      // the smaller one. Discard the extra projection factor there.
      bool strong = tilt || (kind >= 1 && kind <= 3) || (kind == 0 && Q + b <= rank * (U - Q - b));
      // 'vertex' uses a possibly different argument for the hat and the cost.
      // Fixed-point precision is 34 after rounding the latter upwards.
      auto vertex = [&](I at, I t, I s) -> Z {
        I h = U - R.mesh * abs(at - center);
        if (h <= 0)
          return 0;
        Z H = square(t);
        Z q = ramp  ? R.limit * Z(U) * U
              : cut ? Z(rank) * (U - Q - t) * U
              : r   ? r * max(Z(0), A * Z(U) * U - B * H)
                    : H;
        q = up(q * 1000 * other, avail);
        if (choose) {
          Z fee = ramp ? Z(U) * (U + R.e * (s - U)) : A * p * (2 * s - p) - B * H;
          Z extra = -other * fee;
          if (strong)
            extra = up(extra * U, 2 * norms[third] - U);
          q += up(extra * 1000, weights[third]);
        }
        // Tilted directions have scale 64 and we average two orders.
        int shift = tilt ? 37 : 24;
        Z scaled = (q + (Z(1) << shift) - 1) >> shift;
        return (scaled * R.p * h + (Z(1) << 63) - 1) >> 63;
      };
      Z f0 = vertex(a, a, s0), f1 = vertex(a, a, s1), g0 = vertex(b, b, s0), g1 = vertex(b, b, s1);
      Z dt = (g0 + g1 - f0 - f1) / 2, ds = (f1 + g1 - f0 - g0) / 2;
      Z cost = max(max(f0, f1 - ds), max(g0, g1 - ds) - dt);
      for (I x = a; x < b;) {
        I y = b;
        for (I kn : {center - step, center, center + step})
          if (x < kn)
            y = min(y, kn);
        if (x >= center - step && y <= center + step) {
          Z delta = down(dt * (x + y - 2 * a), 2 * (b - a));
          Z d1 = down(dt * (y - a), b - a);
          Z left_shift = down(dt * (x - a), b - a);
          for (int end = 0; end < 2; end++) {
            I s = end ? s1 : s0;
            Z m = half(vertex(x, y, s) + vertex(y, x, s)) - delta;
            Z left = vertex(x, x, s) - left_shift, right = vertex(y, y, s) - d1;
            cost = max(cost, max(max(left, right), m) - end * ds);
          }
        }
        x = y;
      }
      g.base += cost;
      g.slope(i, dt, false);
      g.slope(j, up(ds * uj, uj + uk), revj);
      g.slope(k, up(ds * uk, uj + uk), revk);
    }
  }
  return g;
}
// Lower-degree upper polynomial in each coordinate. Use integer elevation
// coefficients to validate the proposed degree-7 line at the original degree.
I bin[2 * MAXD + 1][LOCAL + 1];
void binomial() {
  for (int i = 0; i <= 2 * MAXD; ++i) {
    bin[i][0] = 1;
    for (int j = 1; j <= LOCAL && j <= i; ++j)
      bin[i][j] = bin[i - 1][j] + bin[i - 1][j - 1];
  }
}
template <class T> void local_line(const T *p, int d, Z *ans) {
  constexpr int h = LOCAL + 1;
  Z z[h];
  for (int half = 0; half <= 1; ++half) {
    int dir = half ? -1 : 1;
    int i = half ? d : 0, j = half ? LOCAL : 0;
    Z differences[4];
    for (int a = 0; a < 4; a++)
      differences[a] = p[i + dir * a];
    for (int a = 0; a < 4; a++)
      z[j + dir * a] = 0;
    for (int r = 0; r < 4; r++) {
      Z v = (differences[0] * bin[d][r]) / bin[LOCAL][r];
      for (int a = r; a < 4; a++)
        z[j + dir * a] += bin[a][r] * v;
      for (int a = 0; a < 3 - r; a++)
        differences[a] = differences[a + 1] - differences[a];
    }
  }
  Z deficit = 0;
  for (int i = 0; i <= d; i++) {
    Z err = Z(p[i]) * bin[d][LOCAL];
    for (int r = 0; r <= LOCAL; ++r)
      err -= z[r] * (bin[i][r] * bin[d - i][LOCAL - r]);
    deficit = max(deficit, err);
  }
  Z bump = up(deficit, bin[d][LOCAL]);
  for (int r = 0; r <= LOCAL; r++)
    ans[r] = z[r] + bump;
}
template <class S> bool bounded(const S &a, int exponent) {
  Z z = Z(1) << exponent;
  for (auto x : a)
    if (x >= z || x <= -z)
      return false;
  return true;
}
template <class T> Tensor local_tensor(const vector<T> &ten, int d) {
  // Transform last coordinate, put it first, repeat twice.
  int l = d + 1;
  auto reduce = [&](const auto &a, Tensor &b) {
    int n = a.size() / l;
    b.resize(n * (LOCAL + 1));
    for (int i = 0; i < n; ++i) {
      Z q[LOCAL + 1];
      local_line(&a[i * l], d, q);
      for (int j = 0; j <= LOCAL; j++)
        b[i + j * n] = q[j];
    }
  };
  Tensor x, y;
  if (!bounded(ten, 71))
    return {};
  reduce(ten, x);
  if (!bounded(x, 71))
    return {};
  reduce(x, y);
  if (!bounded(y, 71))
    return {};
  reduce(y, x);
  return x;
}
struct Tile {
  Rect bounds;
  Edges edges;
  int level = 0;
  // Rotate (0,1,2) once after each split.
  // Sort axes only within a class of equal opposite labels.
  bool valid() const {
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        if ((level + i) % 3 < (level + j) % 3 && bounds[i].first > bounds[j].second &&
            norms[(level + i + 2) % 3] == norms[(level + j + 2) % 3] &&
            weights[(level + i + 2) % 3] == weights[(level + j + 2) % 3])
          return false;
    return true;
  }
  pair<Tile, Tile> halves(int edge_degree) const {
    Tile x{}, y{};
    x.level = y.level = level + 1;
    for (int j = 0; j < 2; j++) {
      x.bounds[j] = y.bounds[j] = bounds[j + 1];
      x.edges[j] = y.edges[j] = edges[j + 1];
    }
    I a = bounds[0].first, b = bounds[0].second;
    check((a + b) % 2 == 0 && a < b);
    x.bounds[2] = {a, (a + b) / 2};
    y.bounds[2] = {(a + b) / 2, b};
    Line h = edges[0];
    for (int i = 0; i <= edge_degree; i++) {
      x.edges[2][i] = h[0];
      y.edges[2][edge_degree - i] = h[edge_degree - i];
      for (int j = 0; j < edge_degree - i; j++)
        h[j] = half(h[j] + h[j + 1]);
    }
    return {x, y};
  }
};
// An interval is discarded if even the largest possible determinant is negative.
bool outside(const Rect &r, int depth) {
  auto maxsq = [](I l, I h) -> Z { return l > 0 ? Z(l) * l : h < 0 ? Z(h) * h : 0; };
  Z upper = Z(norms[0]) * norms[1] * norms[2];
  for (int axis = 0; axis < 3; axis++) {
    int i = (axis + depth) % 3;
    auto [l, h] = r[axis];
    if (h < -2 * lengths[i] * lengths[(i + 1) % 3])
      return true;
    upper -= norms[(i + 2) % 3] * maxsq(l, h);
  }
  Z v = -Z(U) * U * U;
  for (auto x : {r[0].first, r[0].second})
    for (auto y : {r[1].first, r[1].second})
      for (auto z : {r[2].first, r[2].second})
        v = max(v, Z(x) * y * z);
  return upper + 2 * v < 0;
}
// Univariate upper line at degree d via discrete convexity and binomial variance.
Line bounded_line(const Line &src, int d, bool low) {
  if (low)
    return src;
  Z c = 0;
  for (int i = 1; i < 2 * d; i++)
    c = max(c, src[i] + src[i] - src[i + 1] - src[i - 1]);
  Line q{};
  for (int i = 0; i <= d; i++)
    q[i] = src[2 * i] + up(c * i * (d - i), d - 1);
  return q;
}
template <class T> bool dominates(const vector<T> &t, const Tile &box, int d, bool low) {
  bool crossing = false;
  auto plane = allowance(box.bounds, box.level, crossing);
  Edges w;
  for (int i = 0; i < 3; i++) {
    w[i] = bounded_line(box.edges[i], d, low);
    for (int j = 0; j <= d; j++)
      w[i][j] += up(plane.slopes[i] * j, d);
  }
  int l = d + 1;

  bool need_gram = false;
  int idx = 0;
  for (int i = 0; i < l; i++)
    for (int j = 0; j < l; j++) {
      Z h = w[0][i] + w[1][j] + plane.base;
      for (int k = 0; k < l; k++) {
        Z value = t[idx++] + h + w[2][k];
        if (value > 0) {
          need_gram = true;
          goto next;
        }
      }
    }
next:
  if (!need_gram)
    return true;
  // Near a nonsmooth cap price, try a convex combination of two
  // upper polynomials. Intersect all intervals for their common ratio.
  if (crossing && box.level >= 21) {
    auto alt = allowance(box.bounds, box.level, crossing, true);
    Edges v;
    for (int i = 0; i < 3; i++) {
      v[i] = bounded_line(box.edges[i], d, low);
      for (int j = 0; j <= d; j++)
        v[i][j] += up(alt.slopes[i] * j, d);
    }
    Z lim = Z(1) << 62;
    Z lo = 0, ld = 1, hi = 1, hd = 0;
    idx = 0;
    for (int i = 0; i < l; i++)
      for (int j = 0; j < l; j++) {
        Z e = plane.base + w[0][i] + w[1][j], f = alt.base + v[0][i] + v[1][j];
        for (int k = 0; k < l; k++) {
          Z u1 = e + t[idx] + w[2][k], u2 = f + t[idx] + v[2][k];
          ++idx;
          if (u1 > 0 && u2 > 0)
            goto bypass;
          if (u1 <= 0 && u2 <= 0)
            continue;
          if (u1 >= lim || u1 <= -lim || u2 >= lim || u2 <= -lim)
            goto bypass;
          if (u1 > 0 && u1 * ld > -u2 * lo)
            lo = u1, ld = -u2;
          if (u2 > 0 && (-u1) * hd < u2 * hi)
            hi = -u1, hd = u2;
          if (lo * hd > hi * ld)
            goto bypass;
        }
      }
    ++mixed;
    return true;
  }
bypass:
  // Bernstein ordinates of the Gram determinant, rounded UP after
  // multiplication by (d-1)(dU)^3/2^54. Test one rational multiplier.
  Z X[3][MAXD + 1], S[3][MAXD + 1];
  Z c3 = Z(d) * d * d * norms[0] * norms[1] * norms[2];
  for (int k = 0; k < 3; k++) {
    auto [a, b] = box.bounds[k];
    for (int j = 0; j <= d; j++) {
      X[k][j] = Z(d - j) * a + Z(j) * b;
      Z s = Z(a) * a * (d - j) * (d - j - 1) + Z(b) * b * j * (j - 1) + 2 * Z(a) * b * j * (d - j);
      S[k][j] = s * norms[(k + box.level + 2) % 3] * d * d;
    }
  }
  Z high = Z(1) << 64, delta = Z(1) << 54;
  Z num = 0, den = 1;
  for (int pass = 0; pass < 2; pass++) {
    idx = 0;
    for (int i = 0; i < l; i++)
      for (int j = 0; j < l; j++) {
        Z h = w[0][i] + w[1][j] + plane.base;
        Z a = (d - 1) * c3 - S[0][i] - S[1][j], b = 2 * (d - 1) * X[0][i] * X[1][j];
        for (int k = 0; k < l; k++) {
          Z value = t[idx++] + h + w[2][k];
          if (!pass && value <= 0)
            continue;
          Z gram = (a + b * X[2][k] - S[2][k] + delta - 1) >> 54;
          if (!pass) {
            if (gram >= 0 || value >= high)
              return false;
            if (value * den > num * (-gram))
              num = value, den = -gram;
          } else if (gram > 0 && value > -high && value * den + gram * num > 0)
            return false;
          else if (gram > 0 && value <= -high && (-high) * den + gram * num > 0)
            return false;
        }
      }
  }
  ++planes;
  return true;
}
// Split parallel univariate polynomials along the leading axis in place.
template <class T> void subdivision(vector<T> &t, int d, vector<T> &left, vector<T> &right) {
  int h = d + 1, m = h * h;
  left.resize(t.size());
  right.resize(t.size());
  for (int r = 0; r <= d; r++) {
    int count = (d - r) * m;
    for (int j = 0; j < m; j++) {
      left[h * j + r] = t[j];
      right[h * j + (d - r)] = t[count + j];
    }
    for (int j = 0; j < count; j++) {
      t[j] = (t[j] + t[j + m] + 1) >> 1;
    }
  }
}
bool use_approx = true;
template <class T> bool visit(vector<T> &, const Tile &, bool);
template <class T> bool visit(vector<T> &t, const Tile &box, bool low) {
  if (stop_search)
    return false;
  if (!box.valid() || outside(box.bounds, box.level))
    return true;
  int d = low ? LOCAL : d0;
  if constexpr (sizeof(T) > 8) {
    if (bounded(t, 61)) {
      vector<I> a(t.begin(), t.end());
      return visit(a, box, low);
    }
  }
  auto now = ++nodes;
  if (now % 250000 == 0 && getenv("REPORT")) {
#pragma omp critical
    {
      cerr << "progress " << now << " planes " << planes << " local " << approximations << " low "
           << reduced_cells << " depth " << box.level << " ";
      for (auto h : box.bounds)
        cerr << double(h.first) / U << " ";
      cerr << endl;
    }
  }
  if (low)
    ++reduced_cells;
  if (dominates(t, box, d, low))
    return true;
  int depth = box.level;
  if (!low && use_approx &&
      (depth == 15 || depth == 18 || depth == 21 || depth == 24 || depth == 27)) {
    bool suitable = true;
    for (const auto &r : box.edges)
      if (!bounded(r, 71))
        suitable = false;
    if (suitable) {
      Tensor a = local_tensor(t, d);
      if (!a.empty()) {
        Tile q = box;
        for (int k = 0; k < 3; k++)
          local_line(box.edges[k].data(), 2 * d, q.edges[k].data());
        if (visit(a, q, true)) {
          ++approximations;
          return true;
        }
      }
    }
  }
  if (low && depth >= 66)
    return false;
  if (depth == MAXLEVEL || (diagnose && depth == 39)) {
    ++bad;
    if (!diagnose)
      stop_search = true;
#pragma omp critical
    {
      for (auto [a, b] : box.bounds)
        cerr << ' ' << I(8) * (a + b);
      cerr << '\n';
    }
    return diagnose;
  }
  auto [u, v] = box.halves(low ? d : 2 * d);
  // Save workspaces at this depth without sharing them across threads.
  static thread_local array<vector<T>, MAXLEVEL> a, b;
  subdivision(t, d, a[depth], b[depth]);
  return visit(a[depth], u, low) && visit(b[depth], v, low);
}
struct Job {
  Tensor t;
  Tile box;
};
vector<Job> jobs;
void initial(Tensor &t, const Tile &box) {
  if (!box.valid() || outside(box.bounds, box.level))
    return;
  if (box.level == 9) {
    jobs.push_back({move(t), box});
    return;
  }
  Tensor a, b;
  subdivision(t, d0, a, b);
  auto [u, v] = box.halves(2 * d0);
  initial(a, u);
  initial(b, v);
}
int main(int argc, char **argv) {
  // Mode 0 uses the original rank allowances. Mode 1 uses the paired bound.
  // Mode 2 adds an arbitrary list of tilted directions to mode 1.
  check(argc == 2 && (string(argv[1]) == "0" || string(argv[1]) == "1" || string(argv[1]) == "2"));
  mode = atoi(argv[1]);
  diagnose = getenv("SHOW_CELLS");
  if (getenv("KEEP_DEGREE"))
    use_approx = false;
  check(mode == 2);
  for (int i = 0; i < 3; i++) {
    I s = integer();
    check(16200 <= s && s <= 16384);
    norms[i] = s * s * 2;
    lengths[i] = s;
  }
  for (auto &w : weights) {
    w = integer();
    check(900 <= w && w <= 1000);
  }
  d0 = integer();
  check(d0 >= 10 && d0 <= MAXD);
  binomial();
  int h = d0 + 1;
  Tensor t(h * h * h);
  for (auto &x : t)
    x = big();
  Tile start{};
  for (auto &e : start.edges)
    for (int i = 0; i <= 2 * d0; i++)
      e[i] = big();
  for (int a = 0; a < 3; a++)
    for (int b = a + 1; b < 3; b++)
      if (norms[(a + 2) % 3] == norms[(b + 2) % 3] &&
          weights[(a + 2) % 3] == weights[(b + 2) % 3]) {
        check(start.edges[a] == start.edges[b]);
        for (int i = 0; i < h * h * h; i++) {
          int ix[3] = {i / (h * h), i / h % h, i % h};
          swap(ix[a], ix[b]);
          check(t[i] == t[(ix[0] * h + ix[1]) * h + ix[2]]);
        }
      }
  for (auto &r : start.bounds)
    r = {-U, U / 2};
  read_prices();
  check(other + 2 == 7220 && d0 == 36);
  initial(t, start);
  check(!jobs.empty());
  int ok = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : ok)
  for (int i = 0; i < (int)jobs.size(); i++)
    if (visit(jobs[i].t, jobs[i].box, false))
      ok++;
  bool pass = !diagnose && ok == int(jobs.size()) && !bad && !stop_search;
  cout << (pass       ? "PASS"
           : diagnose ? "DIAGNOSTIC"
                      : "FAIL")
       << " N=" << other + 2 << " rankmode=" << mode << " jobs=" << jobs.size()
       << " boxes=" << nodes << " local=" << approximations << " low_boxes=" << reduced_cells
       << " mixed=" << mixed << " gram=" << planes << " unresolved=" << bad << '\n';
  return pass ? 0 : 1;
}
