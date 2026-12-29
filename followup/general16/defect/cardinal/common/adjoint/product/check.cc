// Coefficient test on one E8 factor. Requires GMP, with optional OpenMP.
// Use g++ -O3 -std=c++17 -fopenmp check.cc -lgmpxx -lgmp -o verify
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions required.
#endif
using Z = mpz_class;
using Q = mpq_class;
using Vec = std::array<int, 8>;
static_assert(sizeof(long) >= 8);

struct Poly {
  // All polynomial factors are products of at most eight linear forms
  // with coefficients in [-3,3] or their real and imaginary parts.
  long a[9] = {};
  Poly operator+(const Poly &b) const {
    Poly v;
    for (int i = 0; i < 9; i++)
      v.a[i] = a[i] + b.a[i];
    return v;
  }
  Poly operator-(const Poly &b) const {
    Poly v;
    for (int i = 0; i < 9; i++)
      v.a[i] = a[i] - b.a[i];
    return v;
  }
  Poly operator*(const Poly &b) const {
    Poly v;
    for (int i = 0; i < 9; i++)
      for (int j = 0; j < 9; j++)
        if (a[i] != 0 && b.a[j] != 0) {
          assert(i + j <= 8);
          v.a[i + j] += a[i] * b.a[j];
        }
    return v;
  }
};
struct Term {
  long v, g, h; // value, twice first derivative, four times second derivative
};
struct Slot {
  Term C[5], S[5];
  long c4, wc2, w2;
  long den() const { return C[0].v; }
};
using Box = std::array<Slot, 9>;

Box make(long a, long b, long c, long d) {
  // tan(t/4)=(a+b*x)/(c+d*x)
  Poly f{{a, b}}, g{{c, d}}, D = f * f + g * g;
  Poly u = g * g - f * f, w = f * g + f * g;
  Poly co{{1}}, si{};
  Box box;
  for (long j = 0; j <= 4; j++) {
    Poly U = co, V = si;
    for (int k = j; k < 4; k++) {
      U = U * D;
      V = V * D;
    }
    for (int i = 0; i < 9; i++) {
      long x = U.a[i], y = V.a[i];
      box[i].C[j] = {x, -j * y, -j * j * x};
      box[i].S[j] = {y, j * x, -j * j * y};
    }
    if (j == 4)
      break;
    Poly newco = co * u - si * w;
    si = si * u + co * w;
    co = newco;
  }
  Poly c4 = u * u * u * u, wc2 = (w * u + w * u) * u * u, w2 = (w * u + w * u) * (w * u + w * u);
  for (int i = 0; i < 9; i++) {
    box[i].c4 = c4.a[i];
    box[i].wc2 = wc2.a[i];
    box[i].w2 = w2.a[i];
    assert(box[i].den() > 0);
  }
  return box;
}

struct Jet {
  Z v, g[8], h[8][8]; // upper triangle
  // Extend by the next independent variable. If extra is present,
  // add another such product, using only old degree entries.
  void extend(int i, Term z, const Jet *extra = nullptr, Term y = {}) {
    for (int j = 0; j < i; j++) {
      h[j][i] = z.g * g[j];
      if (extra)
        h[j][i] += y.g * extra->g[j];
      g[j] *= z.v;
      if (extra)
        g[j] += y.v * extra->g[j];
      for (int k = j; k < i; k++) {
        h[j][k] *= z.v;
        if (extra)
          h[j][k] += y.v * extra->h[j][k];
      }
    }
    h[i][i] = z.h * v;
    g[i] = z.g * v;
    v *= z.v;
    if (extra) {
      h[i][i] += y.h * extra->v;
      g[i] += y.g * extra->v;
      v += y.v * extra->v;
    }
  }
  void add(long t, const Jet &j) {
    v += t * j.v;
    for (int i = 0; i < 8; i++) {
      g[i] += t * j.g[i];
      for (int k = i; k < 8; k++)
        h[i][k] += t * j.h[i][k];
    }
  }
};

struct Gram {
  Z aa, ab[8], bb[8][8], trace;
  Z product(const Slot *z, int i = -1, int j = -1) const {
    Z m = 1;
    for (int k = 0; k < 8; k++) {
      if (k == i && k == j)
        m *= z[k].w2;
      else if (k == i || k == j)
        m *= z[k].wc2;
      else
        m *= z[k].c4;
    }
    return m;
  }
  void compute(const Slot *z) {
    aa = product(z);
    for (int i = 0; i < 8; i++) {
      ab[i] = product(z, i);
      for (int j = i; j < 8; j++)
        bb[i][j] = product(z, i, j);
      trace += bb[i][i];
    }
  }
};

bool psd(Z m[10][10]) {
  Z old = 1, x;
  for (int i = 0; i < 10; i++) {
    if (m[i][i] < 0)
      return false;
    if (m[i][i] == 0) {
      for (int j = i + 1; j < 10; j++)
        if (m[i][j] != 0)
          return false;
      continue;
    }
    for (int j = i + 1; j < 10; j++)
      for (int k = j; k < 10; k++) {
        x = m[i][i] * m[j][k] - m[i][j] * m[i][k];
        assert(mpz_divisible_p(x.get_mpz_t(), old.get_mpz_t()));
        mpz_divexact(m[j][k].get_mpz_t(), x.get_mpz_t(), old.get_mpz_t());
      }
    old = m[i][i];
  }
  return true;
}
bool test(const Jet &k, const Jet &h, const Z &D, const Gram &gm, int eta, bool small,
          const Q &slack, int p) {
  // Take 96 times all coefficients. Linear fields are scaled by 2
  // and second derivatives by 4 inside the Jet.
  const int L = p == 0 ? 0 : (p == 128 ? -1024 : 5632);
  const Z iso = 1392 * (k.v + p * D) + 1536 * D + 12 * (h.v + p * k.v + L * D);
  Z A[10][10];
  A[0][0] = 96 * 768 * k.v;
  A[1][1] = 96 * (p == 0 ? 1 : p) * k.v;
  for (int i = 0; i < 8; i++) {
    A[0][i + 2] = 48 * h.g[i];
    A[1][i + 2] = 48 * p * k.g[i];
    for (int j = i; j < 8; j++) {
      A[i + 2][j + 2] = 24 * (h.h[i][j] + (p - 4) * k.h[i][j]);
      if (i == j)
        A[i + 2][j + 2] += iso;
    }
  }
  if (small && eta > 0 && p == 256) {
    A[0][0] -= 96 * 196608 * gm.aa;
    A[1][1] -= 96 * 65536 * gm.aa;
    for (int i = 0; i < 8; i++) {
      A[0][i + 2] += 96 * 1920 * gm.ab[i];
      A[1][i + 2] += 96 * 15360 * gm.ab[i];
      for (int j = i; j < 8; j++)
        A[i + 2][j + 2] -= 96 * 3624 * gm.bb[i][j];
    }
  }
  if (small && eta < 0) {
    if (p == 0) {
      for (int i = 0; i < 8; i++)
        for (int j = i; j < 8; j++)
          A[i + 2][j + 2] -= 96 * 8 * gm.bb[i][j];
    } else {
      A[1][1] -= 144 * p * gm.trace;
      for (int i = 0; i < 8; i++) {
        A[1][i + 2] -= 384 * p * gm.ab[i];
        A[i + 2][i + 2] -= 1024 * p * gm.aa;
      }
    }
  }
  if (slack != 0) {
    Z top = 96 * slack.get_num(), bot = slack.get_den();
    for (int i = 0; i < 10; i++) {
      for (int j = i; j < 10; j++)
        A[i][j] *= bot;
      A[i][i] += top;
    }
  }
  return psd(A);
}

Q transfer(const Vec &v, int large, const Box &low, const Box &high, const Z &D) {
  // Positive slack is ADDED to the coefficient when testing.
  if (large == 0) {
    if (v[7] == 1 && v[2] == 1)
      return Q(D) / 32;
    if (v[7] == 2 && v[6] == 1 && v[0] == 0 && v[3] == 1) {
      int k = std::count(v.begin(), v.end(), 1) + 2;
      assert(k >= 6 && k <= 8);
      Q a = Q(D) / 32;
      a *= low[1].den();
      a *= low[1].den();
      a /= low[0].den();
      a /= low[2].den();
      return -a * (9 - k) / (k * (k - 1));
    }
  }
  if (large == 3 && v[0] == 8) {
    if (v[5] == 2 && v[7] == 2)
      return Q(D);
    if (v[5] == 1 && v[6] == 2 && v[7] == 3) {
      Q a = Q(D) / 6;
      a *= high[2].den();
      a *= high[2].den();
      a /= high[1].den();
      a /= high[3].den();
      return -a;
    }
  }
  return 0;
}

void generate(std::vector<Vec> &v, Vec &x, int i, int first, const Vec &shape) {
  if (i == 8) {
    v.push_back(x);
    return;
  }
  for (int j = first; j < 9; j++) {
    x[i] = j;
    generate(v, x, i + 1, i < 7 && shape[i] == shape[i + 1] ? j : 0, shape);
  }
}
void run(int large, const std::array<Box, 4> &boxes) {
  Vec shape{};
  if (large <= 3) {
    for (int i = 8 - large; i < 8; i++)
      shape[i] = 1;
  } else {
    shape[4] = shape[5] = shape[6] = 2;
    shape[7] = large == 4 ? 2 : 3;
  }
  std::vector<Vec> cases;
  Vec a;
  generate(cases, a, 0, 0, shape);
  long done = 0, transfers = 0;
#pragma omp parallel for schedule(dynamic, 128) reduction(+ : done, transfers)
  for (long z = 0; z < (long)cases.size(); z++) {
    const auto &v = cases[z];
    Jet E[5], axis, C, H, TC, TH;
    E[0].v = C.v = H.v = 1;
    Slot slots[8];
    for (int i = 0; i < 8; i++) {
      Slot t = slots[i] = boxes[shape[i]][v[i]];
      axis.extend(i, t.C[0], &E[0], t.C[4]);
      for (int j = 4; j > 0; j--)
        E[j].extend(i, t.C[0], &E[j - 1], t.C[2]);
      E[0].extend(i, t.C[0]);
      TC.extend(i, t.C[1], &C, t.C[3]);
      TH.extend(i, t.S[1], &H, t.S[3]);
      C.extend(i, t.C[1]);
      H.extend(i, t.S[1]);
    }
    Z D = E[0].v;
    Q correction = transfer(v, large, boxes[0], boxes[1], D);
    if (correction != 0)
      transfers++;
    Gram g;
    if (large == 0)
      g.compute(slots);
    for (int eta : {-1, 1})
      for (int tau : {-1, 1}) {
        Jet k, h;
        k.add(4, E[2]);
        k.add(128 * eta, C);
        k.add(128 * tau, H);
        h.add(14, k);
        k.add(16, E[0]);
        h.add(112, E[0]);
        h.add(16, E[4]);
        h.add(2, axis);
        h.add(128 * eta, TC);
        h.add(-128 * tau, TH);
        int failed = -1;
        if (k.v + correction < 0 || h.v + 8 * k.v + correction < 0 ||
            h.v - 52 * k.v + 7680 * D + correction < 0)
          failed = -2;
        for (int p : {0, 128, 256})
          if (!test(k, h, D, g, eta, large == 0, correction, p))
            failed = p;
        if (failed != -1) {
#pragma omp critical
          {
            std::cerr << "failed case " << large << " signs " << eta << " " << tau << " p "
                      << failed;
            for (auto f : v)
              std::cerr << " " << f;
            std::cerr << std::endl;
            std::abort();
          }
        }
        done++;
      }
  }
  assert(done == 4 * (long)cases.size());
  std::cout << "box " << large << " exponents " << cases.size() << " altered " << transfers
            << " matrices " << done * 3 << std::endl;
}
int main() {
  std::array<Box, 4> boxes = {make(0, 1, 1, 3), make(1, 1, 3, 1), make(1, 1, 3, 2),
                              make(1, 1, 2, 1)};
  for (int i = 0; i <= 5; i++)
    run(i, boxes);
  std::cout << "PASS" << std::endl;
}
