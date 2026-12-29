// Exact coefficient test on D16+. Compile with -O3 -std=c++17 -fopenmp -lgmpxx -lgmp.
// Without command-line arguments reads trans.txt in the current directory.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions are required.
#endif
using Z = mpz_class;
using Q = mpq_class;
using Multi = std::array<int, 9>;

struct Univariate {
  long den, c, h, u, w, U, W, r2, cw, hw;
  long r() const { return 2 * (u - c + h); }
};
constexpr Univariate table[] = {{1, 1, 0, 1, 0, 1, 0, 0, 0, 0},
                                {8, 8, 2, 8, 4, 8, 8, 0, 4, 0},
                                {32, 30, 14, 24, 28, 0, 56, 16, 28, 8},
                                {80, 68, 48, 32, 88, -112, 112, 0, 80, 48},
                                {136, 100, 100, 0, 160, -280, 0, -64, 120, 120},
                                {160, 96, 136, -64, 176, -224, -224, 0, 96, 160},
                                {128, 56, 120, -96, 112, 0, -224, 64, 32, 112},
                                {64, 16, 64, -64, 32, 64, -64, 0, 0, 32},
                                {16, 0, 16, -16, 0, 16, 0, 0, 0, 0}};

Z weight(const Multi &n) {
  Z w = 1;
  int m = 0;
  for (int i = 0; i < 9; i++) {
    assert(n[i] >= 0 && n[i] <= 16);
    for (int k = 1; k <= n[i]; k++) {
      w *= ++m;
      w *= table[i].den;
      assert(w % k == 0);
      w /= k;
    }
  }
  assert(m == 16);
  return w;
}

std::map<Multi, Q> credits(const char *file) {
  std::map<Multi, Q> b;
  std::ifstream in(file);
  assert(in.good());
  Multi x;
  int count = 0;
  while (in >> x[0]) {
    for (int i = 1; i < 9; i++)
      in >> x[i];
    int k, v;
    in >> k >> v;
    assert(in && k > 0 && k < 8 && v > 0 && v <= 10000 && x[k] >= 2);
    Multi y = x;
    y[k] -= 2;
    y[k - 1]++;
    y[k + 1]++;
    b[x] -= v;
    b[y] += Q(weight(x) * v) / weight(y);
    count++;
  }
  assert(in.eof() && count == 103);
  std::cout << "transfers " << count << " affected " << b.size() << std::endl;
  return b;
}

struct Matrix {
  // Upper triangle of the reduced form. Index 0 is the extra variable.
  Z a[10][10], contrast[10];
  bool psd(int size) {
    // Symmetric fraction-free elimination, dropping zero rows.
    Z prev = 1, temp;
    for (int k = 0; k < size; k++) {
      const Z &pivot = a[k][k];
      if (pivot < 0)
        return false;
      if (pivot == 0) {
        for (int j = k + 1; j < size; j++)
          if (a[k][j] != 0)
            return false;
        continue;
      }
      for (int i = k + 1; i < size; i++)
        for (int j = i; j < size; j++) {
          temp = pivot * a[i][j] - a[k][i] * a[k][j];
          if (prev == 1)
            a[i][j] = temp;
          else {
            assert(mpz_divisible_p(temp.get_mpz_t(), prev.get_mpz_t()));
            mpz_divexact(a[i][j].get_mpz_t(), temp.get_mpz_t(), prev.get_mpz_t());
          }
        }
      prev = pivot;
    }
    return true;
  }
};

struct Product {
  long x[10];
  Z value = 1;
  int zeros = 0;
  void add(int i, long a, int n) {
    x[i] = a;
    if (a == 0)
      zeros += n;
    else
      for (int t = 0; t < n; t++)
        value *= a;
  }
  Z get(int i = 0, int j = 0) const {
    int z = zeros;
    long q = 1;
    if (i > 0) {
      if (x[i])
        q *= x[i];
      else
        z--;
    }
    if (j > 0) {
      if (x[j])
        q *= x[j];
      else
        z--;
    }
    assert(z >= 0);
    if (z)
      return 0;
    return value / q;
  }
};

struct Group {
  int n;
  Univariate t;
  Z e[4];
};
struct Half {
  int dir;
  Product trig, square;
  void init(const Group *g, int l, int sign) {
    dir = sign;
    for (int i = 1; i <= l; i++) {
      auto t = g[i].t;
      trig.add(i, sign > 0 ? t.c : t.h, g[i].n);
      assert((t.den + sign * t.u) % 2 == 0);
      square.add(i, (t.den + sign * t.u) / 2, g[i].n);
    }
  }
  // h or c, and w*c or w*h.
  long other(Univariate t) const { return dir > 0 ? t.h : t.c; }
  long mixed(Univariate t) const { return dir > 0 ? t.cw : t.hw; }
  Z top() const { return -800000 * square.get(); }
  Z linear(int i, Univariate a, int sign) const {
    Z t = sign * 131072 * dir * other(a) * trig.get(i);
    if (sign > 0)
      t -= 138240 * dir * mixed(a) * square.get(i);
    return t;
  }
  Z diagonal(int i, Univariate a, int sign) const {
    Z t = -32768 * sign * trig.get();
    if (sign > 0)
      t -= 14336 * (a.den - a.U) * square.get(i);
    return t;
  }
  Z offdiag(int i, int j, Univariate a, Univariate b, int sign) const {
    Z t = 65536 * sign * other(a) * other(b) * trig.get(i, j);
    if (sign > 0)
      t -= 28672 * mixed(a) * mixed(b) * square.get(i, j);
    return t;
  }
};
bool check(const Multi &n, const Q &credit) {
  // All matrix entries multiplied by 8 times the product of denominators.
  Group g[10];
  int l = 0;
  Z e[5] = {1};
  for (int i = 0; i < 9; i++)
    if (n[i]) {
      auto a = table[i];
      g[++l].t = a;
      g[l].n = n[i];
      for (int t = 0; t < n[i]; t++) {
        for (int k = 4; k > 0; k--)
          e[k] = a.den * e[k] + a.u * e[k - 1];
        e[0] *= a.den;
      }
    }
  Z S = 16 * e[0] + 2 * e[2];
  Z diag = 240 * S + 480 * e[0] + 120 * e[2] + 16 * e[4];
  for (int i = 1; i <= l; i++) {
    auto a = g[i].t;
    auto d = g[i].e;
    d[0] = e[0] / a.den;
    for (int k = 1; k <= 3; k++)
      d[k] = (e[k] - a.u * d[k - 1]) / a.den;
    diag += 2 * g[i].n * a.U * d[0];
  }
  // 8D*credit may be fractional. Positive scaling by the denominator.
  Q delta = credit * (8 * e[0]);
  const Z num = delta.get_num(), den = delta.get_den();
  Half h[2];
  h[0].init(g, l, 1);
  h[1].init(g, l, -1);
  Matrix base;
  base.a[0][0] = 15000 * S;
  for (int i = 1; i <= l; i++) {
    const auto a = g[i].t;
    const auto d = g[i].e;
    Z P = 120 * d[1] + 16 * d[3];
    base.a[0][i] = 8 * a.w * P + 32 * a.W * d[0];
    base.a[i][i] =
        diag - 8 * a.u * P - 64 * a.U * d[0] + 192 * a.u * d[1] - 24 * e[2] - 128 * a.r2 * d[0];
    for (int j = i; j <= l; j++)
      if (i < j || g[i].n > 1) {
        auto b = g[j].t;
        Z d0 = d[0] / b.den, d1 = (d[1] - b.u * d0) / b.den, d2 = (d[2] - b.u * d1) / b.den;
        Z v = 8 * a.w * b.w * (96 * d0 + 16 * d2) - 128 * a.r() * b.r() * d0;
        if (i == j)
          base.contrast[i] = v;
        else
          base.a[i][j] = v;
      }
  }
  for (int s : {1, -1})
    for (int t : {1, -1}) {
      Matrix q;
      q.a[0][0] = base.a[0][0];
      if (s > 0)
        q.a[0][0] += h[0].top();
      if (t > 0)
        q.a[0][0] += h[1].top();
      q.a[0][0] = q.a[0][0] * den - num;
      for (int i = 1; i <= l; i++) {
        const auto a = g[i].t;
        long ni = g[i].n;
        q.a[0][i] = (base.a[0][i] + h[0].linear(i, a, s) + h[1].linear(i, a, t)) * ni * den;
        Z d = (base.a[i][i] + h[0].diagonal(i, a, s) + h[1].diagonal(i, a, t)) * den - num;
        q.a[i][i] = d * ni;
        for (int j = i; j <= l; j++)
          if (i < j || ni > 1) {
            const auto b = g[j].t;
            Z r = ((i == j ? base.contrast[i] : base.a[i][j]) + h[0].offdiag(i, j, a, b, s) +
                   h[1].offdiag(i, j, a, b, t)) *
                  den;
            if (i == j) {
              if (d < r)
                return false;
              q.a[i][i] += ni * (ni - 1) * r;
            } else
              q.a[i][j] = ni * g[j].n * r;
          }
      }
      if (!q.psd(l + 1))
        return false;
    }
  return true;
}

void generate(std::vector<Multi> &v, Multi &n, int i, int left) {
  if (i == 8) {
    n[8] = left;
    v.push_back(n);
    return;
  }
  for (n[i] = 0; n[i] <= left; n[i]++)
    generate(v, n, i + 1, left - n[i]);
}

int main(int argc, char **argv) {
  auto b = credits(argc > 1 ? argv[1] : "trans.txt");
  std::vector<Multi> v;
  Multi n;
  generate(v, n, 0, 16);
  assert(v.size() == 735471);
  const auto &exact = b;
  int passes = 0;
#pragma omp parallel for schedule(dynamic, 128) reduction(+ : passes)
  for (int i = 0; i < (int)v.size(); i++) {
    auto it = exact.find(v[i]);
    if (!check(v[i], it == exact.end() ? Q(0) : it->second)) {
#pragma omp critical
      {
        std::cerr << "failed";
        for (auto x : v[i])
          std::cerr << " " << x;
        std::cerr << std::endl;
        abort();
      }
    }
    passes++;
  }
  assert(passes == 735471);
  std::cout << "PASS exponent multisets " << passes << " sign cases " << 4 * passes << std::endl;
}
