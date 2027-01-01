// Integer propagation of pair kernels in the real trigonometric basis.
// The caller supplies small rational factors and signed Gram numerators.
// All matrix arithmetic is arbitrary precision. One division per entry.
#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <vector>
using namespace std;
using Z = mpz_class;
using I = int64_t;
static_assert(sizeof(long) >= 8);
constexpr int bits = 512;
constexpr int send = 120;

struct shift {
  int a, v;
};
struct row {
  // At frequency m a cosine has index m, a sine has index m-1.
  int m, r, flip;
  vector<shift> from[2];
  explicit row(int h, int k) {
    r = (h - k) % 2;
    m = k + r;
    flip = m ? m - 1 + r : -1;
    // Multiplication by twice the cosine or twice the sine.
    for (int op = 0; op < 2; op++) {
      int u = r ^ op;
      for (int e : {-1, 1}) {
        int f = m + e;
        if (f < u || f > h - 1)
          continue;
        int value = !op ? 1 : (r ? -e : e);
        if (f == 0)
          value *= 2;
        from[op].push_back({f - u, value});
      }
    }
  }
};

inline void add_product(Z &dest, const Z &val, I a) {
  assert(a != INT64_MIN);
  if (a >= 0)
    mpz_addmul_ui(dest.get_mpz_t(), val.get_mpz_t(), a);
  else
    mpz_submul_ui(dest.get_mpz_t(), val.get_mpz_t(), -a);
}

struct atom {
  I x[4];
  Z weight;
  int limit;
};

struct rule {
  // The four factors scale the Gram numerators for each output parity.
  I den, u[4], a, b;
};
struct mode {
  int p, q, h, n;
  vector<row> index;
  vector<int> out_row, out_col;
  vector<Z> sums;
  rule R[2][2]{};
  mode(int p, int q, int i, int j, int from) : p(p), q(q), h(p - q), n(h + 1) {
    for (int k = 0; k < n; k++)
      index.emplace_back(h, k);
    if (p) {
      for (auto &pair : R)
        for (auto &r : pair) {
          cin >> r.den;
          for (auto &v : r.u)
            cin >> v;
          cin >> r.a >> r.b;
          assert(cin && r.den > 0);
        }
    }
    if ((p + q) % 2 || p + q < from)
      return;
    for (int k = 0; k < n; k++) {
      const row &z = index[k];
      if (z.r != q % 2)
        continue;
      if (i || z.m % 4 == 0)
        out_row.push_back(k);
      if (j || z.m % 4 == 0)
        out_col.push_back(k);
    }
    sums.resize(out_row.size() * out_col.size());
  }

  void update(const atom &x, vector<Z> &O, const vector<Z> &P,
              const vector<Z> &E, const vector<Z> &F) {
    I w[2][2][4];
    for (int a = 0; a < 2; a++)
      for (int b = 0; b < 2; b++)
        for (int d = 0; d < 4; d++) {
          __int128 z = (__int128)R[a][b].u[d] * x.x[d];
          assert(z < INT64_MAX && z > INT64_MIN);
          w[a][b][d] = (I)z;
        }
    Z tmp;
    for (int k = 0; k < n; k++) {
      auto &u = index[k];
      for (int l = 0; l < n; l++) {
        auto &v = index[l];
        const rule &z = R[u.r][v.r];
        auto c = w[u.r][v.r];
        auto &out = O[k * n + l];
        out = 0;
        if (h == 0) {
          // Extract the constant in J times the mixed derivative.
          // At h=1 the order is sine, cosine.
          for (int j = 0; j < 4; j++)
            add_product(out, P[j], c[j]);
          if (z.b)
            add_product(out, F[0], z.b);
        } else {
          for (int a = 0; a < 2; a++)
            for (int b = 0; b < 2; b++) {
              if (!c[2 * a + b] || u.from[a].empty() || v.from[b].empty())
                continue;
              tmp = 0;
              for (auto y : u.from[a])
                for (auto t : v.from[b]) {
                  auto &base = P[y.a * h + t.a];
                  int sg = y.v * t.v;
                  if (sg == 1)
                    tmp += base;
                  else if (sg == -1)
                    tmp -= base;
                  else
                    add_product(tmp, base, sg);
                }
              add_product(out, tmp, c[2 * a + b]);
            }
          if (z.a && k < h - 1 && l < h - 1)
            add_product(out, E[k * (h - 1) + l], z.a);
          if (z.b && u.m && v.m)
            add_product(out, F[u.flip * n + v.flip], z.b * u.m * v.m);
        }
        mpz_tdiv_q_ui(out.get_mpz_t(), out.get_mpz_t(), z.den);
      }
    }
  }

  void deposit(const atom &x, const vector<Z> &L) {
    if (!sums.size())
      return;
    Z val;
    size_t a = 0;
    for (int k : out_row)
      for (int l : out_col) {
        mpz_tdiv_q_2exp(val.get_mpz_t(), L[k * n + l].get_mpz_t(), bits - send);
        mpz_addmul(sums[a++].get_mpz_t(), val.get_mpz_t(),
                   x.weight.get_mpz_t());
      }
  }
};

using layer = vector<vector<Z>>;
int main() {
  int maxq, i, j, from;
  cin >> maxq >> i >> j >> from;
  assert(cin && maxq >= 0 && maxq <= 100);
  vector<int> last(maxq + 1);
  for (auto &z : last)
    cin >> z;
  int maxp = last[0];
  assert(cin && maxp <= 500);
  vector<vector<mode>> modes(maxp + 1);
  for (int p = 0; p <= maxp; p++)
    for (int q = 0; q <= min(p, maxq) && p <= last[q]; q++)
      modes[p].emplace_back(p, q, i, j, from);
  int count;
  cin >> count;
  assert(cin && count > 0);
  vector<atom> jobs(count);
  for (auto &job : jobs) {
    for (auto &u : job.x)
      cin >> u;
    cin >> job.weight >> job.limit;
    assert(cin && job.weight > 0 && job.limit >= 0);
  }
  const vector<Z> empty;
  layer A(maxq + 1), B(maxq + 1), C(maxq + 1);
  for (const auto &job : jobs) {
    for (auto &layer : modes) {
      for (auto &z : layer) {
        int p = z.p, q = z.q, n = z.n;
        if (p > job.limit)
          break;
        if ((int)C[q].size() < n * n)
          C[q].resize(n * n);
        if (!p) {
          C[q][0] = Z(1) << bits;
        } else if (p > q) {
          z.update(job, C[q], B[q], p >= q + 2 ? A[q] : empty,
                   q ? B[q - 1] : empty);
        } else {
          z.update(job, C[q], C[q - 1], empty, q > 1 ? C[q - 2] : empty);
        }
        z.deposit(job, C[q]);
      }
      A.swap(B);
      B.swap(C);
    }
  }
  for (auto &L : modes)
    for (auto &z : L)
      if (z.sums.size()) {
        cout << dec << z.p << ' ' << z.q << hex;
        for (auto &x : z.sums)
          cout << ' ' << x;
        cout << '\n';
      }
  cout << "end\n";
  return 0;
}
