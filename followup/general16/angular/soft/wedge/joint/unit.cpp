// Integer bounds for 15-dimensional spherical triples with projection charges.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <string>
#include <iostream>
#include <vector>
#include <cstdlib>
using namespace std;
using I = int64_t;
using Z = __int128;
using Tensor = vector<I>;
struct Node {
  Tensor A, G;
};
using Marks = array<pair<double, double>, 3>;
constexpr I L = I(1) << 60;
constexpr int MAXSIZE = 50;
int N[3], D[3], s, tensor_size;
long long visits = 0;
int depth = 0, broken = 0;

bool report(const Marks &box, I a, int corner) {
  if (broken++ < 6) {
    cout << "inconclusive " << corner << " " << a << " in";
    for (auto r : box)
      cout << " [" << r.first << "," << r.second << "]";
    cout << "\n";
  }
  return false;
}
void halves(const Tensor &A, int k, Tensor &left, Tensor &right) {
  if (A.empty())
    return;
  left.resize(A.size());
  right.resize(A.size());
  const int n = N[k], d = D[k];
  for (int q = 0; q < tensor_size; q += n * d) {
    for (int i = q; i < q + d; i++) {
      I row[MAXSIZE];
      for (int j = 0; j < n; j++)
        row[j] = A[i + d * j];
      for (int step = 0; step < n; step++) {
        left[i + d * step] = row[0];
        right[i + d * (n - 1 - step)] = row[n - 1 - step];
        for (int j = 0; j < n - 1 - step; j++)
          row[j] = (row[j] + row[j + 1] + 1) >> 1;
      }
    }
  }
}
bool verified(const Tensor &A, const Tensor &G) {
  // Try F + lambda * G < 0 with lambda >= 0. Both arrays are upper bounds.
  I num = 0, den = 1;
  for (int i = 0; i < tensor_size; i++)
    if (A[i] >= 0) {
      if (G.empty() || G[i] >= 0)
        return false;
      if (Z(A[i] + 1) * den > Z(-G[i]) * num) {
        num = A[i] + 1;
        den = -G[i];
      }
    }
  if (!num)
    return true;
  for (int i = 0; i < tensor_size; i++)
    if (G[i] > 0 && Z(A[i]) * den + Z(G[i]) * num >= 0)
      return false;
  return true;
}
constexpr I U = I(1) << 30;
constexpr I DEN = 5000000000000000000LL;
using Range = array<pair<I, I>, 3>;
struct Hat {
  I m, i, k, g;
};
vector<Hat> hats;
I population;
bool alternate;
Z ceiling(Z a, Z b) { return a > 0 ? (a + b - 1) / b : a / b; }
struct Affine {
  Z a[3][2]{};
  void fee(int l, const Range &box, const Hat &h) {
    int l1 = (l + 1) % 3, l2 = (l + 2) % 3;
    auto [t0, t1] = box[l];
    auto [u0, u1] = box[l1];
    auto [v0, v1] = box[l2];
    I left = 4 * h.m * t0 - 3 * (h.m + h.i) * U;
    I right = 4 * h.m * t1 - 3 * (h.m + h.i) * U;
    if (left >= 3 * U || right <= -3 * U)
      return;
    I g0 = max(I(0), 3 * U - abs(left)), g1 = max(I(0), 3 * U - abs(right));
    Z w = Z(h.g) * (I(1) << s);
    Z hi = ceiling(w, DEN);
    Z p0 = (w / DEN) * g0 / (3 * U), p1 = (w / DEN) * g1 / (3 * U);
    if (left < -3 * U || right > 3 * U)
      p0 = p1 = 0;
    if (left < 0 && right > 0)
      g0 = g1 = 3 * U;
    Z hi0 = ceiling(hi * g0, 3 * U), hi1 = ceiling(hi * g1, 3 * U);
    I h0 = h.k == 2 ? 3 * U - 2 * t0 : 2 * t0, h1 = h.k == 2 ? 3 * U - 2 * t1 : 2 * t1;
    I k = h.k == 2 ? 4 : 2;
    Z corr = max(Z(0), ceiling((hi0 - hi1) * (h1 - h0), 4));
    a[l][0] += ceiling((hi0 * h0 + corr) * k, U);
    a[l][1] += ceiling((hi1 * h1 + corr) * k, U);
    if (!p0 && !p1)
      return;
    I f = h.k == 1 ? -2 : 2, g = h.k == 0 ? 2 : -2;
    I b0 = h.k == 2 ? 0 : h.k == 1 ? 3 * U : -3 * U;
    I mid = f * ((u0 + u1) / 2) + g * ((v0 + v1) / 2) + b0;
    if (h.k != 2)
      mid = max(I(0), mid);
    if (Z(2) * mid * mid <= Z(U) * (h0 + h1))
      return;
    Z alpha = (p0 + p1) * (population - 2), beta = (p1 - p0) * (population - 2);
    Z m2 = Z(2) * mid * mid - Z(U) * (h0 + h1);
    Z drift = Z(4) * abs(mid) * ((u1 - u0) + (v1 - v0)) + Z(U) * abs(h1 - h0);
    Z err = (beta < 0 ? -beta : beta) * drift;
    // -alpha/2 times the tangent, plus slope correction and product error.
    for (int r = 0; r < 2; r++) {
      I vv = r ? v1 : v0, uu = r ? u1 : u0;
      a[l1][r] += ceiling(-alpha * mid * f * uu, Z(U) * U);
      a[l2][r] += ceiling(-alpha * mid * g * vv, Z(U) * U);
      a[l][r] += ceiling(alpha * (Z(mid) * (mid - 2 * b0) + Z(U) * (r ? h1 : h0)), 2 * Z(U) * U);
      a[l][r] += ceiling(err + (r ? -beta : beta) * m2, 4 * Z(U) * U);
    }
  }
  void apply(const Range &box, const Tensor &base, Tensor &out) {
    for (int k = 0; k < 3; k++)
      for (const auto &h : hats)
        fee(k, box, h);
    out.resize(tensor_size);
    I line[3][MAXSIZE];
    for (int k = 0; k < 3; k++) {
      I n = N[k] - 1;
      for (I r = 0; r <= n; r++) {
        Z h = ceiling((n - r) * a[k][0] + r * a[k][1], n);
        assert(h >= -L && h <= L);
        line[k][r] = h;
      }
    }
    int p = 0;
    for (int i = 0; i < N[0]; i++)
      for (int j = 0; j < N[1]; j++) {
        I g = line[0][i] + line[1][j];
        for (int k = 0; k < N[2]; k++, p++)
          out[p] = base[p] + g + line[2][k];
      }
  }
};

bool visit(const Node &z, const Range &box, int h) {
  if (box[0].first > box[1].second || box[1].first > box[2].second)
    return true;
  visits++;
  depth = max(depth, h);
  Tensor test;
  Affine cost;
  cost.apply(box, z.A, test);
  if (verified(test, z.G))
    return true;
  if (h >= 86) {
    Marks b;
    for (int j = 0; j < 3; j++)
      b[j] = {box[j].first / double(U), box[j].second / double(U)};
    return report(b, *max_element(test.begin(), test.end()), -1);
  }
  int k = (h + alternate) % 3;
  Node l, r;
  halves(z.A, k, l.A, r.A);
  halves(z.G, k, l.G, r.G);
  Range a = box, b = box;
  assert((box[k].second - box[k].first) % 2 == 0);
  a[k].second = b[k].first = (box[k].first + box[k].second) / 2;
  if (!visit(l, a, h + 1) && broken >= 8)
    return false;
  bool ok = visit(r, b, h + 1);
  return ok && !broken;
}
int main(int argc, char **argv) {
  alternate = argc == 2;
  assert(argc == 1 || (alternate && string(argv[1]) == "rotate"));
#ifdef NDEBUG
#error Enable assertions
#endif
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  cout.precision(12);
  int mask;
  assert(cin >> N[0] >> N[1] >> N[2] >> mask >> s);
  I nrows;
  assert(cin >> population >> nrows);
  assert(mask == 1 && 500 < population && population <= 576 && nrows <= 120 && nrows >= 0 &&
         s <= 56 && s >= 30);
  tensor_size = 1;
  for (int k = 2; k >= 0; k--) {
    assert(N[k] > 1 && N[k] <= MAXSIZE);
    D[k] = tensor_size;
    tensor_size *= N[k];
  }
  Node z;
  z.A.resize(tensor_size);
  if (mask)
    z.G.resize(tensor_size);
  for (auto M : {&z.A, &z.G})
    for (auto &x : *M) {
      assert(cin >> x);
      assert(-L <= x && x <= L);
    }
  for (I q = 0; q < nrows; q++) {
    Hat h;
    assert(cin >> h.m >> h.i >> h.k >> h.g);
    assert(h.m >= 1 && h.m <= 128 && h.i >= -h.m && h.i <= h.m && h.k >= 0 && h.k <= 2 &&
           h.g >= 0 && h.g <= I(2000000000000000LL));
    hats.push_back(h);
  }
  string extra;
  assert(!(cin >> extra));
  Range orig;
  orig.fill({0, U});
  bool ok = visit(z, orig, 0);
  cout << "cells " << visits << " depth " << depth << " " << (ok ? "PASS" : "inconclusive") << endl;
  return ok ? 0 : 1;
}
