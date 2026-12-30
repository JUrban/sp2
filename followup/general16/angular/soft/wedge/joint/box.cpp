// Integer Bernstein verification for annulus witnesses.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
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
int main_axis(const Tensor &A) {
  int axis = 0;
  Z best = -1;
  for (int k = 0; k < 3; k++) {
    I r = 0;
    const int n = N[k], d = D[k];
    for (int q = 0; q < tensor_size; q += n * d)
      for (int i = q; i < q + (n - 1) * d; i++) {
        if (A[i] < 0 && A[i + d] < 0)
          continue;
        r = max(r, abs(A[i] - A[i + d]));
      }
    Z val = Z(n - 1) * r;
    if (val > best) {
      best = val;
      axis = k;
    }
  }
  return axis;
}
bool visit(const Node &z, const Marks &box, int h) {
  visits++;
  depth = max(depth, h);
  if (verified(z.A, z.G))
    return true;
  for (int c = 0; c < 8; c++) {
    int id = 0;
    for (int i = 0; i < 3; i++)
      if ((c >> i) & 1)
        id += (N[i] - 1) * D[i];
    if (z.A[id] >= 0 && (z.G.empty() || z.G[id] >= 0))
      return report(box, z.A[id], c);
  }
  if (h >= 94)
    return report(box, *max_element(z.A.begin(), z.A.end()), -1);
  int k = h % 5 == 4 ? h % 3 : main_axis(z.A);
  Node l, r;
  halves(z.A, k, l.A, r.A);
  halves(z.G, k, l.G, r.G);
  Marks a = box, b = box;
  a[k].second = b[k].first = (box[k].first + box[k].second) / 2;
  if (!visit(l, a, h + 1) && broken >= 6)
    return false;
  bool ok = visit(r, b, h + 1);
  return ok && !broken;
}
int main() {
#ifdef NDEBUG
#error Enable assertions
#endif
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  cout.precision(12);
  int mask;
  assert(cin >> N[0] >> N[1] >> N[2] >> mask >> s);
  assert(mask == 0 || mask == 1);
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
  string extra;
  assert(!(cin >> extra));
  Marks orig;
  orig.fill({0., 1.});
  bool ok = visit(z, orig, 0);
  cout << "cells " << visits << " depth " << depth << " " << (ok ? "PASS" : "inconclusive") << endl;
  return ok ? 0 : 1;
}
