// Check the bound of 20 independently, using 5 by 5 Gram matrices
// of original contacts, with a plane of the form x.n=1.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <numeric>
#include <vector>
using namespace std;
using Long = long long;
constexpr int k = 5;
using V = array<Long, k>;
using M = array<V, k>;
Long count_base = 0, probes = 0, trials = 0, sets = 0;
Long det(M A, int n) {
  if (n == 1)
    return A[0][0];
  Long t = 0;
  for (int j = 0; j < n; j++) {
    M m{};
    for (int i = 1; i < n; i++)
      for (int p = 0; p < n; p++)
        if (p != j)
          m[i - 1][p - (p > j)] = A[i][p];
    t += (j & 1 ? -1 : 1) * A[0][j] * det(m, n - 1);
  }
  return t;
}
Long dot(const V &a, const V &b) {
  return inner_product(a.begin(), a.end(), b.begin(), 0LL);
}
struct Option {
  V v, p;
  Long j, s, h;
  int side;
  bool operator<(const Option &b) const { return j * b.s < b.j * s; }
};
bool see(Long D, const Option &u, const Option &v) {
  Long t = dot(u.v, v.p);
  for (Long q = -2; q <= 2; q++) {
    Long a = (q * D - t) * u.side * v.side;
    if (a >= 0 && a * a == u.h * v.h)
      return true;
  }
  return false;
}
using Graph = vector<vector<int>>;
bool check(const Graph &E, vector<int> active, int goal) {
  // Is there a clique of at least goal vertices?
  if (!goal)
    return true;
  if (int(active.size()) < goal)
    return false;
  for (;;) {
    int n = (int)active.size(), hi = -1, p = -1;
    if (n < goal)
      return false;
    vector<int> keep;
    for (int x : active) {
      int d = 0;
      for (int y : active)
        d += E[x][y];
      if (d >= goal - 1) {
        keep.push_back(x);
        if (d > hi) {
          hi = d;
          p = x;
        }
      }
    }
    active.swap(keep);
    if (n > int(active.size()))
      continue;
    assert(p >= 0);
    vector<int> sub;
    for (int x : active)
      if (E[x][p])
        sub.push_back(x);
    if (check(E, sub, goal - 1))
      return true;
    active.erase(find(active.begin(), active.end(), p));
  }
}
void test(Long D, const vector<Option> &a) {
  if (a.size() < 16)
    return;
  ++sets;
  int n = (int)a.size();
  Graph G(n, vector<int>(n));
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < i; ++j)
      G[i][j] = G[j][i] = see(D, a[i], a[j]);
  vector<int> active(n);
  iota(active.begin(), active.end(), 0);
  assert(!check(G, active, 16));
}
void examine(const M &g) {
  // Sort vertices by the multiset of products to the others.
  V last{};
  for (int i = 0; i < k; i++) {
    V t = g[i];
    sort(t.begin(), t.end());
    if (i && t < last)
      return;
    last = t;
  }
  for (int i = 2; i < k; i++)
    if (det(g, i) <= 0)
      return;
  Long D = det(g, k);
  if (D <= 0)
    return;
  M A{};
  for (int i = 0; i < k; ++i)
    for (int j = 0; j <= i; ++j) {
      M b{};
      for (int u = 0; u < k; u++)
        for (int v = 0; v < k; v++)
          if (u != i && v != j)
            b[u - (u > i)][v - (v > j)] = g[u][v];
      A[i][j] = A[j][i] = ((i + j) % 2 ? -1 : 1) * det(b, k - 1);
    }
  Long c = 0;
  for (int i = 0; i < k; ++i) {
    c += accumulate(A[i].begin(), A[i].end(), 0LL);
    for (int j = 0; j < k; j++)
      assert(dot(A[i], g[j]) == (i == j ? D : 0));
  }
  if (c >= 2 * D)
    return;
  ++count_base;
  vector<Option> candidates, flat;
  for (int m = 0; m < 3125; m++) {
    int r = m;
    V v{}, p{};
    for (auto &x : v) {
      x = r % 5 - 2;
      r /= 5;
    }
    for (int i = 0; i < k; i++)
      p[i] = dot(A[i], v);
    Long h = 4 * D - dot(p, v);
    if (h < 0)
      continue;
    Long e = D - accumulate(p.begin(), p.end(), 0LL);
    if (h == 0 && e)
      continue;
    if (h && e * e >= (2 * D - c) * h)
      continue;
    // The base maximizes its Gram determinant in the proposed code.
    bool maximal = true;
    for (int i = 0; i < k; i++)
      if (p[i] * p[i] + h * A[i][i] > D * D)
        maximal = false;
    if (!maximal)
      continue;
    ++probes;
    if (h == 0)
      flat.push_back({v, p, 0, 1, 0, 1});
    else {
      candidates.push_back({v, p, e * e, h, h, e < 0 ? -1 : 1});
      if (!e)
        candidates.push_back({v, p, 0, h, h, -1});
    }
  }
  sort(candidates.begin(), candidates.end());
  for (size_t i = 0, j = 0; i < candidates.size(); i = j) {
    j = i + 1;
    while (j < candidates.size() && !(candidates[i] < candidates[j]))
      ++j;
    trials++;
    if (j - i + flat.size() < 16)
      continue;
    vector<Option> a(flat);
    a.insert(a.end(), candidates.begin() + i, candidates.begin() + j);
    test(D, a);
  }
}
int main() {
  M g{};
  for (int i = 0; i < k; i++)
    g[i][i] = 4;
  for (int w = 0; w < 9765625; w++) {
    int z = w;
    for (int i = 0; i < k; i++)
      for (int j = 0; j < i; j++) {
        g[i][j] = g[j][i] = z % 5 - 2;
        z /= 5;
      }
    examine(g);
  }
  printf("Positive bases %lld probes %lld sections %lld graphs %lld\n",
         count_base, probes, trials, sets);
  puts("PASS");
}
