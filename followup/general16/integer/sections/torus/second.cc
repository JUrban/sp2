// Independent check in doubled Cartesian coordinates on D8^+, with a different
// quotient model, a different set of isometries, and scalar integer products.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using Row = array<int, 8>;
using Basis = array<Row, 8>;
using Pair = array<Row, 2>;
using I = int64_t;

int dot(const Row &x, const Row &y) {
  return inner_product(x.begin(), x.end(), y.begin(), 0);
}
int md(int x, int q) { return (x % q + q) % q; }
int det(Basis a, int n) {
  if (n == 1)
    return a[0][0];
  int ans = 0;
  for (int i = 0; i < n; ++i) {
    Basis b = a;
    swap(b[i], b[n - 1]);
    if (b[n - 1][n - 1])
      ans += (i == n - 1 ? 1 : -1) * b[n - 1][n - 1] * det(b, n - 1);
  }
  return ans;
}
Basis B, cof;
Row coord(const Row &x) {
  Row y = {}, z = {};
  for (int i = 0; i < 8; i++) {
    y[i] = dot(x, cof[i]) / 256;
    for (int j = 0; j < 8; j++)
      z[j] += y[i] * B[i][j];
  }
  assert(x == z);
  return y;
}
vector<Row> shell[4], roots;
void gen(Row x, int n, int left, int par) {
  if (n == 8) {
    if (accumulate(x.begin(), x.end(), 0) % 4)
      return;
    int w = dot(x, x);
    assert(w % 8 == 0);
    shell[w / 8].push_back(coord(x));
    if (w == 8)
      roots.push_back(x);
    return;
  }
  for (int z = -4 + par; z * z <= 16 && z <= 4; z += 2)
    if (z * z <= left) {
      x[n] = z;
      gen(x, n + 1, left - z * z, par);
    }
}
vector<pair<Row, Row>> generators;
void init() {
  B[1][0] = B[1][1] = 2;
  B[3] = {1, -1, -1, -1, -1, -1, -1, 1};
  int ids[] = {2, 0, 4, 5, 6, 7};
  for (int j = 0; j < 6; j++) {
    B[ids[j]][j] = -2;
    B[ids[j]][j + 1] = 2;
  }
  int D = det(B, 8);
  assert(abs(D) == 256);
  for (int i = 0; i < 8; ++i)
    for (int j = 0; j < 8; ++j) {
      Basis a = B;
      a[i] = {};
      a[i][j] = 1;
      cof[i][j] = det(a, 8) * (D / 256);
    }
  gen({}, 0, 24, 0);
  gen({}, 0, 24, 1);
  for (auto &s : shell)
    cout << s.size() << ' ';
  cout << "Cartesian shells" << endl;
  for (const Row &x : roots) {
    Row m = {};
    if (x[0] == 1 && count(x.begin(), x.end(), 1) == 8) {
    } else if (x[0] == 2 && x[1] == 2) {
    } else {
      bool ok = false;
      for (int i = 0; i < 7; i++)
        if (x[i] == 2 && x[i + 1] == -2)
          ok = true;
      if (!ok)
        continue;
    }
    for (int j = 0; j < 8; j++)
      m[j] = dot(B[j], x) / 4;
    generators.push_back({coord(x), m});
  }
  assert(generators.size() == 9);
  for (auto &x : roots) {
    int num = 0;
    for (auto &y : roots) {
      int v = dot(x, y) / 4;
      if (v == 1)
        num++;
      // Multiply the identity A+4I-J/4 = G + 2(G^2-J/8) + I-P by 4, G^2
      // entrywise.
      assert(4 * (v == 1) + 16 * (x == y) - 1 ==
             2 * v + 2 * v * v - 1 + 4 * (x == y) - 4 * (v == -2));
    }
    assert(num == 56);
  }
}
Pair normal(Pair a, int q) {
  if (q == 2) {
    array<Row, 3> c = {a[0], a[1], {}};
    for (int j = 0; j < 8; j++)
      c[2][j] = c[0][j] ^ c[1][j];
    sort(c.begin(), c.end());
    assert(c[0] != Row{});
    return {c[0], c[2]};
  }
  Row v = a[0];
  for (auto &x : v)
    x = md(-x, q);
  assert(v != a[0]);
  return {max(v, a[0]), {}};
}
set<Pair> seen[5];
int test_group(Pair base, int q) {
  vector<Pair> stack{normal(base, q)};
  int s = seen[q].size();
  assert(!seen[q].count(stack.front()));
  while (!stack.empty()) {
    auto t = stack.back();
    stack.pop_back();
    if (!seen[q].insert(t).second)
      continue;
    for (auto &[u, m] : generators) {
      auto p = t;
      for (auto &x : p) {
        int a = dot(u, x);
        for (int j = 0; j < 8; j++)
          x[j] = md(x[j] - a * m[j], q);
      }
      stack.push_back(normal(p, q));
    }
  }
  return int(seen[q].size()) - s;
}
// Quotient keys store coordinate parities and functionals of the *whole*
// vector modulo 2q, which are additive separately.
using Key = array<int, 3>;
struct Torus {
  int q = 0;
  Pair f = {};
  map<Key, int> band;
  Key key(Row x) const {
    int bits = 0;
    for (int j = 0; j < 8; j++)
      bits += md(x[j], 2) << j;
    return {bits, md(dot(f[0], x), 2 * q), md(dot(f[1], x), 2 * q)};
  }
  Key index(int z) const {
    Row x = {};
    for (int j = 0; j < 8; j++)
      x[j] = z >> j & 1;
    auto r = key(x);
    r[1] = (r[1] + 2 * ((z >> 8) % q)) % (2 * q);
    if (q == 2)
      r[2] = (r[2] + 2 * (z >> 9)) % 4;
    return r;
  }
  int sq(Key a, Key b = {}) const {
    Key k = {a[0] ^ b[0], md(a[1] - b[1], 2 * q), md(a[2] - b[2], 2 * q)};
    auto it = band.find(k);
    return it == band.end() ? 4 : it->second;
  }
};
void run(int id) {
  Torus M;
  int q = M.q = (id < 4 ? 2 : id < 11 ? 4 : 3);
  int k = (q == 3 ? 3 : 4);
  for (int j = 0; j < (q == 2 ? 2 : 1); j++)
    for (auto &u : M.f[j])
      cin >> u;
  int orb = test_group(M.f, q);
  for (int i = 0; i < 4; i++)
    for (auto x : shell[i])
      M.band.emplace(M.key(x), i);
  set<Key> keys;
  int n, m;
  cin >> n >> m;
  assert(0 < n && n <= 600 && 0 < m && m < 65536);
  vector<Key> X;
  for (int z = 0; z < 256 * k; z++) {
    Key a = M.index(z);
    assert(keys.insert(a).second);
    if (M.sq(a) >= 3) {
      int lbl;
      cin >> lbl;
      assert(z == lbl);
      X.push_back(a);
    }
  }
  assert(int(X.size()) == n);
  vector<vector<int>> D(n, vector<int>(n));
  vector<bitset<600>> A(n);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      D[i][j] = M.sq(X[i], X[j]);
      A[i][j] = D[i][j] >= 3;
    }
  // Every edge has an independent common neighborhood. Check every
  // exceptional double and triple directly against the same graph.
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < i; j++)
      if (A[i][j]) {
        const auto S = A[i] & A[j];
        for (int a = 0; a < n; a++)
          if (S[a])
            assert((A[a] & S).none());
      }
    if (k == 3 && M.sq(X[i]) == 4) {
      for (int j = 0; j < n; j++)
        if (A[i][j]) {
          if ((A[i] & A[j]).any()) {
            assert(A[i].count() <= 2);
            assert(D[i][j] < 4 || M.sq(X[j]) < 4);
          }
        }
    }
  }
  vector<vector<int>> U(5, vector<int>(m));
  for (auto &r : U)
    for (auto &x : r) {
      cin >> x;
      assert(-10000000 <= x && x <= 10000000);
    }
  vector<vector<int>> B(n, vector<int>(n));
  for (auto &r : B)
    for (auto &x : r) {
      cin >> x;
      assert(0 <= x && x < m);
    }
  assert(cin);
  // Explicit values of the first five zonal polynomials (times 84).
  const int H[][5] = {{84, 84, 84, 84, 84},
                      {84, 42, 12, -3, -6},
                      {84, 0, -12, 0, 4},
                      {84, -42, 12, 3, -6},
                      {84, -84, 84, -84, 84}};
  const I L = 84000000000000LL;
  I gap = L * 64, slack = INT64_MAX;
  int cases = 0;
  for (int i = 0; i < n; i++)
    for (int j = 0; j <= i; j++) {
      I dotprod[5] = {};
      for (int h = 0; h < 5; h++)
        for (int a = 0; a < n; a++)
          dotprod[h] += I(U[h][B[i][a]]) * U[h][B[j][a]];
      for (int s = 0; s < 5; s++) {
        __int128 z = L;
        for (int h = 0; h < 5; h++)
          z += __int128(dotprod[h]) * H[s][h];
        if (i == j && s == 0) {
          I target = L * (16 * (k - 1) + 1);
          assert(z >= L && z < target);
          gap = min(gap, target - I(z));
        }
        if (s + D[i][j] >= 4) {
          cases += 1 + (i != j);
          assert(z <= 0 && z >= -INT64_MAX);
          slack = min(slack, -I(z));
        }
      }
    }
  cout << id << " " << orb << " " << n << " " << cases << " " << gap << " "
       << slack << endl;
}
int main() {
  ios_base::sync_with_stdio(false);
  cin.tie(nullptr);
  init();
  for (int i = 0; i < 15; i++)
    run(i);
  assert(seen[2].size() == 10795 && seen[4].size() == 32640 &&
         seen[3].size() == 3280);
  cout << "all 46715 subgroups" << endl;
}
