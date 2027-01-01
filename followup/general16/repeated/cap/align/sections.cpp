// Affine sections of contact spheres with integral products.
// Compile using a C++20 compiler and keep assertions enabled.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <vector>
using namespace std;
using Z = int64_t;
using Vec = array<Z, 8>;
using Rat = pair<Z, Z>;
const int dimension = 5, need = 21;
int limit = 6;
array<Z, 8> calls{}, total{};
Z checks = 0, clusters = 0, biggest = 0;
map<int, set<Rat>> levels;

Rat norm(Z a, Z b) {
  assert(a >= 0 && b > 0);
  Z g = gcd(a, b);
  return {a / g, b / g};
}

struct Point {
  Vec t{};        // t[0] half squared norm followed by products with base
                  // displacements
  Vec adj{};      // adjugate times vector of inner products with the basis
  Z z = 1, e = 0; // det times residual squared norm and perpendicular pairing
};

struct Flat {
  int k = 0;
  Z D = 1, R = 0; // C^2=R/D
  Vec c{};
  array<Vec, 8> A{};
  Flat next(const Point &y) const {
    Flat B;
    B.k = k + 1;
    B.D = y.z;
    B.R = (y.z * R + y.e * y.e) / D;
    assert(y.z > 0 && B.R * D == y.z * R + y.e * y.e);
    B.c = c;
    B.c[k + 1] = y.t[0];
    B.A[k + 1][k + 1] = D;
    for (int i = 1; i <= k; i++) {
      B.A[k + 1][i] = B.A[i][k + 1] = -y.adj[i];
      for (int j = 1; j <= k; j++) {
        Z r = A[i][j] * y.z + y.adj[i] * y.adj[j];
        B.A[i][j] = r / D;
        assert(B.A[i][j] * D == r);
      }
    }
    return B;
  }
  void project(Point &y) const {
    y.z = 2 * D * y.t[0];
    y.e = D * y.t[0];
    for (int i = 1; i <= k; i++) {
      Z a = 0;
      for (int j = 1; j <= k; j++)
        a += A[i][j] * y.t[j];
      y.adj[i] = a;
      y.z -= a * y.t[i];
      y.e -= a * c[i];
    }
  }
  bool ok(const Point &y) const {
    if (y.z <= 0)
      return y.z == 0 && y.e == 0;
    return 16 * (y.z * R + y.e * y.e) <= 63 * D * y.z;
  }
  Z prod(const Point &a, const Point &b) const {
    Z x = 0;
    for (int i = 1; i <= k; i++)
      x += a.adj[i] * b.t[i];
    return x;
  }
};

struct Node {
  int idx, sign;
};
struct Clique {
  vector<vector<char>> edge;
  int best;
  bool accepted = false;
  void rec(vector<int> t, int p) {
    while (!t.empty() && int(t.size()) + p > best) {
      int x = t.back();
      t.pop_back();
      if (p + 1 > best) {
        best = p + 1;
        accepted = true;
      }
      vector<int> next;
      for (int y : t)
        if (edge[x][y])
          next.push_back(y);
      rec(std::move(next), p + 1);
    }
  }
  // Including an on-plane clique by itself only weakens an upper bound.
  int run(int k) {
    best = k - 1;
    accepted = false;
    vector<int> ids(edge.size());
    iota(ids.begin(), ids.end(), 0);
    rec(std::move(ids), 0);
    return accepted ? best : -1;
  }
};

bool allowed(const Flat &F, const Point &a, const Point &b, int sign) {
  Z x = F.D * (a.t[0] + b.t[0]) - F.prod(a, b);
  // The correction is plus or minus sqrt(z_a z_b).
  if (a.z && b.z) {
    Z v = a.z * b.z;
    Z i = 1, j = 1;
    if (a.e && b.e)
      sign = (a.e < 0) == (b.e < 0) ? 1 : -1;
    while (j * j < v)
      j *= 2;
    while (i < j) {
      Z s = (i + j) / 2;
      if (s * s < v)
        i = s + 1;
      else
        j = s;
    }
    if (i * i != v)
      return false;
    x -= i * sign;
  }
  return x >= 2 * F.D && x <= limit * F.D && x % F.D == 0;
}

void last(const Flat &F, const vector<Point> &V) {
  vector<Node> base;
  map<Rat, vector<Node>> groups;
  for (int i = 0; i < int(V.size()); i++) {
    const Point &v = V[i];
    if (v.z == 0)
      base.push_back({i, 1});
    else {
      Rat r = norm(v.e * v.e, v.z);
      groups[r].push_back({i, 1});
      if (!v.e)
        groups[r].push_back({i, -1});
    }
  }
  int base_size = F.k + 1;
  clusters += groups.size();
  for (auto &[r, a] : groups) {
    if (int(a.size() + base.size()) + base_size < need)
      continue;
    checks++;
    biggest = max<Z>(biggest, a.size() + base.size());
    a.insert(a.end(), base.begin(), base.end());
    Clique C;
    C.edge.assign(a.size(), vector<char>(a.size()));
    for (int i = 0; i < int(a.size()); i++)
      for (int j = 0; j < i; j++) {
        C.edge[i][j] = C.edge[j][i] =
            allowed(F, V[a[i].idx], V[a[j].idx], a[i].sign * a[j].sign);
      }
    int k = C.run(need - base_size);
    if (k < 0)
      continue;
    auto [p, q] = r;
    levels[k + base_size].insert(norm((4 * F.D - F.R) * q - p, F.D * q));
  }
}

void extend(const Flat &F, const vector<Point> &V) {
  calls[F.k]++;
  total[F.k] += V.size();
  if (F.k + 1 == dimension) {
    last(F, V);
    return;
  }
  // A diameter starts the list. Thereafter choose a point at maximal
  // distance from the affine span of the points selected so far.
  vector<Point> U;
  U.reserve(3 * V.size());
  for (const Point &v : V) {
    if (!v.z)
      continue;
    if (F.k == 1 && v.t[1] > limit)
      continue; // swap diameter endpoints
    Flat G = F.next(v);
    U.clear();
    for (Point w : V) {
      if (w.z > v.z)
        continue;
      Z q = F.prod(v, w);
      for (int d = 2; d <= limit; d++) {
        // q is the scaled inner product of projected displacements.
        w.t[G.k] = w.t[0] + v.t[0] - d;
        Z u = w.t[G.k] * F.D - q;
        // use the old height in this test
        Point y = w;
        if (u * u > v.z * y.z)
          continue;
        y.z = (v.z * w.z - u * u) / F.D;
        y.e = (v.z * w.e - u * v.e) / F.D;
        if (!G.ok(y))
          continue;
        G.project(y);
        assert(y.z * F.D == v.z * w.z - u * u &&
               y.e * F.D == v.z * w.e - u * v.e);
        U.push_back(y);
      }
    }
    extend(G, U);
  }
}
int main(int argc, char **argv) {
  assert(argc == 2);
  limit = atoi(argv[1]);
  assert(2 <= limit && limit <= 6);
  Flat F;
  Point x;
  x.z = 2 * limit;
  x.e = limit;
  x.t[0] = limit;
  Flat G = F.next(x);
  vector<Point> V;
  for (int a = 2; a <= limit; a++)
    for (int b = 2; b <= limit; b++) {
      Point y;
      y.t[0] = a;
      y.t[1] = a + limit - b;
      G.project(y);
      if (G.ok(y))
        V.push_back(y);
    }
  extend(G, V);
  printf("d %d diameter %d threshold %d\n", dimension, 2 * limit, need);
  for (int i = 1; i < dimension; i++)
    printf("bases %d %ld candidates %ld\n", i, calls[i], total[i]);
  printf("groups %ld graphs %ld largest %ld\n", clusters, checks, biggest);
  for (auto &[k, r] : levels) {
    printf("%d", k);
    for (auto [a, b] : r)
      printf(" %ld/%ld", a, b);
    puts("");
  }
  assert(levels.empty());
}
