// An integer test in the fifteen-dimensional slice at a signed axis.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;
void need(bool x) {
  if (!x)
    throw runtime_error("verification failure");
}

constexpr int N = 1920;
using Vec = array<int, 16>;
using Perm = array<int, N>;
Vec R[N]; // twice the residuals
int label[N];
int8_t prod[N][N];
map<Vec, int> idx;
void initialize() {
  int v = 0;
  for (unsigned h = 1; h < 16; h++)
    for (unsigned w = 0; w < 256; w++)
      if (popcount(w) % 2) {
        int k = 0, b = 0;
        for (unsigned j = 0; j < 16; j++)
          if (popcount(h & j) % 2) {
            int t = (w >> k++) & 1;
            R[v][j] = 1 - 2 * t;
            if (t)
              b ^= j;
          }
        need(k == 8);
        label[v] = 16 * h + b;
        idx[R[v]] = v;
        v++;
      }
  need(v == N && idx.size() == N);
  for (int i = 0; i < N; i++) {
    int same = 0;
    for (int j = 0; j < N; j++) {
      int u = inner_product(R[i].begin(), R[i].end(), R[j].begin(), 0);
      need(-8 <= u && u <= 8 && u % 2 == 0);
      prod[i][j] = u;
      if (label[i] == label[j]) {
        same++;
        need(u == 0 || u == 8 || u == -8);
      }
    }
    need(same == 16);
  }
}

// A coordinate cycle, a transvection and a sign change on four positions.
vector<Perm> generators() {
  vector<Perm> g(3);
  for (int i = 0; i < N; i++) {
    Vec a{}, b{}, c{};
    for (int j = 0; j < 16; j++) {
      a[(2 * j) % 16 + j / 8] = R[i][j];
      b[j ^ ((j & 1) << 1)] = R[i][j];
      c[j] = ((j & 12) == 4 ? -1 : 1) * R[i][j];
    }
    g[0][i] = idx.at(a);
    g[1][i] = idx.at(b);
    g[2][i] = idx.at(c);
  }
  return g;
}

Perm inverse(Perm const &p) {
  Perm q;
  for (int i = 0; i < N; i++)
    q[p[i]] = i;
  return q;
}
Perm compose(Perm const &a, Perm const &b) {
  Perm q;
  for (int i = 0; i < N; i++)
    q[i] = a[b[i]];
  return q;
}
const pair<int, int> seeds[] = {{7, 26},   {7, 145},   {7, 901},   {7, 1025},  {11, 22},
                                {11, 657}, {133, 403}, {133, 449}, {133, 947}, {133, 964}};

void triples() {
  auto g = generators();
  vector<Perm> from(N), to(N);
  vector<int> q{0};
  iota(from[0].begin(), from[0].end(), 0);
  to[0] = from[0];
  vector<bool> used(N);
  used[0] = true;
  for (size_t t = 0; t < q.size(); t++) {
    int i = q[t];
    for (auto &p : g)
      if (!used[p[i]]) {
        int j = p[i];
        used[j] = true;
        q.push_back(j);
        from[j] = compose(p, from[i]);
        to[j] = inverse(from[j]);
      }
  }
  need(q.size() == N);
  set<Perm> stabilizer;
  for (int i = 0; i < N && stabilizer.size() < 80; i++)
    for (auto &p : g) {
      auto h = compose(to[p[i]], compose(p, from[i]));
      need(h[0] == 0);
      stabilizer.insert(h);
    }
  vector<pair<int, int>> todo;
  vector<bool> seen(N * N);
  auto push = [&](int i, int j) {
    need(prod[0][i] == 0 && prod[0][j] == 0 && prod[i][j] == 0);
    int k = N * i + j;
    if (seen[k])
      return;
    seen[k] = true;
    todo.emplace_back(i, j);
  };
  for (auto [i, j] : seeds)
    push(i, j);
  for (size_t t = 0; t < todo.size(); t++) {
    auto [i, j] = todo[t];
    push(j, i);
    push(to[i][0], to[i][j]);
    for (auto &h : stabilizer)
      push(h[i], h[j]);
  }
  int count = 0;
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++)
      if (prod[0][i] == 0 && prod[0][j] == 0 && prod[i][j] == 0 &&
          (label[0] != label[i] || label[0] != label[j])) {
        need(seen[N * i + j]);
        count++;
      }
  cout << "Nonconstant label triples at first vector " << count << ", reached " << todo.size()
       << endl;
}

// The extension algorithm uses a set of at most 768 candidates.
constexpr int words = 12, limit = 64 * words;
struct Bits {
  uint64_t a[words]{};
  void set(int i) { a[i / 64] |= uint64_t(1) << (i % 64); }
  void remove(int i) { a[i / 64] &= ~(uint64_t(1) << (i % 64)); }
  int first() const {
    for (int k = 0; k < words; k++)
      if (a[k])
        return k * 64 + countr_zero(a[k]);
    return limit;
  }
  int size() const {
    int n = 0;
    for (auto x : a)
      n += popcount(x);
    return n;
  }
  void exclude(const Bits &b) {
    for (int k = 0; k < words; k++)
      a[k] &= ~b.a[k];
  }
  Bits intersect(const Bits &b) const {
    Bits c;
    for (int k = 0; k < words; k++)
      c.a[k] = a[k] & b.a[k];
    return c;
  }
};
struct Search {
  Bits neighbor[limit];
  uint64_t nodes = 0;
  bool find(Bits v, int need) {
    nodes++;
    int order[limit], color[limit], n = 0, t = 0;
    Bits left = v;
    while (left.first() != limit) {
      Bits group = left;
      t++;
      for (int i = group.first(); i < limit; i = group.first()) {
        group.remove(i);
        group.exclude(neighbor[i]);
        left.remove(i);
        order[n] = i;
        color[n++] = t;
      }
    }
    for (int j = n - 1; j >= 0; j--) {
      if (color[j] < need)
        return false;
      int i = order[j];
      if (need == 1)
        return true;
      v.remove(i);
      Bits w = v.intersect(neighbor[i]);
      if (w.size() >= need - 1 && find(w, need - 1))
        return true;
    }
    return false;
  }
  void exclude(vector<int> const &candidates, int want, bool weighted = false) {
    // When weighted, insert a second, mutually adjacent copy of every
    // vertex with both marked signs negative.
    vector<pair<int, int>> sorted;
    for (int i : candidates) {
      int d = 0;
      for (int j : candidates)
        d += prod[i][j] <= 0;
      sorted.emplace_back(-d, i);
      if (weighted && R[i][1] + R[i][2] == -2)
        sorted.emplace_back(-d, i);
    }
    sort(sorted.begin(), sorted.end());
    int n = sorted.size();
    need(n <= limit);
    Bits all;
    for (int i = 0; i < n; i++) {
      all.set(i);
      for (int j = 0; j < n; j++)
        if (i != j &&
            (sorted[i].second == sorted[j].second || prod[sorted[i].second][sorted[j].second] <= 0))
          neighbor[i].set(j);
    }
    bool result = find(all, want);
    cout << " candidates " << n << " nodes " << nodes << " extension " << result << endl;
    need(!result);
  }
  void run(int a, int b) {
    vector<int> candidates;
    for (int i = 0; i < N; i++)
      if (prod[0][i] <= 0 && prod[a][i] <= 0 && prod[b][i] <= 0)
        candidates.push_back(i);
    cout << a << " " << b;
    exclude(candidates, 14);
  }
};
#ifndef CHARGED
int main() {
  initialize();
  triples();
  for (auto [a, b] : seeds)
    Search{}.run(a, b);
  cout << "PASS. No nonconstant orthogonal triple extends to 17." << endl;
}
#endif
