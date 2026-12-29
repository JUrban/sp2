// An integer test of the two-block certificates. No solver or external data
// other than the two arrays of prices for each representative.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;

using I = int64_t;
using Mask = __uint128_t;
using Point = array<int, 16>;
using Star = array<Point, 2>;
using Key = array<int, 18>;

void check(bool ok) {
  if (!ok)
    throw runtime_error("comparison failed");
}
I read_int(I a, I b) {
  I x;
  check(bool(cin >> x) && a <= x && x <= b);
  return x;
}
int dot(const Point &x, const Point &y) { return inner_product(x.begin(), x.end(), y.begin(), 0); }

// Quotient by independent permutations and even sign flips on the blocks,
// block exchange, and interchange of the two roots.
Key key(Star s) {
  Key best;
  best.fill(100);
  for (int turn = 0; turn < 2; turn++) {
    Key a{};
    for (int h = 0; h < 2; h++) {
      int parity = 0;
      bool zero = false;
      for (int j = 0; j < 8; j++) {
        int i = h * 8 + j;
        int x = 5 * s[0][i] + s[1][i];
        parity ^= int(x < 0);
        zero |= (x == 0);
        a[h * 9 + j] = abs(x);
      }
      sort(a.begin() + 9 * h, a.begin() + 9 * h + 8);
      a[h * 9 + 8] = zero ? 0 : parity;
    }
    best = min(best, a);
    rotate(a.begin(), a.begin() + 9, a.end());
    best = min(best, a);
    swap(s[0], s[1]);
  }
  return best;
}
vector<Point> half(int mask) {
  vector<Point> ans;
  for (int i = 0; i < 256; i++)
    if (popcount(unsigned(i)) % 2 == 0) {
      Point p{};
      int k = 0;
      for (int j = 0; j < 16; j++)
        if (mask >> j & 1)
          p[j] = 1 - 2 * (i >> (k++) & 1);
      check(k == 8);
      ans.push_back(p);
    }
  return ans;
}
set<Key> cases() {
  vector<Point> all;
  for (int normal = 1; normal < 16; normal++) {
    int m = 0;
    for (int j = 0; j < 16; j++)
      if (popcount(unsigned(normal & j)) % 2)
        m |= 1 << j;
    for (int h : {m, m ^ 65535}) {
      auto w = half(h);
      all.insert(all.end(), w.begin(), w.end());
    }
  }
  for (int i = 0; i < 8; i++)
    for (int j = 8; j < 16; j++)
      for (int a : {-2, 2})
        for (int b : {-2, 2}) {
          Point x{};
          x[i] = a;
          x[j] = b;
          all.push_back(x);
        }
  check(all.size() == 4096);
  set<Key> keys;
  int count = 0;
  // A coordinate permutation puts the first split support here.
  for (auto p : half(0x0f0f)) {
    keys.insert(key({p, Point{}}));
    for (auto q : all)
      if (dot(p, q) <= 0) {
        keys.insert(key({p, q}));
        count++;
      }
  }
  cout << "split roots 128 second positions " << all.size() << " surviving pairs " << count
       << " cases with singles " << keys.size() << "\n";
  return keys;
}

using Weights = array<I, 128>;
using Partition = array<int, 128>;
vector<Partition> covers;
array<int, 128> words;
void init() {
  int n = 0;
  for (int i = 0; i <= 255; i++)
    if (popcount(unsigned(i)) % 2)
      words[n++] = i;
  check(n == 128);
  array<int, 8> p{0, 1, 2, 3, 4, 5, 6, 7};
  set<Partition> unique;
  do {
    // All odd words differing by one bit from a given affine word
    // are pairwise at distance two. The stars partition the cube.
    Partition a;
    a.fill(-1);
    array<int, 16> ids;
    ids.fill(-1);
    int size = 0;
    for (int j = 0; j < 128; j++)
      for (int f = 0; f < 16; f++) {
        int v = 0;
        for (int k = 0; k < 8; k++)
          v |= ((popcount(unsigned(f & p[k])) + (f >> 3)) % 2) << k;
        if (popcount(unsigned(v ^ words[j])) == 1) {
          check(a[j] < 0);
          if (ids[f] < 0)
            ids[f] = size++;
          a[j] = ids[f];
        }
      }
    check(size == 16 && *min_element(a.begin(), a.end()) >= 0);
    unique.insert(a);
  } while (next_permutation(p.begin() + 1, p.end()));
  check(unique.size() == 30);
  covers.assign(unique.begin(), unique.end());
}

int low(Mask x) {
  return uint64_t(x) ? countr_zero(uint64_t(x)) : 64 + countr_zero(uint64_t(x >> 64));
}
Mask flag(int i) { return Mask(1) << i; }
struct Search {
  I best = 0, nodes = 0;
  Weights w{};
  Mask adj[128]{}, part[30][16]{};
  void visit(Mask pool, I value) {
    best = max(best, value);
    nodes++;
    if (!pool)
      return;
    I budget = I(1) << 50;
    int row = -1;
    for (int i = 0; i < 30; i++) {
      I sum = 0;
      for (Mask group : part[i]) {
        Mask candidates = pool & group;
        if (candidates)
          sum += w[low(candidates)];
      }
      if (sum + value <= best)
        return;
      if (sum < budget)
        budget = sum, row = i;
    }
    // Branch on a smallest nonempty group in the chosen partition.
    Mask choices = 0;
    int size = 129;
    for (Mask group : part[row]) {
      Mask u = group & pool;
      int k = popcount(uint64_t(u)) + popcount(uint64_t(u >> 64));
      if (k && k < size)
        choices = u, size = k;
    }
    check(choices != 0);
    pool ^= choices;
    I rest = budget - w[low(choices)];
    while (choices) {
      int i = low(choices);
      if (value + rest + w[i] <= best)
        return;
      visit(pool & adj[i], value + w[i]);
      choices ^= flag(i);
    }
    if (value + rest > best)
      visit(pool, value);
  }
  I maximum(const Weights &price) {
    array<int, 128> order;
    iota(order.begin(), order.end(), 0);
    stable_sort(order.begin(), order.end(), [&](int i, int j) { return price[i] > price[j]; });
    Mask pool = 0;
    for (int i = 0; i < 128; i++) {
      int a = order[i];
      w[i] = price[a];
      if (w[i] > 0)
        pool |= flag(i);
      for (int j = 0; j < 128; j++)
        if (popcount(unsigned(words[a] ^ words[order[j]])) >= 4)
          adj[i] |= flag(j);
      for (int k = 0; k < 30; k++)
        part[k][covers[k][a]] |= flag(i);
    }
    visit(pool, 0);
    return best;
  }
};
I searches = 0, steps = 0;
pair<I, I> verify(Star s, int m) {
  I d = read_int(32, 100000000);
  check(d % 32 == 0);
  I total = 0;
  array<Weights, 16> val{};
  for (int w = 0; w < 128; w++) {
    array<I, 16> price;
    for (I &u : price)
      u = read_int(0, 4 * d);
    I charge = 0;
    for (int i = 0; i < 8; i++)
      charge = max(charge, price[i] + price[i + 8]);
    total += charge;
    for (int j = 0; j < 16; j++) {
      int odd = 0;
      bool ok = true;
      for (int k = 0; k < m; k++) {
        int q = (j < 8 ? 2 : -2) * s[k][8 + j % 8];
        for (int i = 0; i < 8; i++)
          q += s[k][i] * (1 - 2 * (words[w] >> (7 - i) & 1));
        if (q > 2)
          ok = false;
        if (q == 0 || q == -4)
          odd++;
      }
      if (ok)
        val[j][w] = max<I>(0, d + odd * (d / 32) - price[j]);
    }
  }
  map<Weights, I> seen;
  for (const auto &a : val) {
    if (!seen.count(a)) {
      Search solver;
      seen[a] = solver.maximum(a);
      searches++;
      steps += solver.nodes;
    }
    total += seen[a];
  }
  return {total, d};
}
int main() {
  init();
  auto required = cases();
  int n = read_int(1, 100);
  for (int j = 0; j < n; j++) {
    int m = read_int(1, 2);
    Star s{};
    for (int k = 0; k < m; k++) {
      for (int &i : s[k])
        i = read_int(-2, 2);
      check(dot(s[k], s[k]) == 8);
    }
    check(required.erase(key(s)) == 1);
    int budget = 512 - 16 * m + int(dot(s[0], s[1]) == -2);
    auto [a, b] = verify(s, m);
    for (auto &q : s)
      reverse(q.begin(), q.end());
    auto [c, d] = verify(s, m);
    check(__int128_t(a) * d + __int128_t(c) * b <= __int128_t(budget) * b * d);
    cout << "case " << j + 1 << " total " << a << "/" << b << " + " << c << "/" << d
         << " <= " << budget << "\n";
  }
  string x;
  check(required.empty() && !(cin >> x));
  cout << "PASS " << searches << " integer searches " << steps << " nodes\n";
}
