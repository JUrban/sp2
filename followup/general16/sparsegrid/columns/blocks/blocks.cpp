// Seven- and eight-coordinate projection bounds.
// Compile with g++ -std=c++20 -O3 blocks.cpp. Run xz -dc prices.xz | ./a.out.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>

using namespace std;
using Long = int64_t;
struct Point {
  int mask, neg;
};
using Vector = array<int, 16>;
using Row = array<int, 240>;
using Key = vector<int>;
using Prices = vector<pair<int, int>>;
struct Certificate {
  int scale;
  Prices prices;
};
map<Key, Certificate> certs[2];
int mode, levels[17], proved, cheap;
Long terms;
vector<Point> roots, large;
vector<int> triples;
vector<array<int, 256>> group;
int frame[15][16][16];
vector<Row> root_rows, large_rows;
int conjugate[240][14];

void require_line(bool q, int line) {
  if (!q) {
    cerr << "Check failed at line " << line << " in block " << mode << " after " << proved
         << " certificates.\n";
    exit(1);
  }
}
#define need(condition) require_line((condition), __LINE__)
int get(istream &in, int lo, int hi) {
  int t;
  need(bool(in >> t));
  need(lo <= t && t <= hi);
  return t;
}
int sum_indices(int s) {
  int t = 0;
  for (int k = 0; k < 16; k++)
    if ((s >> k) & 1)
      t ^= k;
  return t;
}
int mul(Point x) { return popcount(unsigned(x.mask)) == 1 ? 2 : 1; }
int ip(Point x, Point y) {
  unsigned s = x.mask & y.mask;
  return mul(x) * mul(y) * (popcount(s) - 2 * popcount(s & unsigned(x.neg ^ y.neg)));
}
Vector coords(Point x) {
  Vector a{};
  for (int i = 0; i < 8; i++)
    if (x.mask >> i & 1)
      a[i] = mul(x) * (1 - 2 * (x.neg >> i & 1));
  return a;
}
Row project(Point x) {
  Vector a = coords(x);
  Row v{};
  for (int h = 0; h < 15; h++)
    for (int j = 0; j < 8; j++) {
      int s = 0;
      for (int i = 0; i < 8; i++)
        s += a[i] * frame[h][i][j];
      need(s % 2 == 0);
      v[h * 16 + j] = s / 2;
      v[h * 16 + j + 8] = -s / 2;
    }
  return v;
}
void read_data() {
  ifstream in("systems.txt");
  for (int h = 0; h < 15; h++) {
    for (int i = 0; i < 16; i++)
      for (int j = 0; j < 16; j++) {
        frame[h][i][j] = get(in, -2, 2);
        if (i / 8 != j / 8)
          need(!frame[h][i][j]);
      }
    for (int i = 0; i < 16; i++)
      for (int j = 0; j < 16; j++) {
        int c = 0;
        for (int k = 0; k < 16; k++)
          c += frame[h][i][k] * frame[h][j][k];
        need(c == 8 * (i == j));
      }
    for (int j = 0; j < 16; j++) {
      int n = 0;
      for (int k = 0; k < 16; k++)
        if (k % 8 != j % 8)
          conjugate[h * 16 + j][n++] = h * 16 + k;
      need(n == 14);
    }
  }
  while (cin >> ws && cin.peek() != EOF) {
    int b = get(cin, 7, 8), m = get(cin, 1, 16);
    Key k;
    for (int j = 0; j < m; j++)
      k.push_back(get(cin, 0, 239));
    Certificate c;
    c.scale = get(cin, 1, 1000000);
    int n = get(cin, 1, 500);
    for (int j = 0; j < n; j++) {
      int r = get(cin, 0, 27167);
      int w = get(cin, 1, 1000000);
      c.prices.emplace_back(r, w);
    }
    need(certs[b - 7].emplace(k, move(c)).second);
  }
  need(cin.eof());
}
void all_signs(vector<Point> &v, int b) {
  for (int s = 0; s <= b; s++)
    if ((s & b) == s)
      v.push_back({b, s});
}
void setup_points() {
  roots.clear();
  large.clear();
  root_rows.clear();
  large_rows.clear();
  for (unsigned b = 0; b < 256; b++)
    if (popcount(b) == 4) {
      if (sum_indices(b) != 0)
        all_signs(large, b);
      else if (b < (1u << mode))
        all_signs(roots, b);
    }
  for (int j = 0; j < mode; j++)
    all_signs(roots, 1 << j);
  need(large.size() == 896);
  need(roots.size() == (mode == 7 ? 126 : 240));
  for (Point x : roots)
    root_rows.push_back(project(x));
  for (Point x : large)
    large_rows.push_back(project(x));
  triples.clear();
  for (int i = 0; i < 8; i++)
    for (int j = i + 1; j < 8; j++)
      for (int k = j + 1; k < 8; k++)
        triples.push_back((1 << i) + (1 << j) + (1 << k));
}
void check_transforms() {
  // A large projection on the first block and a small one on the second.
  // After transforming, test the full outer word, with coordinates doubled.
  bool affine[65536] = {};
  int total = 0;
  for (unsigned f = 1; f < 16; f++)
    for (int t = 0; t < 2; t++) {
      int m = 0;
      for (unsigned i = 0; i < 16; i++)
        if ((popcount(i & f) & 1) == t)
          m |= 1 << i;
      affine[m] = true;
    }
  for (Point x : large)
    for (int j = 0; j < 8; j++) {
      int l = j ^ sum_indices(x.mask);
      if (l <= j)
        continue;
      for (int a : {-1, 1})
        for (int b : {-1, 1}) {
          auto v = coords(x);
          v[8 + j] = a;
          v[8 + l] = b;
          for (int h = 0; h < 15; h++) {
            int units = 0, ones = 0, parity = 0;
            for (int i = 0; i < 16; i++) {
              int s = 0;
              for (int k = 0; k < 16; k++)
                s += v[k] * frame[h][k][i];
              need(s % 2 == 0 && abs(s) <= 4);
              if (abs(s) == 4)
                units++;
              if (abs(s) == 2) {
                ones |= 1 << i;
                parity ^= s < 0;
              }
            }
            need(units == 1 && affine[ones] && parity == 1);
          }
          total++;
        }
    }
  need(total == 14336);
  // Each of the 240 possible inner vectors in this block maps to an
  // integral doubled vector. If one coordinate has magnitude 2 then
  // by its squared norm the others have squared sum 4. Check the exact
  // two-entry shape in this case.
  for (auto &row : root_rows)
    for (int h = 0; h < 15; h++) {
      int u = 0, v = 0;
      for (int j = 0; j < 8; j++) {
        int t = abs(row[16 * h + j]);
        u += t == 2;
        v += t == 1;
      }
      need((u == 2 && v == 0) || (u == 0 && v == 8));
    }
  cout << "Verified 15 systems on " << roots.size() << " roots and " << total << " outer points\n";
}
int sign_mask(int b, int pattern, int size) {
  int s = 0, n = 0;
  for (int k = 0; k < 8; k++)
    if ((b >> k) & 1) {
      if (!(pattern >> (size - 1 - n) & 1))
        s |= 1 << k;
      n++;
    }
  need(n == size);
  return s;
}
Long weighted(int row, int w, vector<Long> &lhs, const vector<int> &Y, const Row &k,
              const array<const Row *, 240> &one) {
  if (row < 10000) {
    int axis = row / 32, opt = row % 32;
    need(axis < 240 && opt <= 14);
    int b = axis;
    Long rhs = 16 - 8 * k[axis];
    if (opt) {
      need(k[axis] == 1);
      b = conjugate[axis][opt - 1];
      rhs -= 4 * (*one[axis])[b];
    }
    for (size_t j = 0; j < Y.size(); j++) {
      const auto &x = large_rows[Y[j]];
      if (x[axis] == 2)
        lhs[j] += w * (1 + (opt ? x[b] : 0));
    }
    return w * rhs;
  }
  need(row < 14928 || row >= 20000);
  int t = row >= 20000 ? row - 20000 : (row >= 10448 ? (row - 10448) / 10 : row - 10000);
  if (row >= 20000)
    t %= 448;
  need(0 <= t && t < 448);
  int triple = triples[t / 8], neg = sign_mask(triple, t % 8, 3);
  int rest = 255 ^ triple;
  int extra = 0, sign = 0;
  if (row >= 20000) {
    extra = rest ^ (1 << sum_indices(triple));
    sign = sign_mask(extra, (row - 20000) / 448, 4);
  } else if (row >= 10448) {
    int r = (row - 10448) % 10;
    for (int q = 0; q < 2; q++)
      for (int i = 0; i < 8; i++)
        if ((rest >> i) & 1) {
          if (r-- == 0) {
            extra = 1 << i;
            sign = q ? extra : 0;
          }
        }
    need(extra != 0);
  }
  for (size_t j = 0; j < Y.size(); j++) {
    auto x = large[Y[j]];
    if ((x.mask & triple) != triple || ((x.neg ^ neg) & triple))
      continue;
    if (row >= 20000) {
      need(x.mask & extra);
      if (!((x.neg ^ sign) & extra & x.mask))
        lhs[j] += w;
    } else if (extra & x.mask) {
      if (!((x.neg ^ sign) & extra & x.mask))
        lhs[j] += 2 * w;
    } else
      lhs[j] += w;
  }
  return w * (row >= 20000 ? 2LL : 4LL);
}
void test(const Key &set, const vector<int> &Y) {
  int m = int(set.size());
  if (mode == 7 && (m <= 1 || m == 14))
    return;
  int target = (mode == 7 ? 208 : 272) - 16 * m;
  if (2 * int(Y.size()) <= target) {
    cheap++;
    return;
  }
  Row k{};
  array<const Row *, 240> one{};
  auto add = [&](const Row &root) {
    for (int j = 0; j < 240; j++)
      if (root[j] == 2) {
        k[j]++;
        one[j] = &root;
      }
  };
  for (int i : set)
    add(root_rows[i]);
  Row a = project({128, 0}), b = project({128, 128});
  if (mode == 7) {
    add(a);
    add(b);
  }
  for (int j = 0; j < 240; j++)
    need(k[j] <= 2);
  auto &table = certs[mode - 7];
  auto it = table.find(set);
  if (it == table.end()) {
    for (int h = 0; h < 15; h++) {
      int bound = 0, uncovered = 0;
      int pop[16] = {};
      for (int i : Y) {
        int seen = 0;
        for (int j = 0; j < 16; j++)
          if (large_rows[i][16 * h + j] == 2) {
            seen++;
            pop[j]++;
          }
        need(seen <= 1);
        uncovered += seen == 0;
      }
      for (int j = 0; j < 16; j++)
        bound += min(2 * pop[j], 16 - 8 * k[16 * h + j]);
      if (bound + 2 * uncovered <= target) {
        cheap++;
        return;
      }
    }
    cerr << "Missing certificate, m=" << m << " list";
    for (int i : set)
      cerr << " " << i;
    cerr << "\n";
    need(false);
  }
  const auto &c = it->second;
  vector<Long> lhs(Y.size());
  Long rhs = 0;
  for (auto [row, w] : c.prices)
    rhs += weighted(row, w, lhs, Y, k, one);
  for (Long x : lhs)
    rhs += 2 * max<Long>(c.scale - x, 0);
  need(rhs < Long(c.scale) * (target + 1));
  terms += Long(c.prices.size());
  proved++;
  table.erase(it);
}

void build_group() {
  group.clear();
  for (int a = 1; a < 8; a++)
    for (int b = 1; b < 8; b++)
      if (a != b)
        for (int c = 1; c < 8; c++)
          if (c != a && c != b && c != (a ^ b))
            for (int d = 0; d < 8; d++) {
              if (mode == 7 && (a ^ b ^ c ^ d) != 7)
                continue;
              array<int, 256> pi{};
              for (int i = 0; i < 256; i++) {
                for (int k = 0; k < 8; k++)
                  if (i >> k & 1)
                    pi[i] |= 1 << (d ^ a * (k & 1) ^ b * (k >> 1 & 1) ^ c * (k >> 2 & 1));
              }
              group.push_back(pi);
            }
  need(group.size() == (mode == 7 ? 168 : 1344));
}
int mask_order(int b) { return b + (popcount(unsigned(b)) == 1 ? 256 : 0); }
// Can a permutation with some coordinate sign changes produce a
// lexicographically smaller ordered list? Recurse at ties only.
bool earlier(const Key &v, const array<int, 256> &pi, int depth = 0, int known = 0, int flips = 0,
             int used = 0) {
  Point here = roots[v[depth]];
  int m = int(v.size());
  for (int j = 0; j < m; j++)
    if (!(used >> j & 1)) {
      auto x = roots[v[j]];
      int b = pi[x.mask];
      if (b != here.mask) {
        if (mask_order(b) < mask_order(here.mask))
          return true;
        continue;
      }
      int sig = pi[x.neg];
      int low = (sig ^ flips) & b & known;
      if (low < here.neg)
        return true;
      if (low == here.neg && depth + 1 < m &&
          earlier(v, pi, depth + 1, known | b, (flips & ~b) | ((sig ^ low) & b), used | (1 << j)))
        return true;
    }
  return false;
}
void visit(Key &v, int start, const vector<int> &Y) {
  levels[v.size()]++;
  test(v, Y);
  if (v.size() == size_t(2 * mode) || Y.empty())
    return;
  for (int k = start; k < int(roots.size()); k++) {
    bool ok = true;
    for (int i : v)
      if (ip(roots[i], roots[k]) > 0) {
        ok = false;
        break;
      }
    if (!ok)
      continue;
    v.push_back(k);
    for (auto &pi : group)
      if (earlier(v, pi)) {
        ok = false;
        break;
      }
    if (ok) {
      vector<int> z;
      for (int i : Y)
        if (ip(large[i], roots[k]) <= 1)
          z.push_back(i);
      visit(v, k + 1, z);
    }
    v.pop_back();
  }
}
int main() {
  read_data();
  for (mode = 8; mode >= 7; mode--) {
    setup_points();
    build_group();
    if (mode == 8)
      check_transforms();
    fill(levels, levels + 17, 0);
    terms = proved = cheap = 0;
    Key v;
    vector<int> Y;
    for (int i = 0; i < int(large.size()); i++)
      if (large[i].mask < (1 << mode))
        Y.push_back(i);
    visit(v, 0, Y);
    need(certs[mode - 7].empty());
    cout << "Dimension " << mode << ", tested";
    for (int j = 0; j <= 2 * mode; j++)
      cout << " " << levels[j];
    cout << "\nDirect " << cheap << ", prices " << proved << ", terms " << terms << "\n";
  }
  cout << "Both projection tests passed\n";
}
