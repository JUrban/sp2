// Integer replay for a projected shell in one block of eight coordinates.
// Compile with g++ -O3 -std=c++20 check.cpp -o check
// Run with xz -dc witness.xz | ./check
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;

using Vec = array<int, 8>;
using Big = array<int, 16>;
using Matrix = array<Big, 16>;
using Roots = bitset<240>;
using Points = bitset<1920>;
using Case = vector<int>;
using Key = array<uint64_t, 2>;

void need(bool ok) {
  if (!ok)
    throw runtime_error("verification failure");
}
int get(istream &in, int lo, int hi) {
  int a;
  need(bool(in >> a) && a >= lo && a <= hi);
  return a;
}
template <size_t N> int dot(const array<int, N> &x, const array<int, N> &y) {
  int t = 0;
  for (int j = 0; j < int(N); j++)
    t += x[j] * y[j];
  return t;
}
Vec signVector(int word) {
  Vec v{};
  for (int j = 0; j < 8; j++)
    v[j] = ((word >> (7 - j)) & 1) ? 1 : -1;
  return v;
}
vector<Vec> R, X; // doubled
vector<Vec> T;    // signed unit directions times four, grouped by frame
Roots compatible[240];
Points allowed[240], seenAt[240];
int rv[240][240], xv[240][1920]; // doubled products with signed axes
int val[240][1920];              // four times the cross product
int label(const Vec &r) {
  int kind = r[0] & 1, b = 0;
  for (int i = 0; i < 8; i++) {
    need((r[i] & 1) == kind);
    if (((r[i] - kind) / 2) % 2 != 0)
      b ^= i;
  }
  return 8 * kind + b;
}

void shells() {
  for (int i = 0; i < 8; i++)
    for (int j = i + 1; j < 8; j++)
      for (int s : {-2, 2})
        for (int t : {-2, 2}) {
          Vec p{};
          p[i] = s;
          p[j] = t;
          R.push_back(p);
        }
  for (unsigned i = 0; i < 256; i++) {
    auto v = signVector(i);
    if (popcount(i) % 2 == 0)
      R.push_back(v);
    else
      X.push_back(v);
  }
  for (unsigned i = 0; i < 8; i++)
    for (unsigned h = 1; h < 8; h++)
      for (int s : {-2, 2})
        for (int word = 0; word < 16; word++) {
          Vec x{};
          x[i] = s;
          int t = 0;
          for (unsigned j = 0; j < 8; j++)
            if (popcount((j ^ i) & h) % 2)
              x[j] = ((word >> t++) & 1) ? 1 : -1;
          need(t == 4);
          X.push_back(x);
        }
  need(R.size() == 240 && X.size() == 1920 && set<Vec>(X.begin(), X.end()).size() == 1920);
  for (int i = 0; i < 240; i++) {
    for (int j = 0; j < 240; j++)
      compatible[i][j] = (dot(R[i], R[j]) <= 0);
    for (int j = 0; j < 1920; j++) {
      int u = val[i][j] = dot(R[i], X[j]);
      allowed[i][j] = (u == 2 || u == -2 || u == -4 || u == -6);
    }
  }
}

// Verify preservation of doubled G by testing lattice generators.
void image(const Matrix &M, const Big &z) {
  Big w{};
  for (int j = 0; j < 16; j++) {
    for (int i = 0; i < 16; i++)
      w[j] += z[i] * M[i][j];
    need(w[j] % 4 == 0);
    w[j] /= 4;
  }
  int sum = 0;
  for (int j = 0; j < 16; j++) {
    int a = w[0];
    for (int t : {1, 2, 4, 8})
      if (j & t)
        a += w[t] - w[0];
    need((a - w[j]) % 2 == 0);
    sum += (w[j] - (w[j] & 1)) / 2;
  }
  need(sum % 2 == 0);
}

void automorphism(const Matrix &M) {
  for (int i = 0; i < 16; i++)
    for (int j = 0; j < 16; j++) {
      need(dot(M[i], M[j]) == 16 * (i == j));
      if ((i ^ j) & 8)
        need(M[i][j] == 0);
    }
  Big a{};
  a[0] = 4;
  image(M, a);
  for (int i = 1; i < 16; i++) {
    Big b{};
    b[0] = -2;
    b[i] = 2;
    image(M, b);
  }
  for (int t : {0, 1, 2, 4, 8}) {
    Big b{};
    for (int i = 0; i < 16; i++)
      b[i] = (t == 0 || (i & t));
    image(M, b);
  }
}

void systems() {
  ifstream in("frames.txt");
  for (int k = 0; k < 15; k++) {
    Matrix M;
    for (auto &row : M)
      for (auto &x : row)
        x = get(in, -4, 4);
    automorphism(M);
    for (int s : {1, -1})
      for (int j = 0; j < 8; j++) {
        Vec v;
        for (int i = 0; i < 8; i++)
          v[i] = s * M[i][j];
        T.push_back(v);
      }
  }
  need(T.size() == 240 && set<Vec>(T.begin(), T.end()).size() == 240);
  for (int a = 0; a < 240; a++) {
    for (int i = 0; i < 240; i++) {
      int z = dot(T[a], R[i]);
      need(z % 4 == 0);
      rv[a][i] = z / 4;
    }
    for (int i = 0; i < 1920; i++) {
      int z = dot(T[a], X[i]);
      need(z % 4 == 0);
      xv[a][i] = z / 4;
      if (z == 8)
        seenAt[a].set(i);
    }
  }
  // The positive direction at the unit entry is unique if present.
  for (int i = 0; i < 1920; i++)
    for (int k = 0; k < 15; k++) {
      int num = 0;
      for (int a = 16 * k; a < 16 * k + 16; a++)
        num += seenAt[a][i];
      need(num <= 1);
    }
}
// Seven orbits after the four labels have been made 1, 2, 4, 8.
vector<Case> bases;
void checkBases() {
  map<Vec, int> idx;
  for (int i = 0; i < 240; i++)
    idx[R[i]] = i;
  vector<array<int, 240>> group;
  auto add = [&](Matrix M) {
    automorphism(M);
    array<int, 240> g{};
    for (int i = 0; i < 240; i++) {
      Vec x{};
      for (int j = 0; j < 8; j++) {
        for (int k = 0; k < 8; k++)
          x[j] += R[i][k] * M[k][j];
        need(x[j] % 4 == 0);
        x[j] /= 4;
      }
      g[i] = idx.at(x);
    }
    group.push_back(g);
  };
  for (int s : {0, 1, 2, 4}) {
    Matrix M{}, N{};
    for (int i = 0; i < 16; i++) {
      M[i][i] = (i < 8 && (s == 0 || (i & s))) ? -4 : 4;
      N[i][i < 8 ? i ^ s : i] = 4;
    }
    add(M);
    if (s)
      add(N);
  }
  auto swapBit = [](int i, int s, int t) {
    return ((i & s) == 0) == ((i & t) == 0) ? i : i ^ s ^ t;
  };
  for (int s : {1, 2}) {
    Matrix M{};
    for (int i = 0; i < 16; i++)
      M[i][swapBit(i, s, 2 * s)] = 4;
    add(M);
  }
  Matrix W{};
  for (unsigned i = 0; i < 16; i++)
    for (unsigned j = 0; j < 16; j++)
      if (((i ^ j) & 9) == 0)
        W[i][swapBit(j, 2, 4)] = popcount(i & j & 6) % 2 ? -2 : 2;
  add(W);

  vector<int> per[16];
  for (int i = 0; i < 240; i++)
    per[label(R[i])].push_back(i);
  set<Case> legal;
  for (int a : per[1])
    for (int b : per[2])
      for (int c : per[4])
        for (int d : per[8]) {
          if (compatible[a][b] && compatible[a][c] && compatible[b][c] && compatible[a][d] &&
              compatible[b][d] && compatible[c][d]) {
            Case p{a, b, c, d};
            sort(p.begin(), p.end());
            legal.insert(p);
          }
        }
  cout << "Legal bases " << legal.size() << ", orbit sizes";
  ifstream in("bases.txt");
  for (int k = 0; k < 7; k++) {
    Case p(4);
    for (int &x : p)
      x = get(in, 0, 239);
    bases.push_back(p);
    sort(p.begin(), p.end());
    need(legal.erase(p) == 1);
    vector<Case> q{p};
    for (size_t j = 0; j < q.size(); j++)
      for (auto &g : group) {
        Case v = q[j];
        for (int &x : v)
          x = g[x];
        sort(v.begin(), v.end());
        if (legal.erase(v))
          q.push_back(v);
      }
    cout << " " << q.size();
  }
  cout << endl;
  need(legal.empty());
}

// All affine permutations of the eight indices. Even sign changes are
// translations on the words of even weight, encoded by seven bits.
vector<array<int, 8>> affine;
vector<array<unsigned char, 128>> perms;
void makePerms() {
  for (int i = 1; i < 8; i++)
    for (int j = 1; j < 8; j++)
      if (i != j)
        for (int k = 1; k < 8; k++)
          if (k != i && k != j && k != (i ^ j))
            for (int a = 0; a < 8; a++) {
              array<int, 8> f{};
              for (int t = 0; t < 8; t++)
                f[t] = a ^ (t & 1 ? i : 0) ^ (t & 2 ? j : 0) ^ (t & 4 ? k : 0);
              affine.push_back(f);
              array<unsigned char, 128> r{};
              for (unsigned x = 0; x < 128; x++) {
                unsigned y = x + 128 * (popcount(x) % 2), l = 0;
                for (int t = 0; t < 8; t++)
                  if ((y >> t) & 1)
                    l ^= 1u << f[t];
                r[x] = l & 127;
              }
              perms.push_back(r);
            }
  need(perms.size() == 1344);
}

uint32_t lowKey(Case const &p) {
  uint32_t best = UINT32_MAX;
  for (auto &f : affine) {
    int sorted[4] = {}, n = 0;
    for (int i : p) {
      int pair = 0;
      for (int j = 0; j < 8; j++)
        if (R[i][j])
          pair |= 1 << f[j];
      need(n < 4);
      sorted[n++] = pair;
    }
    // Up to four disjoint pairs, two bits in each byte.
    sort(sorted, sorted + 4);
    unsigned key = 0;
    for (int j = 0; j < 4; j++)
      key |= unsigned(sorted[j]) << (8 * j);
    uint32_t u = key;
    best = min(best, u);
  }
  return best;
}
bool low(Case const &p) {
  if (p.size() > 4)
    return false;
  int neg = 0;
  int used = 0;
  for (int i : p) {
    if (i >= 112)
      return false;
    for (int j = 0; j < 8; j++)
      if (R[i][j]) {
        if ((used >> j) & 1)
          return false;
        used |= 1 << j;
        neg += (R[i][j] < 0);
      }
  }
  return p.size() < 4 || (neg % 2 != 0);
}

bool halfKey(Case const &p, Key &best) {
  int m = p.size();
  need(m >= 1 && m <= 16);
  int x[16];
  for (int i = 0; i < m; i++) {
    unsigned b = 0;
    for (int j = 0; j < 8; j++) {
      int u = rv[224 + j][p[i]];
      if (u != 1 && u != -1)
        return false;
      if (u < 0)
        b |= 1u << j;
    }
    need(popcount(b) % 2 == 0);
    x[i] = b & 127;
  }
  best = {UINT64_MAX, UINT64_MAX};
  for (auto &g : perms) {
    int y[16];
    for (int j = 0; j < m; j++)
      y[j] = g[x[j]];
    for (int j = 0; j < m; j++) {
      // Sign translation sending member j to zero.
      uint64_t a = 0, b = 0;
      for (int k = 0; k < m; k++) {
        int t = y[k] ^ y[j];
        uint64_t z = uint64_t(1) << (t & 63);
        a |= t >> 6 ? 0 : z;
        b |= t >> 6 ? z : 0;
      }
      best = min(best, Key{b, a});
    }
  }
  return true;
}
// Exact row replay. Uncovered projections are charged twice.
set<uint32_t> pairsDone;
set<Key> halfDone;
set<Case> exactDone;
int64_t rows = 0;
// The AXIS variant uses the extra lemmas in ../axis/.
void replay() {
  for (int test = 0; test < 2086; test++) {
    int m = get(cin, 1, 16);
    Case p;
    Points u;
    u.set();
    for (int j = 0; j < m; j++) {
      int i = get(cin, 0, 239);
      for (int h : p)
        need(compatible[i][h]);
      p.push_back(i);
      u &= allowed[i];
    }
    int64_t scale = get(cin, 1, 10000000);
    int n = get(cin, 0, 8000);
    rows += n;
    array<int64_t, 1920> score{};
    int64_t cost = 0;
    for (int j = 0; j < n; j++) {
      int id = get(cin, 0, 240 * 32 - 1), a = id / 32, k = id % 32;
      int64_t w = get(cin, 1, 1000000000);
      int b = -1;
      int count = 0;
      for (int i : p)
        count += rv[a][i] == 2;
      if (k >= 1 && k <= 14) {
#ifdef AXIS
        need(count == 1);
#endif
        int cur = 0;
        for (int t = 0; t < 16; t++)
          if (t % 8 != a % 8 && ++cur == k)
            b = a / 16 * 16 + t;
        need(b >= 0);
      } else if (k >= 15) {
        need(k - 15 < m);
#ifdef AXIS
        int j = p[k - 15], units = 0;
        for (int t = 0; t < 16; t++)
          units += rv[16 * (a / 16) + t][j] == 2;
        need(count == 0 && units == 2 && rv[a][j] == 0);
#else
        need(rv[a][p[k - 15]] == 1);
#endif
      }
      int cap = 16 - 8 * count;
      if (b >= 0)
        for (int i : p)
          if (rv[a][i] == 2)
            cap -= 4 * rv[b][i];
      need(0 <= cap && cap <= 16);
      cost += w * cap;
      for (int h = 0; h < 1920; h++)
        if (u[h] && seenAt[a][h]) {
          int v = 1;
          if (b >= 0)
            v += xv[b][h];
          if (k >= 15) {
#ifdef AXIS
            v += (val[p[k - 15]][h] == -4);
#else
            v += (val[p[k - 15]][h] == -2);
#endif
          }
          need(0 <= v && v <= 2);
          score[h] += w * v;
        }
    }
    for (int h = 0; h < 1920; h++)
      if (u[h] && score[h] < scale)
        cost += 2 * (scale - score[h]);
    need(cost < scale * (257 - 16 * m));
    Key key;
    if (low(p))
      pairsDone.insert(lowKey(p));
    else if (halfKey(p, key))
      halfDone.insert(key);
    else {
      sort(p.begin(), p.end());
      exactDone.insert(p);
    }
  }
  cin >> ws;
  need(cin.eof());
  cout << "Proof rows " << rows << ", disjoint pairs " << pairsDone.size() << ", half words "
       << halfDone.size() << ", other " << exactDone.size() << endl;
}

int lowCases = 0;
void disjoint(Case &p, int start, int used) {
  if (p.size()) {
    need(pairsDone.count(lowKey(p)));
    lowCases++;
  }
  for (int j = start; j < 112; j += 4) {
    int w = 0;
    for (int k = 0; k < 8; k++)
      if (R[j][k])
        w |= 1 << k;
    if ((w & used) == 0) {
      p.push_back(j);
      disjoint(p, j + 4, w | used);
      p.pop_back();
    }
  }
}

int total[17], active[17], lookup[17];
void verify(Case const &p, Points const &u) {
  int m = p.size(), y = u.count(), goal = 128 - 8 * m;
  need(4 <= m && m <= 16);
  total[m]++;
  if (y <= goal)
    return;
  active[m]++;
  for (int k = 0; k < 15; k++) {
    int x = y;
    for (int a = 16 * k; a < 16 * k + 16; a++) {
      int s = 8;
      for (int i : p)
        if (rv[a][i] == 2)
          s -= 4;
      need(s >= 0);
      int nc = (u & seenAt[a]).count();
      x -= max(0, nc - s);
      if (x <= goal)
        return;
    }
  }
  lookup[m]++;
  Key z;
  if (halfKey(p, z))
    need(halfDone.count(z));
  else {
    Case v = p;
    sort(v.begin(), v.end());
    need(exactDone.count(v));
  }
}

void extend(Case &p, Roots avail, Points u) {
  verify(p, u);
  if (u.none())
    return;
  for (int i = 0; i < 240; i++)
    if (avail[i]) {
      avail.reset(i);
      p.push_back(i);
      extend(p, avail & compatible[i], u & allowed[i]);
      p.pop_back();
    }
}

int main() {
  shells();
  systems();
  checkBases();
  makePerms();
  replay();
  Case z;
  disjoint(z, 0, 0);
  cout << "Nonempty partial matchings " << lowCases << endl;
  for (auto &p : bases) {
    Roots a;
    a.set();
    Points u;
    u.set();
    for (int i : p) {
      a &= compatible[i];
      u &= allowed[i];
    }
    extend(p, a, u);
  }
  cout << "m  visited  after multiplicity  after capacity" << endl;
  for (int i = 4; i <= 16; i++)
    cout << i << " " << total[i] << " " << active[i] << " " << lookup[i] << endl;
  cout << "PASS. The projected case with nonempty inner set has 16m+n <= 256." << endl;
}
