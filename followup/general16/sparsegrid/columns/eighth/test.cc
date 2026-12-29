// Check the contact-weighted Fourier test on H modulo eight.
// Integer Walsh sums in Z[sqrt(2)]. Called from replay.sh.
#ifdef NDEBUG
#error Enable assertions for this verifier
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <set>
#include <vector>
namespace {
using I = std::int64_t;
using Wide = __int128_t;
constexpr I den = 672000;
constexpr int size = 1 << 16;
constexpr int full = size - 1;
constexpr int chars = 2048;
constexpr std::array<int, 11> labels = {3, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15};
int wt(int s) { return std::popcount(unsigned(s)); }
int next(int s) { return std::countr_zero(unsigned(s)); }
bool hamming(int s) {
  if (wt(s) % 2)
    return false;
  int t = 0;
  for (; s; s &= s - 1)
    t ^= next(s);
  return t == 0;
}
int ind(int s) {
  int j = 0;
  for (int m = 0; m < int(labels.size()); m++)
    j |= ((s >> labels[m]) & 1) << m;
  return j;
}
struct Number {
  I a = 0, b = 0;
  Number operator+(Number y) const { return {a + y.a, b + y.b}; }
  Number operator-(Number y) const { return {a - y.a, b - y.b}; }
  bool negative() const {
    if (a >= 0 && b >= 0)
      return false;
    if (a <= 0 && b <= 0)
      return true;
    const Wide aa = Wide(a) * a, bb = 2 * Wide(b) * b;
    return a < 0 ? aa > bb : aa < bb;
  }
  bool operator<(Number y) const { return (*this - y).negative(); }
};
std::vector<int> planes, sixes, eights, hypers, sevens;
void masks() {
  std::set<int> indices;
  for (int s = 0; s < size; s++)
    if (hamming(s)) {
      indices.insert(ind(s));
      if (wt(s) == 4)
        planes.push_back(s);
      if (wt(s) == 6)
        sixes.push_back(s);
      if (wt(s) == 8)
        eights.push_back(s);
    }
  assert(indices.size() == chars);
  assert(planes.size() == 140 && sixes.size() == 448 && eights.size() == 870);
  for (int a = 1; a < 16; a++) {
    int x = 0;
    for (int i = 0; i < 16; i++)
      if (wt(i & a) % 2)
        x |= 1 << i;
    hypers.push_back(x);
    hypers.push_back(x ^ full);
  }
  for (int h : hypers)
    for (int r = h; r; r &= r - 1)
      sevens.push_back(h ^ (r & -r));
  assert(std::set<int>(sevens.begin(), sevens.end()).size() == 240);
}

I pairs = 0, orbits = 0, checked = 0, nonzero = 0, zero = 0;
Number least[3] = {{1LL << 55, 0}, {1LL << 55, 0}, {1LL << 55, 0}};
void measure(int u, int k) {
  assert(!(u & k));
  const int U = wt(u), K = wt(k);
  // z_i=2 cos(2 theta_i). Products on a set of single positions
  // are signed powers of two or those powers times sqrt(2).
  const int z = 2 * (16 - U - 2 * K);
  I base =
      (den * 9968 / 5) + (den * 2223 / 25) * z + (den * 13 / 10) * ((z * z - 4 * (16 - U)) / 2);
  for (int h : sevens)
    if (!(h & u))
      base -= den * 89 / 12000 * 128 * (wt(k & h) % 2 ? -1 : 1);
  std::array<Number, chars> f{};
  f[0].a = base;
  auto add = [&](int s, I price) {
    int t = wt(s & u);
    I coeff = price * (1LL << (wt(s) - (t + 1) / 2));
    if (t % 2)
      f[ind(s)].b += coeff;
    else
      f[ind(s)].a += coeff;
  };
  for (int s : planes)
    if (!(k & s)) {
      int outside = z - 2 * (4 - wt(s & u));
      int c = 0, p = 0, q = 0, t = 0, h = 0;
      for (int w : planes)
        if (wt(w & s) == 1) {
          ++c;
          p += wt(w & u) % 2;
        }
      for (int w : hypers)
        if (wt(w & s) == 2) {
          ++h;
          q += wt(w & u) % 2;
          t += wt((w ^ s) & u) % 2;
        }
      assert(c == 64 && h == 24);
      add(s, den * 19337 / 250 + den * 2229 / 2000 * outside + den * 11 / 1280 * p +
                 den * 47 / 3360 * q + den * 67 / 3360 * t);
    }
  for (int s : sixes)
    if (!(k & s)) {
      int outside = z - 2 * (6 - wt(s & u));
      add(s, den * 282 / 25 + den / 25 * outside + den * 83 / 4480 * (U - wt(s & u)));
    }
  for (int s : eights)
    if (!(k & s))
      add(s, den * 929 / 1000);
  for (int step = 1; step < chars; step *= 2)
    for (int j = 0; j < chars; j += 2 * step)
      for (int l = j; l < j + step; l++) {
        auto x = f[l], y = f[l + step];
        f[l] = x + y;
        f[l + step] = x - y;
      }
  for (int i = 0; i < chars; i++) {
    Number x = f[i];
    checked++;
    if (!i && !k && !u)
      assert(x.a == 128 * 154624LL * den / 25 && x.b == 0);
    if (!u && !x.a && !x.b) {
      assert(hamming(k));
      // Compare uniform signed six-set and uniform odd law.
      if (k || wt(i) % 2) {
        int sum = 0;
        for (int s : sixes)
          if (!(s & k))
            sum += wt(ind(s) & i) % 2 ? -1 : 1;
        assert(sum == 0);
      }
      zero++;
      continue;
    }
    nonzero++;
    int group = U == 0 ? 0 : U < 5 ? 1 : 2;
    least[group] = std::min(least[group], x);
    assert(!(x < Number{den / 25, 0}));
  }
}
// Encode disjoint U,K by ternary digits. Visit every orbit under
// translation by 1, bit rotation and the first transvection.
std::uint16_t im[3][size];
int val[size];
constexpr int disjoint = 43046721;
bool seen[disjoint];
void enumerate() {
  int t = 1;
  for (int i = 0; i < 16; ++i) {
    for (int m = 0; m < 1 << i; m++) {
      int u = (1 << i) + m;
      im[0][u] = im[0][m] | (1 << (i ^ 1));
      im[1][u] = im[1][m] | (1 << ((2 * i) % 16 + (i >> 3)));
      im[2][u] = im[2][m] | (1 << (i ^ (i & 1) * 2));
      val[u] = val[m] + t;
    }
    t *= 3;
  }
  assert(t == disjoint);
  std::vector<std::array<std::uint16_t, 2>> q;
  for (int u = 0; u < size; u++) {
    int f = full ^ u;
    for (int k = 0;; k = (k - f) & f) {
      int j = val[u] + 2 * val[k];
      if (!seen[j]) {
        seen[j] = true;
        q.clear();
        q.push_back({std::uint16_t(u), std::uint16_t(k)});
        for (std::size_t a = 0; a < q.size(); a++)
          for (auto &i : im) {
            auto x = i[q[a][0]], y = i[q[a][1]];
            int p = val[x] + 2 * val[y];
            if (!seen[p]) {
              seen[p] = true;
              q.push_back({x, y});
            }
          }
        pairs += q.size();
        orbits++;
        measure(u, k);
      }
      if (k == f)
        break;
    }
  }
  assert(pairs == disjoint && orbits == 996 && checked == chars * orbits &&
         checked == zero + nonzero);
}
} // namespace
int main() {
  masks();
  enumerate();
  std::printf("pairs %lld orbits %lld tests %lld zeros on U=0 %lld\n", (long long)pairs,
              (long long)orbits, (long long)checked, (long long)zero);
  for (Number x : least)
    std::printf("least (a + b sqrt(2))/%lld   %lld %lld\n", (long long)den, (long long)x.a,
                (long long)x.b);
  std::puts("PASS");
}
