// Representatives for pairs of projective Steiner triple systems on 15 points.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
using Perm = array<int, 16>;
constexpr int n = 64864800;
vector<Perm> linear;
vector<unsigned char> used(n);
// Build GL(4,2) by choosing an ordered basis.
void extend(Perm g, int dim) {
  if (dim == 16) {
    linear.push_back(g);
    return;
  }
  for (int x = 1; x < 16; x++) {
    if (find(g.begin(), g.begin() + dim, x) != g.begin() + dim)
      continue;
    for (int j = 0; j < dim; j++)
      g[dim + j] = x ^ g[j];
    extend(g, dim * 2);
  }
}
// A normalized permutation maps successive independent images to 1,2,4,8.
// span is the size of their current span. At step i, the next image
// is an unused member below span or span itself if span < 16.
// ways[i][s] counts possible suffixes at index i and span s.
long long ways[17][17];
int number(const Perm &f, const Perm &g) {
  int r = 0, span = 1, unused = 65534;
  int norm[16] = {};
  int basis[16];
  basis[0] = 0;
  for (int i = 1; i <= 15; i++) {
    int v = f[g[i]], k = norm[v];
    if (!k) {
      r += (span - i) * ways[i + 1][span];
      for (int j = 0; j < span; j++) {
        basis[span + j] = v ^ basis[j];
        norm[basis[span + j]] = span + j;
      }
      k = span;
      span *= 2;
    } else {
      r += __builtin_popcount((unsigned)unused & ((1u << k) - 1)) * ways[i + 1][span];
    }
    unused ^= 1 << k;
  }
  assert(r >= 0 && r < n);
  return r;
}
Perm decode(int r) {
  Perm f{};
  int span = 1, unused = 65534;
  for (int i = 1; i <= 15; i++) {
    int q = ways[i + 1][span], m = span - i;
    if (r >= q * m) {
      assert(span < 16);
      f[i] = span;
      r -= q * m;
      span *= 2;
    } else {
      int u = unused;
      for (int k = 0; k < r / q; k++)
        u &= u - 1;
      f[i] = __builtin_ctz(u);
      r %= q;
    }
    unused ^= 1 << f[i];
  }
  assert(!r && !unused);
  return f;
}
int main() {
#ifdef NDEBUG
#error Enable assertions
#endif
  extend(Perm{}, 1);
  assert(linear.size() == 20160);
  ways[16][16] = 1;
  for (int i = 15; i >= 1; i--)
    for (int j = 16; j >= i; j >>= 1)
      ways[i][j] = (j - i) * ways[i + 1][j] + (j < 16 ? ways[i + 1][2 * j] : 0);
  assert(ways[1][1] == n);
  int count = 0;
  long long total = 0;
  vector<int> marks;
  for (int i = 0; i < n; i++)
    if (!used[i]) {
      auto f = decode(i);
      assert(number(f, linear[0]) == i);
      marks.clear();
      int stabilizer = 0;
      for (const auto &g : linear) {
        int r = number(f, g);
        assert(r >= i);
        assert(used[r] != 1);
        if (!used[r]) {
          used[r] = 2;
          marks.push_back(r);
        }
        stabilizer += r == i;
      }
      assert(marks.size() * stabilizer == 20160);
      for (int r : marks)
        used[r] = 1;
      printf("%d %zu ", i, marks.size());
      for (int j = 1; j <= 15; j++)
        printf("%x", static_cast<unsigned>(f[j]));
      printf("\n");
      count++;
      total += marks.size();
    }
  assert(total == n);
  fprintf(stderr, "%d orbits covering %lld normalized permutations\n", count, total);
}
