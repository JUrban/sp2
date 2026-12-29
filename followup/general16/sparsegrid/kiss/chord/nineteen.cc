// Graph of signed planes in the 15 nonzero positions of F_2^4.
// GCC / libstdc++ for bitset::_Find_first.
#include <bitset>
#include <array>
#include <numeric>
#include <stdexcept>
#include <cstdio>
using namespace std;
void test(bool ok) {
  if (!ok)
    throw runtime_error("arithmetic check failed");
}
constexpr int N = 630;
using B = bitset<N>;
using Vec = array<int, 16>;
Vec vertex[N];
B M[N];
int order[32], best = 0;
long long nodes = 0;
void run(B v, int k) {
  nodes++;
  if (k > best) {
    best = k;
    test(k <= 19);
    if (k == 19) {
      printf("witness");
      for (int j = 0; j < k; j++) {
        printf(" %d", order[j]);
        for (int m = 0; m < j; m++)
          test(M[order[m]][order[j]]);
      }
      puts("");
    }
  }
  B t = v;
  for (int s = 0; s < best - k; s++) {
    if (t.none())
      return;
    B C = t;
    for (size_t j = C._Find_first(); j < N; j = C._Find_first()) {
      t.reset(j);
      C.reset(j);
      C &= ~M[j];
    }
  }
  for (size_t j = t._Find_first(); j < N; j = t._Find_first()) {
    v.reset(j);
    t.reset(j);
    order[k] = int(j);
    run(v & M[j], k + 1);
  }
}
int main() {
  int n = 0;
  for (int a = 1; a < 16; a++)
    for (int b = a + 1; b < 16; b++)
      for (int c = b + 1; c < 16; c++) {
        int d = a ^ b ^ c;
        if (d <= c)
          continue;
        array<int, 4> p = {a, b, c, d};
        for (int i = 0; i < 4; i++)
          for (int j = 0; j < i; j++) {
            test(n < N);
            auto &w = vertex[n++];
            for (int t : p)
              w[t] = -1;
            w[p[i]] = w[p[j]] = 1;
          }
      }
  test(n == N);
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++)
      M[i][j] = (inner_product(vertex[i].begin(), vertex[i].end(), vertex[j].begin(), 0) <= 0);
  order[0] = 0;
  run(M[0], 1);
  test(best == 19);
  printf("maximum %d, search nodes %lld\n", best, nodes);
}
