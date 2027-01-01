// Maximum subsets of the 56 neighbors of a root with no four mutually adjacent.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdio>
using namespace std;
using m = uint64_t;
m adj[56];
int best = 0;
long cnt[80], calls;
int cutoff = 12;
constexpr m bit(int i) { return m(1) << i; }
void print(m X) {
  for (; X; X &= X - 1)
    printf(" %d", countr_zero(X));
  puts("");
  fflush(stdout);
}
bool valid(m X) {
  for (m S = X; S; S &= S - 1) {
    int i = countr_zero(S);
    m T = S & adj[i];
    for (; T; T &= T - 1)
      if (T & adj[countr_zero(T)])
        return false;
  }
  return true;
}
void dfs(m X, m Y) {
  calls++;
  int a = popcount(X);
  if (a > best) {
    best = a;
    if (a > cutoff) {
      printf("%d", a);
      print(X);
    }
  }
  if (a >= cutoff)
    cnt[a]++;
  while (Y && a + popcount(Y) >= cutoff) {
    int i = countr_zero(Y);
    Y &= Y - 1;
    if (!valid(X & adj[i]))
      continue;
    m Z = Y;
    for (m K = Y & adj[i]; K; K &= K - 1) {
      int j = countr_zero(K);
      m S = adj[i] & adj[j] & X;
      for (; S; S &= S - 1)
        if (S & adj[countr_zero(S)]) {
          Z ^= bit(j);
          break;
        }
    }
    dfs(X | bit(i), Z);
  }
}
int main(int argc, char **argv) {
  for (int i = 0; i < 56; i++) {
    for (int j = 0; j < 56; j++) {
      int t;
      if (scanf("%d", &t) != 1)
        return 1;
      if (t == 1)
        adj[i] |= bit(j);
    }
  }
  // Every large K4-free set contains a maximal-degree vertex. Fix that vertex
  // at 0. Direct recursion for a screen.
  if (argc > 1)
    cutoff = atoi(argv[1]);
  dfs(1, (bit(56) - 2));
  printf("best %d calls %ld\n", best, calls);
  for (int i = cutoff; i <= best; i++)
    printf("%d %ld\n", i, cnt[i]);
}
