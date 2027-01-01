// Signed direction search on the eight-cube. Parity determines a basis. For
// adjacent vertices the Hadamard matrix determines the allowed sign.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
constexpr int MAX = 2048, DEG = 66;
int n, cnt[MAX], loc[MAX], hits[MAX], ban[MAX], deg[MAX], marks[MAX][DEG],
    active[MAX], sz;
int pool[DEG + 2][MAX], sizes[DEG + 2];
mt19937 rnd;
int pick(int k) { return (uint64_t(rnd()) * k) >> 32; }
int vertex(int y) { return n == 1024 && y >= 1024 ? y ^ (255 * 8) : y; }
void prepare() {
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      if (i != j) {
        int h = __builtin_popcount((i ^ j) >> 3);
        if (n == 1024)
          h = min(h, 8 - h);
        int phase = ((i ^ j) >> 2 & 1) ^ __builtin_parity(i & j & 3);
        if ((h == 0 && ((i ^ j) & 3)) || (h == 1 && !phase) ||
            (h == 2 && (i ^ j) % 8 == 0))
          marks[i][deg[i]++] = j;
      }
  for (int i = 0; i < n; i++)
    assert(deg[i] == DEG);
}
void movebucket(int x, int a) {
  int b = cnt[x];
  int y = pool[b][--sizes[b]];
  pool[b][loc[x]] = y;
  loc[y] = loc[x];
  cnt[x] = a;
  loc[x] = sizes[a]++;
  pool[a][loc[x]] = x;
}
void removev(int x, int t) {
  assert(cnt[x] == DEG + 1);
  movebucket(x, 0);
  ban[x] = t;
  sz--;
  for (int i : marks[x])
    movebucket(i, cnt[i] - 1);
}
void insertv(int x) {
  assert(!cnt[x]);
  movebucket(x, DEG + 1);
  sz++;
  for (int i : marks[x])
    movebucket(i, cnt[i] + 1);
}
void change(int x, int t) {
  if (cnt[x] == DEG + 1)
    return;
  for (int i : marks[x])
    if (cnt[i] == DEG + 1)
      removev(i, t);
  insertv(x);
}
int best = 0;
void report(int step) {
  if (sz <= best)
    return;
  best = sz;
  cout << step << " " << best * (2048 / n);
  for (int j = 0; j < MAX; j++)
    if (cnt[vertex(j)] == DEG + 1)
      cout << " " << j;
  cout << endl;
  if (best * 2048 / n >= 144)
    exit(0);
}
int main(int argc, char **argv) {
  int seed = atoi(argv[1]);
  rnd.seed(seed);
  n = atoi(argv[2]);
  prepare();
  int tenure = atoi(argv[3]), noise = atoi(argv[4]);
  sizes[0] = n;
  for (int k = 0; k < n; k++)
    pool[0][k] = k, loc[k] = k;
  int steps = atoi(argv[5]);
  for (int t = 1; t <= steps; t++) {
    if (t % 50000 == 0)
      while (sz)
        removev(pool[DEG + 1][pick(sz)], t);
    if (t % 50000 == 10 && rnd() % 2) {
      int r = pick(6);
      for (int j = 0; j < n; j++) {
        int x = j >> 3, w = __builtin_popcount(x), s = 0;
        for (int a = 0; a < 8; ++a)
          if ((x >> a) & 1)
            s ^= a;
        if (r == 0 && w % 2 == 0 && s < 4 && (j & 3) == s)
          change(j, t);
        if (r == 1 && w % 3 == 1 && cnt[j] == 0)
          insertv(j);
        if (r == 2 && w == 4 && cnt[j] == 0)
          insertv(j);
      }
    }
    if (sizes[0]) {
      insertv(pool[0][pick(sizes[0])]);
      report(t);
      continue;
    }
    int x = -1;
    if (pick(noise) == 0) {
      int h = 1 + pick(5);
      while (!sizes[h] && h > 1)
        --h;
      if (sizes[h])
        x = pool[h][pick(sizes[h])];
    }
    if (x < 0)
      for (int h = 1; h <= DEG && x < 0; h++)
        if (sizes[h]) {
          for (int it = 0; it < 10; it++) {
            int u = pool[h][pick(sizes[h])];
            if (ban[u] <= t) {
              x = u;
              break;
            }
          }
        }
    if (x < 0)
      removev(pool[DEG + 1][pick(sz)], t + 5);
    else
      change(x, t + 1 + pick(tenure));
  }
}
