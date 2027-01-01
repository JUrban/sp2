#include "grid.h"

void out(vec v) {
  for (int i : v)
    printf("%3d", i);
  puts("");
}
int main() {
  block a = {};
  gen(a, 0, 0);
  vec p = {2, 2, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 0, 0, 0, 0};
  map<int, vector<vec>> T[4];
  for (int i = 0; i < 4; i++)
    for (int j = 0; i + j < 4; j++)
      for (block b : shell[i])
        for (block c : shell[j]) {
          vec x = join(b, c);
          int h = i + j;
          if (!h || dot(p, x) != -2 * h)
            continue;
          vec q = x;
          for (int a = 0; a < 16; a++)
            q[a] += p[a];
          int r = 0;
          for (int a = 0; a < 8; a++)
            r += q[a] * q[a];
          if (r != 8)
            continue;
          T[h][label(b, c)].push_back(x);
        }
  for (int h = 1; h <= 3; h++) {
    map<int, int> C;
    for (auto &[l, X] : T[h])
      C[X.size()]++;
    for (auto [k, t] : C)
      printf("h=%d size=%d mult=%d\n", h, k, t);
  }
  for (auto &[l, X] : T[2])
    if (X.size() == 8) {
      for (int i = 0; i < 8; i++)
        for (int j = 0; j < i; j++)
          assert(dot(X[i], X[j]) <= 0);
      for (auto &[m, Y] : T[3])
        for (vec w : Y) {
          bool ok = true;
          for (vec x : X)
            if (dot(x, w) > 2)
              ok = false;
          if (ok) {
            printf("overfull, displacements from p\n");
            out(p);
            for (vec x : X)
              out(x);
            out(w);
            return 0;
          }
        }
    }
  puts("none");
}
