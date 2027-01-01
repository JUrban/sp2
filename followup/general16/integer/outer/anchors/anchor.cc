#include "grid.h"
int main() {
  block a = {};
  gen(a, 0, 0);
  for (auto &s : shell)
    printf("%lu ", s.size());
  puts("");
  array<vector<vec>, 4> *small = new array<vector<vec>, 4>[1 << 20];
  for (int i = 0; i <= 3; i++)
    for (int j = 0; j + i <= 3; j++)
      for (block b : shell[i])
        for (block c : shell[j])
          small[label(b, c)][i + j].push_back(join(b, c));
  map<array<int, 9>, long> T;
  long total = 0;
  for (int i = 0; i <= 4; i++)
    for (block b : shell[i])
      for (block c : shell[4 - i]) {
        int l = label(b, c);
        vec x = join(b, c);
        auto &s = small[l];
        array<int, 9> key = {min(i, 4 - i), int(s[1].size()), int(s[2].size()),
                             int(s[3].size())};
        for (int h = 1; h <= 3; h++)
          for (vec u : s[h]) {
            if (dot(x, u) != h * 2)
              continue;
            key[3 + h]++;
            bool z1 = true, z2 = true;
            for (int k = 0; k < 8; k++) {
              z1 &= u[k] == x[k];
              z2 &= u[k + 8] == x[k + 8];
            }
            if (z1 || z2) {
              assert(h == 2);
              key[7]++;
            }
          }
        if (l != 0) {
          assert(key[4] + key[5] + key[6] > 0);
          key[8] = 29 * key[4] + 8 * key[5] + key[6];
        }
        T[key]++;
        total++;
      }
  printf("%ld contacts in whole shell\n", total);
  for (auto [k, t] : T) {
    for (int i : k)
      printf("%3d ", i);
    printf(" | %ld\n", t);
  }
  delete[] small;
}
