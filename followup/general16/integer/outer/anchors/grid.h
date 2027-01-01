// Incidences with the missing sites in the extended Hamming construction.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <map>
#include <vector>
using namespace std;

using vec = array<int8_t, 16>;
struct block {
  vec v;
  int m, s;
};
vector<block> shell[5];
int synd(int x) {
  int s = 0;
  for (; x; x &= x - 1)
    s ^= 16 + countr_zero(unsigned(x));
  return s;
}
void gen(block &b, int i, int t) {
  if (i == 8) {
    if ((t & 3) == 0 && synd(b.m) == 0)
      shell[t / 4].push_back(b);
    return;
  }
  for (int x = -4; x <= 4; x++)
    if (t + x * x <= 16) {
      b.v[i] = x;
      b.m ^= (x & 1) << i;
      b.s ^= ((x >> 1) & 1) << i;
      gen(b, i + 1, t + x * x);
      b.m ^= (x & 1) << i;
      b.s ^= ((x >> 1) & 1) << i;
    }
}
int label(block b, block c) {
  int m = b.m | (c.m << 8), s = b.s | (c.s << 8);
  if (m & 32768) {
    s ^= m;
    m ^= 65535;
  }
  return m * 32 + synd(s);
}
vec join(block b, block c) {
  vec v = b.v;
  for (int i = 0; i < 8; i++)
    v[i + 8] = c.v[i];
  return v;
}
int dot(vec v, vec w) {
  int x = 0;
  for (int i = 0; i < 16; i++)
    x += v[i] * w[i];
  return x;
}
int norm(vec v) { return dot(v, v) / 4; }
